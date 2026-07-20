#include "event-pipeline.hpp"

#include <math.h>

#include <vector>

namespace lost {

void EventPipeline::RefreshCandidates(const Quaternion &attitude) {
    // Boresight in the celestial frame: R^T @ (1,0,0) = first row of R.
    Mat3 R = QuaternionToDCM(attitude);
    Vec3 boresight = {R.At(0, 0), R.At(0, 1), R.At(0, 2)};
    decimal cosLimit = DECIMAL_COS(DegToRad(options.fovPadDeg));
    candidates.clear();
    candidateMagnitudes.clear();
    for (const CatalogStar &star : fullCatalog) {
        if (star.spatial * boresight > cosLimit) {
            candidates.push_back(star.spatial);
            candidateMagnitudes.push_back((decimal)star.magnitude / DECIMAL(100.0));
        }
    }
}

EventPipelineOutput EventPipeline::Go(const EventInput &input) {
    EventPipelineOutput output;
    const Camera &camera = input.InputCamera();
    const EventStream &events = input.Events();
    if (events.empty()) return output;

    // --- Lost-in-space initialization from the opening events ---
    // If a window doesn't yield enough identified stars (sparse or streaked field), slide the
    // start forward and retry rather than weakening the evidence threshold: at cold start there
    // is no prior to cross-check against, so we wait for a better sky instead.
    KVectorInitialAttitudeAlgorithm initialAlgorithm(
        options.initCentroid, options.seedOmega, options.initDetectWindowS, options.initMinIdentified,
        options.pyramidTolerance, options.pyramidNumFalseStars, options.pyramidMaxMismatchProbability,
        options.pyramidCutoff);
    const int64_t initRetryUs = SToTimestampUs(options.reacqMinIntervalS);
    int startIndex = 0;
    while (true) {
        output.initial = initialAlgorithm.Go(input, startIndex, (int)events.size(),
                                             solveCatalog, database.data());
        if (output.initial.valid) break;
        int64_t nextStartUs = events[startIndex].timestampUs + initRetryUs;
        while (startIndex < (int)events.size() && events[startIndex].timestampUs < nextStartUs) {
            startIndex++;
        }
        if (startIndex >= (int)events.size()) return output;  // never acquired
    }

    // Re-acquisition uses the same solver, tuned for streaked fields: more peaks, more required
    // identifications, and detection over the whole redetect window instead of the first 30 ms.
    KVectorInitialAttitudeAlgorithm reacqAlgorithm(
        options.reacqCentroid, options.seedOmega, options.reacqRedetectWindowS, options.reacqMinIdentified,
        options.pyramidTolerance, options.pyramidNumFalseStars, options.pyramidMaxMismatchProbability,
        options.pyramidCutoff);

    MekfTracker tracker(options.mekf);
    tracker.Init(output.initial, events[startIndex].timestampUs, camera);
    RefreshCandidates(tracker.Attitude());
    output.numCandidateRefreshes = 0;  // the initial fill doesn't count as a refresh

    Mat3 R0 = QuaternionToDCM(tracker.Attitude());
    Vec3 boresightRef = {R0.At(0, 0), R0.At(0, 1), R0.At(0, 2)};
    const decimal cosRefreshLimit = DECIMAL_COS(DegToRad(options.refreshDeg));

    // Projection cache (caller-provided buffers for the tracker; no heap in the loop).
    std::vector<decimal> projPx(4096), projPy(4096);
    std::vector<int> projIndex(4096);
    int numProjected = 0;
    int64_t lastProjectUs = INT64_MIN / 2;
    const int64_t projectIntervalUs = SToTimestampUs(options.projectIntervalS);
    decimal assocRadius2 = DECIMAL(-1.0);

    // Batching accumulators (eventBatch > 0), per candidate.
    std::vector<decimal> batchSumX, batchSumY;
    std::vector<int> batchCount;

    ReacquisitionMonitor monitor(options.reacqWindowEvents, options.reacqRateThreshold,
                                 SToTimestampUs(options.reacqMinIntervalS));
    const int64_t redetectWindowUs = SToTimestampUs(options.reacqRedetectWindowS);

    // Front-end debias is armed by the flag (the b table comes from the options).
    Debias ekfDebias = options.ekfDebias;
    ekfDebias.calibrated = options.debiasEkf;

    // Smoother capture: trace cadence + expected-trajectory sampling.
    const int64_t traceIntervalUs = SToTimestampUs(options.traceIntervalS);
    int64_t nextTraceUs = events[startIndex].timestampUs;
    const std::vector<TimedAttitude> *expected = input.ExpectedTrajectory();
    size_t expectedIndex = 0;
    if (expected != NULL) {
        output.attitudeAtExpected.resize(expected->size());
        output.attitudeKnown.assign(expected->size(), false);
        // Samples from before tracking started (init retried past them) stay unknown.
        while (expectedIndex < expected->size() &&
               (*expected)[expectedIndex].timestampUs < events[startIndex].timestampUs) {
            expectedIndex++;
        }
    }

    for (int k = startIndex; k < (int)events.size(); k++) {
        const Event &event = events[k];
        int64_t timestampUs = event.timestampUs;
        tracker.Predict(timestampUs);

        // Candidate refresh when the boresight has moved past the threshold.
        Mat3 R = QuaternionToDCM(tracker.Attitude());
        Vec3 boresight = {R.At(0, 0), R.At(0, 1), R.At(0, 2)};
        if (boresight * boresightRef < cosRefreshLimit) {
            RefreshCandidates(tracker.Attitude());
            boresightRef = boresight;
            output.numCandidateRefreshes++;
            numProjected = 0;
        }
        if (timestampUs - lastProjectUs > projectIntervalUs || numProjected == 0) {
            if (candidates.size() > projPx.size()) {
                projPx.resize(candidates.size());
                projPy.resize(candidates.size());
                projIndex.resize(candidates.size());
            }
            numProjected = tracker.ProjectCandidates(candidates.data(), (int)candidates.size(),
                                                     projPx.data(), projPy.data(), projIndex.data());
            lastProjectUs = timestampUs;
            if (options.adaptiveGate) {
                assocRadius2 = tracker.AdaptiveAssocRadius2(options.gateBasePx, options.gateKSigma,
                                                            options.gateMaxPx);
            }
        }

        int candidate = tracker.Associate((decimal)event.x, (decimal)event.y,
                                          projPx.data(), projPy.data(), projIndex.data(),
                                          numProjected, assocRadius2);
        if (candidate >= 0) {
            decimal updateX = (decimal)event.x, updateY = (decimal)event.y;
            if (ekfDebias.calibrated) {
                // Shift the event back along its flow (live omega + velocity floor) before the
                // update; the smoother capture below keeps the raw position.
                const Vec3 &omega = tracker.AngularVelocity();
                Vec3 step = {omega.x * DECIMAL(0.02), omega.y * DECIMAL(0.02), omega.z * DECIMAL(0.02)};
                Quaternion advanced = tracker.Attitude() * So3Exp(step);
                Vec3 c1 = tracker.Attitude().Rotate(candidates[candidate]);
                Vec3 c2 = advanced.Rotate(candidates[candidate]);
                if (c1.x > DECIMAL(1e-9) && c2.x > DECIMAL(1e-9)) {
                    decimal f1 = camera.FocalLength() / c1.x, f2 = camera.FocalLength() / c2.x;
                    decimal fx = (-c2.y * f2) - (-c1.y * f1);
                    decimal fy = (-c2.z * f2) - (-c1.z * f1);
                    decimal fn = DECIMAL_SQRT(fx * fx + fy * fy);
                    if (fn > DECIMAL(1e-9)) {
                        decimal z = ekfDebias.ZShift(candidateMagnitudes[candidate],
                                                     fn / DECIMAL(0.02));
                        updateX -= z * fx / fn;
                        updateY -= z * fy / fn;
                    }
                }
            }
            if (options.eventBatch > 0) {
                // Batch ~eventBatch events per star into a mini-centroid, one update per batch.
                if (batchCount.size() != candidates.size()) {
                    batchSumX.assign(candidates.size(), DECIMAL(0.0));
                    batchSumY.assign(candidates.size(), DECIMAL(0.0));
                    batchCount.assign(candidates.size(), 0);
                }
                batchSumX[candidate] += updateX;
                batchSumY[candidate] += updateY;
                batchCount[candidate]++;
                if (batchCount[candidate] >= options.eventBatch) {
                    tracker.Update(candidates[candidate],
                                   batchSumX[candidate] / batchCount[candidate],
                                   batchSumY[candidate] / batchCount[candidate]);
                    batchSumX[candidate] = DECIMAL(0.0);
                    batchSumY[candidate] = DECIMAL(0.0);
                    batchCount[candidate] = 0;
                }
                // The smoother still captures raw events.
                output.acceptedEvents.push_back(AcceptedEvent(
                    timestampUs, {(decimal)event.x, (decimal)event.y},
                    candidates[candidate], candidateMagnitudes[candidate]));
            } else if (tracker.Update(candidates[candidate], updateX, updateY)) {
                output.acceptedEvents.push_back(AcceptedEvent(
                    timestampUs, {(decimal)event.x, (decimal)event.y},
                    candidates[candidate], candidateMagnitudes[candidate]));
            }
            tracker.numAssociated++;
        }
        tracker.numEvents++;

        // --- Re-acquisition: when association collapses, events-only re-plate-solve on the
        // recent window. The k-vector pyramid fails fast (ms), so a failed attempt just waits
        // for the rate limiter and retries. ---
        bool attempt = monitor.Update(candidate >= 0, timestampUs);
        if (attempt && options.reacquisition) {
            int begin = k;
            while (begin > 0 && events[begin - 1].timestampUs >= timestampUs - redetectWindowUs) begin--;
            if (k - begin + 1 > options.reacqMinEvents) {
                InitialAttitude reacquired = reacqAlgorithm.Go(input, begin, k + 1,
                                                               solveCatalog, database.data());
                if (reacquired.valid) {
                    tracker.Init(reacquired, timestampUs, camera);
                    RefreshCandidates(tracker.Attitude());
                    Mat3 R2 = QuaternionToDCM(tracker.Attitude());
                    boresightRef = {R2.At(0, 0), R2.At(0, 1), R2.At(0, 2)};
                    numProjected = 0;
                    lastProjectUs = INT64_MIN / 2;
                    output.numReacquisitions++;
                    output.reacquisitionTimesUs.push_back(timestampUs);
                }
            }
        }

        if (timestampUs >= nextTraceUs) {
            output.trace.push_back(TimedAttitude(timestampUs, tracker.Attitude()));
            nextTraceUs += traceIntervalUs;
        }
        if (expected != NULL) {
            while (expectedIndex < expected->size() &&
                   timestampUs >= (*expected)[expectedIndex].timestampUs) {
                output.attitudeAtExpected[expectedIndex] =
                    TimedAttitude((*expected)[expectedIndex].timestampUs, tracker.Attitude());
                output.attitudeKnown[expectedIndex] = true;
                expectedIndex++;
            }
        }
    }

    output.numEvents = tracker.numEvents;
    output.numAssociated = tracker.numAssociated;
    output.numUpdates = tracker.numUpdates;
    output.valid = true;

    // --- Causal fixed-lag smoother back-end over the captured events + trace ---
    if (options.smoother && !output.acceptedEvents.empty()) {
        output.smoothed = SmoothOnline(output.acceptedEvents, output.trace, camera,
                                       events[startIndex].timestampUs, events.back().timestampUs,
                                       options.smootherConfig, options.smootherFit,
                                       &output.smootherStats, output.reacquisitionTimesUs);
    }
    return output;
}

}  // namespace lost
