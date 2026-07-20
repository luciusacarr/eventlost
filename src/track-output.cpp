#include "track-output.hpp"

#include <math.h>

#include <algorithm>
#include <vector>

#include "spline-smoother.hpp"

namespace lost {

decimal AttitudeDifferenceArcsec(const Quaternion &a, const Quaternion &b) {
    Quaternion error = a.Conjugate() * b;
    decimal w = DECIMAL_ABS(error.real);
    if (w > DECIMAL(1.0)) w = DECIMAL(1.0);
    return DECIMAL(2.0) * DECIMAL_ACOS(w) * DECIMAL(180.0) / DECIMAL_M_PI * DECIMAL(3600.0);
}

TrackComparison CompareTrackOutput(const EventPipelineOutput &output,
                                   const std::vector<TimedAttitude> &expected) {
    TrackComparison result;
    std::vector<decimal> errors;
    for (size_t i = 0; i + 1 < expected.size(); i++) {
        if (i >= output.attitudeKnown.size() || !output.attitudeKnown[i] || !output.attitudeKnown[i + 1]) {
            continue;
        }
        Quaternion trackerDelta = output.attitudeAtExpected[i].attitude.Conjugate() *
                                  output.attitudeAtExpected[i + 1].attitude;
        Quaternion expectedDelta = expected[i].attitude.Conjugate() * expected[i + 1].attitude;
        errors.push_back(AttitudeDifferenceArcsec(trackerDelta, expectedDelta));
    }
    result.numIntervals = (int)errors.size();
    if (!errors.empty()) {
        std::sort(errors.begin(), errors.end());
        result.trackerArcsecMedian = errors[errors.size() / 2];
        result.valid = true;
    }

    // Smoothed trajectory: same delta metric, restricted to intervals inside the smoothed span.
    if (!output.smoothed.empty()) {
        std::vector<decimal> smootherErrors;
        for (size_t i = 0; i + 1 < expected.size(); i++) {
            if (i >= output.attitudeKnown.size() || !output.attitudeKnown[i] || !output.attitudeKnown[i + 1]) {
                continue;
            }
            if (expected[i].timestampUs < output.smoothed.front().timestampUs ||
                expected[i + 1].timestampUs > output.smoothed.back().timestampUs) {
                continue;
            }
            Quaternion smoothedDelta =
                InterpolateTrajectory(output.smoothed, expected[i].timestampUs).Conjugate() *
                InterpolateTrajectory(output.smoothed, expected[i + 1].timestampUs);
            Quaternion expectedDelta = expected[i].attitude.Conjugate() * expected[i + 1].attitude;
            smootherErrors.push_back(AttitudeDifferenceArcsec(smoothedDelta, expectedDelta));
        }
        result.smootherNumIntervals = (int)smootherErrors.size();
        if (!smootherErrors.empty()) {
            std::sort(smootherErrors.begin(), smootherErrors.end());
            result.smootherArcsecMedian = smootherErrors[smootherErrors.size() / 2];
            result.smootherValid = true;
        }
    }
    return result;
}

void PrintTrackSummary(const EventPipelineOutput &output, const TrackComparison &comparison,
                       double wallSecondsPerEvent, std::ostream *stream) {
    std::ostream &os = *stream;
    os << "initial_attitude_known " << (output.valid ? 1 : 0) << std::endl;
    if (!output.valid) return;
    os << "initial_num_identified " << output.initial.numIdentifiedStars << std::endl;
    os << "num_events_processed " << output.numEvents << std::endl;
    os << "association_rate " << (output.numEvents > 0 ? (double)output.numAssociated / output.numEvents : 0.0)
       << std::endl;
    os << "num_updates " << output.numUpdates << std::endl;
    os << "num_candidate_refreshes " << output.numCandidateRefreshes << std::endl;
    os << "num_reacquisitions " << output.numReacquisitions << std::endl;
    for (int64_t t : output.reacquisitionTimesUs) {
        os << "reacquisition_at_s " << TimestampUsToS(t) << std::endl;
    }
    if (comparison.valid) {
        os << "tracker_num_intervals " << comparison.numIntervals << std::endl;
        os << "tracker_arcsec_median " << comparison.trackerArcsecMedian << std::endl;
    }
    if (!output.smoothed.empty()) {
        os << "smoother_num_windows " << output.smootherStats.numWindows << std::endl;
        os << "smoother_accepted_events " << output.acceptedEvents.size() << std::endl;
        os << "smoother_avg_fit_ms " << output.smootherStats.avgFitMs << std::endl;
        os << "smoother_refits_per_s " << output.smootherStats.refitsPerSecond << std::endl;
    }
    if (comparison.smootherValid) {
        os << "smoother_num_intervals " << comparison.smootherNumIntervals << std::endl;
        os << "smoother_arcsec_median " << comparison.smootherArcsecMedian << std::endl;
        if (comparison.valid && comparison.trackerArcsecMedian > DECIMAL(0.0)) {
            os << "smoother_over_tracker_ratio "
               << comparison.smootherArcsecMedian / comparison.trackerArcsecMedian << std::endl;
        }
    }
    if (wallSecondsPerEvent > 0) {
        os << "microseconds_per_event " << wallSecondsPerEvent * 1e6 << std::endl;
        os << "million_events_per_second " << 1.0 / wallSecondsPerEvent / 1e6 << std::endl;
    }
}

}  // namespace lost
