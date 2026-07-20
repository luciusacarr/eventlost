#ifndef EVENT_PIPELINE_H
#define EVENT_PIPELINE_H

#include <stdint.h>

#include <memory>
#include <utility>
#include <vector>

#include "attitude-utils.hpp"
#include "decimal.hpp"
#include "event-centroiders.hpp"
#include "event-io.hpp"
#include "event-tracker.hpp"
#include "event-types.hpp"
#include "initial-attitude.hpp"
#include "reacquisition.hpp"
#include "spline-smoother.hpp"
#include "star-utils.hpp"

namespace lost {

/**
 * Everything configurable about a tracking run. Defaults are the validated tracker
 * configuration; the track subcommand's option table maps onto this.
 */
class TrackPipelineOptions {
public:
    MekfParams mekf;
    /// Centroiding for the cold-start initialization.
    EventCentroidParams initCentroid;
    /// Centroiding for re-acquisition (more peaks: the field may be streaked).
    EventCentroidParams reacqCentroid;
    SeedOmegaParams seedOmega;

    /// Stars within this many degrees of the boresight become association candidates.
    decimal fovPadDeg = DECIMAL(8.0);
    /// Refresh the candidate set when the boresight has moved this many degrees.
    decimal refreshDeg = DECIMAL(2.0);
    /// Reproject candidates at this interval (the attitude barely moves between events).
    decimal projectIntervalS = DECIMAL(0.003);
    /// Sample the tracker attitude into the trace at this interval (feeds the smoother).
    decimal traceIntervalS = DECIMAL(0.02);

    /// Covariance-scaled association radius (AdaptiveAssocRadius2) instead of the fixed one.
    bool adaptiveGate = false;
    decimal gateBasePx = DECIMAL(4.0);
    decimal gateKSigma = DECIMAL(3.0);
    decimal gateMaxPx = DECIMAL(30.0);

    /**
     * Batch this many associated events per star into a mini-centroid and apply ONE filter
     * update per batch (lower per-update noise). Zero disables batching (one update per event).
     * The smoother capture always records raw events either way.
     */
    int eventBatch = 0;

    bool reacquisition = true;
    decimal reacqRateThreshold = DECIMAL(0.12);
    int reacqWindowEvents = 4000;
    decimal reacqRedetectWindowS = DECIMAL(0.3);
    decimal reacqMinIntervalS = DECIMAL(0.5);
    int reacqMinIdentified = 6;
    int reacqMinEvents = 500;

    /// Lost-in-space initialization (see KVectorInitialAttitudeAlgorithm).
    decimal initDetectWindowS = DECIMAL(0.030);
    int initMinIdentified = 5;
    decimal pyramidTolerance = DECIMAL(0.000523598775598298873);  // 0.03 degrees in radians
    int pyramidNumFalseStars = 100;
    decimal pyramidMaxMismatchProbability = DECIMAL(0.01);
    long pyramidCutoff = 1000;

    /// Run the causal fixed-lag smoother back-end after tracking.
    bool smoother = true;
    SmootherConfig smootherConfig;
    /// Smoother fit tuning; robustScale 3.0 is the validated real-event configuration.
    SplineFitParams smootherFit;

    /**
     * Front-end debias: shift each associated event back along its flow by z(mag, v) before the
     * filter update (the smoother still captures raw events). Off by default; when enabled,
     * Debias::b defaults to the cross-track sensor calibration of the validated tracker.
     */
    bool debiasEkf = false;
    Debias ekfDebias;

    TrackPipelineOptions() {
        reacqCentroid.maxCentroids = 20;
        smootherFit.robustScale = DECIMAL(3.0);
        const decimal kSensorB[Debias::kNumBins] = {DECIMAL(0.006),   DECIMAL(0.007),
                                                    DECIMAL(0.003),   DECIMAL(-0.0005),
                                                    DECIMAL(-0.004),  DECIMAL(0.0)};
        for (int i = 0; i < Debias::kNumBins; i++) ekfDebias.b[i] = kSensorB[i];
    }
};

/// Everything a tracking run produces. The analogue of LOST's PipelineOutput.
class EventPipelineOutput {
public:
    /// Whether initialization succeeded (when false, nothing else is meaningful).
    bool valid = false;
    /// The lost-in-space solution the run started from.
    InitialAttitude initial;
    /// Tracker attitude sampled every traceIntervalS (feeds the smoother).
    std::vector<TimedAttitude> trace;
    /// Gate-accepted events with their associated stars (feeds the smoother).
    std::vector<AcceptedEvent> acceptedEvents;
    /// Tracker attitude at each expected-trajectory timestamp (parallel to the input's
    /// ExpectedTrajectory), with attitudeKnown false where the run ended first.
    std::vector<TimedAttitude> attitudeAtExpected;
    std::vector<bool> attitudeKnown;
    /// Timestamps of successful re-acquisitions.
    std::vector<int64_t> reacquisitionTimesUs;
    /// Smoothed attitude samples (one per window, at window end - lag). Empty if disabled.
    std::vector<TimedAttitude> smoothed;
    SmootherStats smootherStats;

    long numEvents = 0;
    long numAssociated = 0;
    long numUpdates = 0;
    int numCandidateRefreshes = 0;
    int numReacquisitions = 0;
};

/**
 * The event tracking pipeline: lost-in-space initialization, then the per-event loop
 * (predict, associate against cached candidate projections, update), with candidate-set
 * refreshes as the field sweeps and automatic re-acquisition when association collapses.
 * The analogue of LOST's Pipeline, owning the temporal loop that a frame pipeline doesn't need.
 */
class EventPipeline {
public:
    /**
     * @param fullCatalog Catalog used for association candidates (all parsed stars).
     * @param solveCatalog Narrowed catalog the \p database was built from (pyramid indices
     * refer to it).
     * @param database Serialized multi-database containing the pair-distance k-vector index.
     */
    EventPipeline(const TrackPipelineOptions &options, const Catalog &fullCatalog,
                  const Catalog &solveCatalog, std::vector<unsigned char> &&database)
        : options(options), fullCatalog(fullCatalog), solveCatalog(solveCatalog),
          database(std::move(database)) { }

    /// Run the full pipeline over \p input.
    EventPipelineOutput Go(const EventInput &input);

private:
    /// Rebuild the candidate direction/magnitude arrays for stars near the boresight of \p attitude.
    void RefreshCandidates(const Quaternion &attitude);

    TrackPipelineOptions options;
    const Catalog &fullCatalog;
    const Catalog &solveCatalog;
    std::vector<unsigned char> database;

    std::vector<Vec3> candidates;
    std::vector<decimal> candidateMagnitudes;
};

}  // namespace lost

#endif  // EVENT_PIPELINE_H
