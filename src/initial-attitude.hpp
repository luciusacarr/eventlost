#ifndef INITIAL_ATTITUDE_H
#define INITIAL_ATTITUDE_H

#include "attitude-utils.hpp"
#include "camera.hpp"
#include "decimal.hpp"
#include "event-centroiders.hpp"
#include "event-io.hpp"
#include "event-types.hpp"
#include "star-utils.hpp"

namespace lost {

/// The result of a lost-in-space initialization (or re-acquisition) attempt.
class InitialAttitude {
public:
    /// World-to-camera attitude at the beginning of the solved window.
    Quaternion attitude = Quaternion(DECIMAL(1.0), DECIMAL(0.0), DECIMAL(0.0), DECIMAL(0.0));
    /// Angular velocity seed (rad/s, camera frame). Zero when the flow fit was unreliable.
    Vec3 angularVelocity = {DECIMAL(0.0), DECIMAL(0.0), DECIMAL(0.0)};
    /// Number of stars identified (or inliers, for the chord solver). Zero if the solve failed.
    int numIdentifiedStars = 0;
    /// Whether the solve succeeded. When false, the other fields are meaningless.
    bool valid = false;
};

/// Tuning for SeedAngularVelocity. Defaults match the validated tracker configuration.
class SeedOmegaParams {
public:
    /// Length of the two centroiding sub-windows at the start and end of the baseline, in seconds.
    decimal windowS = DECIMAL(0.03);
    /// Length of the full baseline, in seconds (center-to-center dt is spanS - windowS).
    decimal spanS = DECIMAL(0.16);
    /// Maximum pixel distance for matching a start-window centroid to an end-window centroid.
    decimal maxMatchPx = DECIMAL(22.0);
    /// If the post-fit flow residual RMS exceeds this (px/s), return zero and let the filter converge.
    decimal maxRmsPxPerS = DECIMAL(8.0);
    /// Maximum centroids to detect in each sub-window.
    int maxCentroids = 40;
};

/**
 * Estimate the camera-frame angular velocity from bright-star optical flow: detect centroids in
 * two sub-windows at the start and end of the event window, match them mutually-nearest, and
 * solve the rotational flow model by 3x3 normal equations. The flow basis is computed numerically
 * from the forward model. Returns zero if the fit is unreliable.
 */
Vec3 SeedAngularVelocity(const Event *events, int numEvents, const Quaternion &attitude,
                         const Camera &camera, const SeedOmegaParams &params);

/**
 * An algorithm that acquires an attitude (and an angular-velocity seed) from a window of events
 * with no prior. Used once at startup, and again on every re-acquisition. The event analogue of a
 * LOST StarIdAlgorithm + AttitudeEstimationAlgorithm rolled into one stage.
 */
class InitialAttitudeAlgorithm {
public:
    /**
     * @param input The full recording (algorithms that don't solve from events, like the ground
     * truth one, read their answer from here).
     * @param beginIndex,endIndex The window of input.Events() to solve from.
     * @param catalog For the k-vector algorithm this MUST be the same catalog the database was
     * built from (star indices in the database refer to it).
     * @param database A serialized multi-database containing a pair-distance k-vector database
     * (may be NULL for algorithms that don't use it).
     */
    virtual InitialAttitude Go(const EventInput &input, int beginIndex, int endIndex,
                               const Catalog &catalog, const unsigned char *database) const = 0;
    virtual ~InitialAttitudeAlgorithm() { }
};

/**
 * Lost-in-space via LOST's pyramid star identification on event centroids, plus QUEST.
 * Selected by "kvector". Fast (ms) and robust; fails fast on sparse or streaked fields, which is
 * what re-acquisition wants.
 */
class KVectorInitialAttitudeAlgorithm final : public InitialAttitudeAlgorithm {
public:
    /**
     * @param detectWindowS Only the first detectWindowS seconds of the window are accumulated for
     * centroid detection (the full window is still used for the angular-velocity seed).
     * @param minIdentifiedStars Fewer pyramid identifications than this means failure.
     * @param tolerance,numFalseStars,maxMismatchProbability,cutoff See PyramidStarIdAlgorithm.
     */
    KVectorInitialAttitudeAlgorithm(const EventCentroidParams &centroidParams,
                                    const SeedOmegaParams &seedParams,
                                    decimal detectWindowS, int minIdentifiedStars,
                                    decimal tolerance, int numFalseStars,
                                    decimal maxMismatchProbability, long cutoff)
        : centroidParams(centroidParams), seedParams(seedParams), detectWindowS(detectWindowS),
          minIdentifiedStars(minIdentifiedStars), tolerance(tolerance), numFalseStars(numFalseStars),
          maxMismatchProbability(maxMismatchProbability), cutoff(cutoff) { }

    InitialAttitude Go(const EventInput &input, int beginIndex, int endIndex,
                       const Catalog &catalog, const unsigned char *database) const override;

private:
    EventCentroidParams centroidParams;
    SeedOmegaParams seedParams;
    decimal detectWindowS;
    int minIdentifiedStars;
    decimal tolerance;
    int numFalseStars;
    decimal maxMismatchProbability;
    long cutoff;
};

/**
 * Lost-in-space via pose-invariant 2-star chord matching with inlier counting. Selected by
 * "chord". Slower and less robust than the k-vector algorithm (it exists as the no-database
 * fallback and for cross-validation against the reference implementation).
 */
class ChordInitialAttitudeAlgorithm final : public InitialAttitudeAlgorithm {
public:
    /**
     * @param numHypothesisStars The brightest numHypothesisStars catalog stars generate pair
     * hypotheses; @param numVerificationStars the brightest numVerificationStars are used for
     * inlier scoring.
     * @param chordTolerance Chord-length (2 sin(theta/2)) tolerance for pair matching.
     * @param inlierTolerancePx A detection within this many pixels of a projected catalog star
     * counts as an inlier.
     */
    ChordInitialAttitudeAlgorithm(const EventCentroidParams &centroidParams,
                                  const SeedOmegaParams &seedParams,
                                  decimal detectWindowS, int numHypothesisStars,
                                  int numVerificationStars, int numBrightAnchors,
                                  decimal chordTolerance, decimal inlierTolerancePx)
        : centroidParams(centroidParams), seedParams(seedParams), detectWindowS(detectWindowS),
          numHypothesisStars(numHypothesisStars), numVerificationStars(numVerificationStars),
          numBrightAnchors(numBrightAnchors), chordTolerance(chordTolerance),
          inlierTolerancePx(inlierTolerancePx) { }

    InitialAttitude Go(const EventInput &input, int beginIndex, int endIndex,
                       const Catalog &catalog, const unsigned char *database) const override;

private:
    EventCentroidParams centroidParams;
    SeedOmegaParams seedParams;
    decimal detectWindowS;
    int numHypothesisStars;
    int numVerificationStars;
    int numBrightAnchors;
    decimal chordTolerance;
    decimal inlierTolerancePx;
};

/**
 * "Solve" by reading the bootstrap attitude and angular velocity shipped with the recording.
 * Selected by "gt". Debug/evaluation only: it lets the tracker run with a perfect init, isolating
 * tracking error from initialization error.
 */
class GroundTruthInitialAttitudeAlgorithm final : public InitialAttitudeAlgorithm {
public:
    InitialAttitude Go(const EventInput &input, int beginIndex, int endIndex,
                       const Catalog &catalog, const unsigned char *database) const override;
};

}  // namespace lost

#endif  // INITIAL_ATTITUDE_H
