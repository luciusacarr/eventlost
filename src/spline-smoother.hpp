#ifndef SPLINE_SMOOTHER_H
#define SPLINE_SMOOTHER_H

#include <stdint.h>

#include <vector>

#include "attitude-utils.hpp"
#include "camera.hpp"
#include "decimal.hpp"
#include "event-types.hpp"
#include "so3-spline.hpp"

namespace lost {

/// Spherical linear interpolation between two quaternions (shortest arc).
Quaternion QuaternionSlerp(Quaternion a, Quaternion b, decimal u);

/// Slerp within a time-sorted attitude trajectory (clamped at the ends).
Quaternion InterpolateTrajectory(const std::vector<TimedAttitude> &trajectory, int64_t timestampUs);

/**
 * Self-calibrating velocity-scaled magnitude debias: the event centroid's leading-edge offset is
 * magnitude x speed, so the along-flow shift is z(mag, v) = b(mag) * v. b(mag) (px per px/s) is a
 * sensor property, fit once from the tracker's own residuals (self-supervised: the tracker's
 * attitude identifies the star, hence its magnitude). A velocity floor and clamp keep the
 * correction zero exactly where the flow estimate is fragile.
 */
class Debias {
public:
    static const int kNumBins = 6;  // magnitude bins centered 2.5, 3.5, ..., 7.5

    /// Interpolated b(mag), px per px/s.
    decimal BMag(decimal magnitude) const;
    /// Along-flow shift in pixels for a star of \p magnitude moving at \p pxPerSecond (0 below the floor).
    decimal ZShift(decimal magnitude, decimal pxPerSecond) const;

    decimal b[kNumBins] = {DECIMAL(0.0), DECIMAL(0.0), DECIMAL(0.0),
                           DECIMAL(0.0), DECIMAL(0.0), DECIMAL(0.0)};
    decimal velocityFloor = DECIMAL(20.0);
    decimal maxShiftPx = DECIMAL(2.0);
    bool calibrated = false;
};

/**
 * Fit Debias::b from accepted events before \p trainUntilUs in the high-SNR regime
 * (flow speed above \p velocityFloor): per magnitude bin, the median of along-flow
 * residual / speed.
 */
Debias CalibrateDebias(const std::vector<AcceptedEvent> &accepted,
                       const std::vector<TimedAttitude> &trace, const Camera &camera,
                       int64_t trainUntilUs, decimal velocityFloor = DECIMAL(20.0));

/**
 * Tuning for SmoothOnline. Defaults are the validated smoother operating point.
 * Times are `double`, not #decimal — see SplineEvent for why time never follows the decimal mode.
 */
class SmootherConfig {
public:
    /// Sliding window length, seconds.
    double windowS = 0.30;
    /// Spline knot spacing, seconds.
    double knotS = 0.05;
    /// Output latency: each window emits the attitude at (window end - lag), seconds.
    double lagS = 0.10;
    /// Window slide (and output sample spacing), seconds.
    double outputDtS = 0.05;
    /// Cap on events per window fit (subsampled by stride beyond this).
    int maxEventsPerWindow = 100000;

    /**
     * Number of spline controls a window needs: ceil(windowS / knotS) + 4.
     * SmoothOnline refuses to run unless this is in [4, kMaxSplineControls] — the fit's working
     * arrays are fixed-size for that bound.
     */
    int NumControls() const;
    /// Whether NumControls() is within the supported range (and the times are sane).
    bool IsValid() const;
};

/// Diagnostics from a SmoothOnline run.
class SmootherStats {
public:
    int numWindows = 0;
    double avgIterations = 0;
    double avgFitMs = 0;
    double refitsPerSecond = 0;
    double avgEventsPerWindow = 0;
};

/**
 * The causal fixed-lag smoother: slide a window of length windowS by outputDtS over the
 * time-sorted \p accepted events, fit the SO(3) spline in each window (warm-started from the
 * previous window's controls, re-sampled onto the shifted knots with constant-omega extrapolation
 * at the leading edge — causal), and emit the attitude at (window end - lagS).
 *
 * \p trace (the tracker's attitude samples) seeds the first window's controls and any window
 * after a re-acquisition reset (\p resetsUs; the fit never smooths across a reset).
 * \p debias, when calibrated, shifts each event back along its flow before fitting.
 *
 * Returns an empty trajectory (and logs to stderr) when \p config fails SmootherConfig::IsValid,
 * i.e. when the window/knot ratio would need more spline controls than the fit supports.
 */
std::vector<TimedAttitude> SmoothOnline(const std::vector<AcceptedEvent> &accepted,
                                        const std::vector<TimedAttitude> &trace,
                                        const Camera &camera, int64_t startUs, int64_t endUs,
                                        const SmootherConfig &config, SplineFitParams fitParams,
                                        SmootherStats *stats = NULL,
                                        const std::vector<int64_t> &resetsUs = std::vector<int64_t>(),
                                        const Debias *debias = NULL);

}  // namespace lost

#endif  // SPLINE_SMOOTHER_H
