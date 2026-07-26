#ifndef EVENT_TRACKER_H
#define EVENT_TRACKER_H

#include <stdint.h>

#include "attitude-utils.hpp"
#include "camera.hpp"
#include "decimal.hpp"
#include "event-types.hpp"
#include "initial-attitude.hpp"

namespace lost {

/// Tuning for MekfTracker. Defaults match the validated tracker configuration.
class MekfParams {
public:
    /// Measurement noise: standard deviation of an event's position around the star, in pixels.
    decimal sigmaPx = DECIMAL(1.5);
    /// Process noise: white-noise PSD on angular velocity, in rad^2/s^3.
    decimal phi = DECIMAL(5e-3);
    /// Fixed association radius: an event associates to the nearest projected candidate within
    /// this many pixels.
    decimal assocRadiusPx = DECIMAL(4.0);
    /// Mahalanobis gate on the 2-DOF innovation; chi-square with 2 DOF, 9.0 is p ~ 0.011.
    decimal gateChi2 = DECIMAL(9.0);
    /// Initial attitude error variance, rad^2 (per axis).
    decimal p0Attitude = DECIMAL(1e-4);
    /// Initial angular velocity error variance, (rad/s)^2 (per axis).
    decimal p0Omega = DECIMAL(1e-3);
    /**
     * Jerk white-noise PSD, rad^2/s^5. Zero (the default) selects the classic 6-DOF
     * constant-omega filter; positive selects the 9-DOF constant-angular-acceleration
     * (white-noise-on-jerk) model, which tracks curved motion with less lag.
     */
    decimal psi = DECIMAL(0.0);
    /// Initial angular acceleration error variance, (rad/s^2)^2 (per axis). 9-DOF only.
    decimal p0Alpha = DECIMAL(1e-2);
    /**
     * Slew scale (rad/s) of the differentiable acceleration gate g(|omega|) = exp(-(|omega|/w0)^2):
     * the acceleration's contribution to the prediction fades smoothly to zero as the slew rate
     * grows past w0 (the constant-acceleration model helps smooth motion but overshoots fast
     * slews). The default effectively disables the gate (always full acceleration). 9-DOF only.
     */
    decimal slewGateW0 = DECIMAL(1e18);
};

/**
 * The 6-DOF asynchronous multiplicative EKF star tracker: one tiny Kalman step per event.
 *
 * State: attitude quaternion (world to camera) and angular velocity (rad/s, camera frame).
 * The error state is 6-DOF (attitude error in the tangent space, plus angular velocity error),
 * with the covariance kept in a fixed 6x6 array. The process model is constant angular velocity
 * with white-noise PSD MekfParams::phi; the measurement model is the pinhole projection of an
 * associated catalog star, one Jacobian and one Joseph-form update per event.
 *
 * Embedded design, inherited from the validated tracker: no heap allocation after Init, all
 * matrices fixed-size arrays, hand-rolled linear algebra for the exact sizes used — the hot path
 * (Predict + Associate + Update) is microseconds per event. Candidate projection buffers are
 * caller-provided for the same reason.
 *
 * Typical per-event cycle (the pipeline drives this):
 *     tracker.Predict(event.timestampUs);
 *     // every few ms: numProjected = tracker.ProjectCandidates(...)
 *     int candidate = tracker.Associate(event.x, event.y, projPx, projPy, projIdx, numProjected);
 *     if (candidate >= 0) tracker.Update(candidateSpatials[candidate], event.x, event.y);
 */
class MekfTracker {
public:
    /**
     * The tracker is not usable until Init: the camera is a placeholder and the state is the
     * identity attitude at rest. Members are fully initialized anyway so that a mistaken
     * pre-Init call returns something defined rather than reading indeterminate storage.
     */
    explicit MekfTracker(const MekfParams &params)
        : params(params), camera(DECIMAL(1.0), 1, 1),
          attitude(DECIMAL(1.0), DECIMAL(0.0), DECIMAL(0.0), DECIMAL(0.0)),
          accelModel(params.psi > DECIMAL(0.0)) { }

    /// (Re)start the filter from a solved initial attitude at \p timestampUs.
    void Init(const InitialAttitude &initial, int64_t timestampUs, const Camera &camera);

    /**
     * Propagate state and covariance forward to \p timestampUs (no-op if not later than the
     * current filter time).
     */
    void Predict(int64_t timestampUs);

    /**
     * Project candidate catalog star directions into caller-provided pixel buffers.
     * @param candidates,numCandidates Unit vectors (celestial frame) of the candidate stars.
     * @param outPx,outPy,outIndex Caller-provided buffers of at least numCandidates entries; on
     * return the first M entries hold the pixel positions and original candidate indices of the
     * in-frame stars.
     * @return M, the number of candidates that project onto the sensor.
     *
     * The attitude barely moves between events, so the pipeline calls this every few
     * milliseconds and reuses the result for association in between — keeping the hot loop cheap.
     */
    int ProjectCandidates(const Vec3 *candidates, int numCandidates,
                          decimal *outPx, decimal *outPy, int *outIndex) const;

    /**
     * Nearest projected candidate within the association radius, or -1.
     * @param radius2 Association radius squared in px^2; negative means use the fixed
     * MekfParams::assocRadiusPx.
     * @return The candidate's original index (as recorded by ProjectCandidates), or -1.
     */
    int Associate(decimal px, decimal py, const decimal *projPx, const decimal *projPy,
                  const int *projIndex, int numProjected, decimal radius2 = DECIMAL(-1.0)) const;

    /**
     * Confidence-scaled association radius squared, for passing to Associate: the attitude-error
     * covariance projects to a pixel position uncertainty (sigma ~ focal * sigma_attitude), and
     * the radius is \p basePx (converged precision) widened by \p kSigma of that, capped at
     * \p maxPx. Tight when locked, wide after drift or re-acquisition — the principled form of a
     * hand-tuned adaptive radius, driven by the filter's own confidence.
     */
    decimal AdaptiveAssocRadius2(decimal basePx, decimal kSigma, decimal maxPx) const;

    /**
     * Kalman update from one event at (\p px, \p py) associated to the catalog star with unit
     * vector \p starSpatial.
     * @return true if the update was applied; false if the star is behind the camera, the
     * innovation covariance is singular, or the innovation fails the Mahalanobis gate.
     */
    bool Update(const Vec3 &starSpatial, decimal px, decimal py);

    /// Current attitude estimate (world to camera).
    const Quaternion &Attitude() const { return attitude; }
    /// Current angular velocity estimate (rad/s, camera frame).
    const Vec3 &AngularVelocity() const { return angularVelocity; }
    /// Current angular acceleration estimate (rad/s^2, camera frame). Zero in 6-DOF mode.
    const Vec3 &AngularAcceleration() const { return angularAcceleration; }
    /// Whether the 9-DOF constant-acceleration model is active (MekfParams::psi > 0).
    bool IsAccelModel() const { return accelModel; }
    /// Current filter time in microseconds.
    int64_t TimestampUs() const { return timestampUs; }
    /// Error covariance entry (row, column): 6x6 in constant-omega mode, 9x9 in accel mode. For tests.
    decimal CovarianceEntry(int row, int column) const {
        return accelModel ? covariance9[row * 9 + column] : covariance[row * 6 + column];
    }

    /// Events seen (every Predict call). Diagnostic.
    long numEvents = 0;
    /// Events that associated to a candidate. Diagnostic.
    long numAssociated = 0;
    /// Updates that passed the gate and were applied. Diagnostic.
    long numUpdates = 0;

private:
    void PredictAccel(decimal dt);
    bool UpdateAccel(const Vec3 &starSpatial, decimal px, decimal py);

    MekfParams params;
    Camera camera;
    Quaternion attitude;
    Vec3 angularVelocity = {DECIMAL(0.0), DECIMAL(0.0), DECIMAL(0.0)};
    Vec3 angularAcceleration = {DECIMAL(0.0), DECIMAL(0.0), DECIMAL(0.0)};
    bool accelModel;
    int64_t timestampUs = 0;
    decimal covariance[36] = {DECIMAL(0.0)};
    decimal covariance9[81] = {DECIMAL(0.0)};
};

}  // namespace lost

#endif  // EVENT_TRACKER_H
