#ifndef SO3_SPLINE_H
#define SO3_SPLINE_H

#include <vector>

#include "attitude-utils.hpp"
#include "camera.hpp"
#include "decimal.hpp"

namespace lost {

/// Maximum spline controls per fit window (3 * 32 = 96 unknowns).
const int kMaxSplineControls = 32;

/**
 * One measurement for the spline fit: a gate-accepted event and its associated star.
 *
 * Times are seconds and are always `double`, never #decimal: a float-mode build would quantize
 * an absolute sensor timestamp to ~2 us at 30 s and to hundreds of us at hour-scale clocks,
 * which is exactly the precision the int64-microsecond Event representation exists to preserve.
 * Time is a coordinate, not a physical quantity that follows the decimal mode.
 */
class SplineEvent {
public:
    SplineEvent() = default;
    SplineEvent(double t, decimal px, decimal py, const Vec3 &star, decimal magnitude)
        : t(t), px(px), py(py), star(star), magnitude(magnitude) { }

    double t = 0.0;
    decimal px = DECIMAL(0.0);
    decimal py = DECIMAL(0.0);
    /// Unit vector to the associated catalog star, celestial frame.
    Vec3 star = {DECIMAL(0.0), DECIMAL(0.0), DECIMAL(0.0)};
    decimal magnitude = DECIMAL(0.0);
};

/// Normalize a quaternion (identity for degenerate input).
Quaternion NormalizedQuaternion(const Quaternion &q);

/// SO(3) exponential: rotation vector to quaternion.
Quaternion So3Exp(const Vec3 &v);

/// SO(3) logarithm: quaternion to rotation vector (angle wrapped to [-pi, pi]).
Vec3 So3Log(const Quaternion &q);

/**
 * Evaluate a cumulative cubic B-spline of control quaternions at time \p t.
 * Controls sit at uniform knots tau_k = t0 + k * knotDt; the attitude at \p t depends on the four
 * controls of its segment: q(t) = C[s] * Exp(lam1 d1) * Exp(lam2 d2) * Exp(lam3 d3), with
 * d_j = Log(C[s+j-1]^-1 C[s+j]) and lam from the cumulative cubic B-spline basis.
 * \p t is clamped to the spline's support.
 * @param numControls Must be at least 4 (a cubic segment needs four controls). Fewer returns the
 * first control (or identity when there are none) rather than reading out of bounds.
 */
Quaternion So3SplineQuery(const Quaternion *controls, int numControls, double t0, double knotDt,
                          double t);

/**
 * Analytic residual and Jacobian block for one event: the whitened reprojection residual r[2] and
 * its derivative with respect to right-perturbations of the event's four support controls
 * (jacobian[2][12]). The derivative chains the pixel Jacobian, -R(q)[star]x, and the
 * cumulative-B-spline control derivatives via SO(3) right-Jacobians and adjoints.
 * Zeroed when the star is behind the camera, or when \p numControls is less than 4.
 */
void So3SplineResidualBlock(const Quaternion *controls, int numControls, double t0, double knotDt,
                            const Camera &camera, const SplineEvent &event, decimal invSigma,
                            decimal residual[2], decimal jacobian[2][12]);

/// Tuning for FitSo3Spline. Defaults match the validated smoother configuration.
class SplineFitParams {
public:
    /// Measurement noise: event position standard deviation, pixels.
    decimal sigmaPx = DECIMAL(1.5);
    /// Tikhonov pull of the control perturbations toward the warm start.
    decimal ridge = DECIMAL(1e-3);
    /// WNOJ jerk-smoothness prior weight (penalizes the second difference of control increments).
    decimal jerkWeight = DECIMAL(1e7);
    /// Maximum Gauss-Newton iterations.
    int iterations = 8;
    /// Levenberg damping added to the normal-equation diagonal.
    decimal lm = DECIMAL(1e-6);
    /// Use the analytic per-event Jacobian instead of forward differences.
    bool analytic = true;
    /**
     * IRLS soft-L1 robust scale in whitened residual units; zero = pure L2. Down-weights outlier
     * events (streaks, mis-associations) each iteration; the jerk/ridge priors stay quadratic.
     */
    decimal robustScale = DECIMAL(0.0);
};

/**
 * Fit the spline to a window of events by dense Gauss-Newton, in place: \p controls is the warm
 * start on entry and the fitted controls on return (the warm start also anchors the ridge prior).
 * The system is tiny, solved by Cholesky each iteration.
 * @param numControls Must be in [4, kMaxSplineControls]; the fixed-size working arrays are sized
 * for that bound. Out-of-range values leave \p controls untouched — callers that let users choose
 * a window/knot ratio must validate before calling (see SmootherConfig::IsValid).
 * @return The number of iterations taken (zero is legitimate: a non-positive-definite normal
 * matrix stops the first iteration), or -1 if \p numControls is out of range.
 */
int FitSo3Spline(const std::vector<SplineEvent> &events, Quaternion *controls, int numControls,
                 double t0, double knotDt, const Camera &camera, const SplineFitParams &params);

}  // namespace lost

#endif  // SO3_SPLINE_H
