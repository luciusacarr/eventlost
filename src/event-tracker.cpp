#include "event-tracker.hpp"

#include <math.h>

namespace lost {

// Fixed-size 6x6 helpers (row-major), hand-rolled to keep the hot loop dependency-free.

/// out = A * B
static void Mat6Mul(const decimal A[36], const decimal B[36], decimal out[36]) {
    for (int i = 0; i < 6; i++) {
        for (int j = 0; j < 6; j++) {
            decimal sum = DECIMAL(0.0);
            for (int k = 0; k < 6; k++) sum += A[i * 6 + k] * B[k * 6 + j];
            out[i * 6 + j] = sum;
        }
    }
}

/// out = A * B^T
static void Mat6MulTransposed(const decimal A[36], const decimal B[36], decimal out[36]) {
    for (int i = 0; i < 6; i++) {
        for (int j = 0; j < 6; j++) {
            decimal sum = DECIMAL(0.0);
            for (int k = 0; k < 6; k++) sum += A[i * 6 + k] * B[j * 6 + k];
            out[i * 6 + j] = sum;
        }
    }
}

/// q * smallquat(rotation vector), normalized. The multiplicative attitude injection/propagation.
static Quaternion RightMultiplyRotationVector(const Quaternion &q, const decimal vector[3]) {
    decimal magnitude = DECIMAL_SQRT(vector[0] * vector[0] + vector[1] * vector[1] + vector[2] * vector[2]);
    Quaternion delta;
    if (magnitude < DECIMAL(1e-12)) {
        // Small-angle: quat ~ (1, v/2). Only reached by Update; Predict guards magnitude itself.
        delta = Quaternion(DECIMAL(1.0), DECIMAL(0.5) * vector[0], DECIMAL(0.5) * vector[1],
                           DECIMAL(0.5) * vector[2]);
    } else {
        decimal half = DECIMAL(0.5) * magnitude;
        decimal scale = DECIMAL_SIN(half) / magnitude;
        delta = Quaternion(DECIMAL_COS(half), vector[0] * scale, vector[1] * scale, vector[2] * scale);
    }
    Quaternion result = q * delta;
    decimal norm = DECIMAL_SQRT(result.real * result.real + result.i * result.i +
                                result.j * result.j + result.k * result.k);
    result.real /= norm;
    result.i /= norm;
    result.j /= norm;
    result.k /= norm;
    return result;
}

void MekfTracker::Init(const InitialAttitude &initial, int64_t initTimestampUs, const Camera &initCamera) {
    attitude = initial.attitude;
    angularVelocity = initial.angularVelocity;
    angularAcceleration = {DECIMAL(0.0), DECIMAL(0.0), DECIMAL(0.0)};
    camera = initCamera;
    timestampUs = initTimestampUs;
    accelModel = params.psi > DECIMAL(0.0);
    if (accelModel) {
        for (int i = 0; i < 81; i++) covariance9[i] = DECIMAL(0.0);
        for (int i = 0; i < 3; i++) {
            covariance9[i * 9 + i] = params.p0Attitude;
            covariance9[(i + 3) * 9 + (i + 3)] = params.p0Omega;
            covariance9[(i + 6) * 9 + (i + 6)] = params.p0Alpha;
        }
    } else {
        for (int i = 0; i < 36; i++) covariance[i] = DECIMAL(0.0);
        for (int i = 0; i < 3; i++) {
            covariance[i * 6 + i] = params.p0Attitude;
            covariance[(i + 3) * 6 + (i + 3)] = params.p0Omega;
        }
    }
}

void MekfTracker::Predict(int64_t newTimestampUs) {
    if (newTimestampUs <= timestampUs) return;
    decimal dt = TimestampUsToS(newTimestampUs - timestampUs);
    if (accelModel) {
        PredictAccel(dt);
        timestampUs = newTimestampUs;
        return;
    }

    // State: q <- q (x) Qrot(omega, |omega| dt) — right-multiplication matches the reference
    // integration convention (geometry.attitude_at).
    decimal magnitude = DECIMAL_SQRT(angularVelocity.x * angularVelocity.x +
                                     angularVelocity.y * angularVelocity.y +
                                     angularVelocity.z * angularVelocity.z);
    if (magnitude > DECIMAL(1e-15)) {
        decimal rotation[3] = {angularVelocity.x * dt, angularVelocity.y * dt, angularVelocity.z * dt};
        attitude = RightMultiplyRotationVector(attitude, rotation);
    }

    // Covariance: P <- F P F^T + Q with F = [[A, dt*I],[0, I]], A = I - [omega]x dt. Exploiting
    // the block structure avoids two full 6x6 matmuls: writing P in 3x3 blocks
    // [[P11,P12],[P21,P22]],
    //   M1 = A P11 + dt P21,  M2 = A P12 + dt P22
    //   P11' = M1 A^T + dt M2,  P12' = M2,  P22' = P22,  P21' = P12'^T   (P stays symmetric)
    const decimal w0 = angularVelocity.x, w1 = angularVelocity.y, w2 = angularVelocity.z;
    const decimal A[9] = { DECIMAL(1.0),  w2 * dt,      -w1 * dt,
                          -w2 * dt,       DECIMAL(1.0),  w0 * dt,
                           w1 * dt,      -w0 * dt,       DECIMAL(1.0) };
    decimal P11[9], P12[9], P21[9], P22[9];
    for (int a = 0; a < 3; a++) {
        for (int b = 0; b < 3; b++) {
            P11[a * 3 + b] = covariance[a * 6 + b];
            P12[a * 3 + b] = covariance[a * 6 + (b + 3)];
            P21[a * 3 + b] = covariance[(a + 3) * 6 + b];
            P22[a * 3 + b] = covariance[(a + 3) * 6 + (b + 3)];
        }
    }
    auto mul3 = [](const decimal *X, const decimal *Y, decimal *out) {
        for (int a = 0; a < 3; a++)
            for (int b = 0; b < 3; b++) {
                decimal sum = DECIMAL(0.0);
                for (int k = 0; k < 3; k++) sum += X[a * 3 + k] * Y[k * 3 + b];
                out[a * 3 + b] = sum;
            }
    };
    auto mul3Transposed = [](const decimal *X, const decimal *Y, decimal *out) {  // X * Y^T
        for (int a = 0; a < 3; a++)
            for (int b = 0; b < 3; b++) {
                decimal sum = DECIMAL(0.0);
                for (int k = 0; k < 3; k++) sum += X[a * 3 + k] * Y[b * 3 + k];
                out[a * 3 + b] = sum;
            }
    };
    decimal M1[9], M2[9], AP11[9], AP12[9], M1At[9];
    mul3(A, P11, AP11);
    mul3(A, P12, AP12);
    for (int i = 0; i < 9; i++) {
        M1[i] = AP11[i] + dt * P21[i];
        M2[i] = AP12[i] + dt * P22[i];
    }
    mul3Transposed(M1, A, M1At);
    decimal q3 = params.phi * dt * dt * dt / DECIMAL(3.0);
    decimal q2 = params.phi * dt * dt / DECIMAL(2.0);
    decimal q1 = params.phi * dt;
    for (int a = 0; a < 3; a++) {
        for (int b = 0; b < 3; b++) {
            decimal p11 = M1At[a * 3 + b] + dt * M2[a * 3 + b];  // P11' = M1 A^T + dt M2
            decimal p12 = M2[a * 3 + b];                          // P12' = M2
            decimal p22 = P22[a * 3 + b];                         // P22' = P22
            if (a == b) {
                p11 += q3;
                p12 += q2;
                p22 += q1;
            }
            covariance[a * 6 + b] = p11;
            covariance[a * 6 + (b + 3)] = p12;
            covariance[(a + 3) * 6 + (b + 3)] = p22;
            covariance[(a + 3) * 6 + b] = M2[b * 3 + a] + (a == b ? q2 : DECIMAL(0.0));  // P21' = P12'^T
        }
    }
    timestampUs = newTimestampUs;
}

int MekfTracker::ProjectCandidates(const Vec3 *candidates, int numCandidates,
                                   decimal *outPx, decimal *outPy, int *outIndex) const {
    int numProjected = 0;
    for (int i = 0; i < numCandidates; i++) {
        Vec3 inCamera = attitude.Rotate(candidates[i]);
        if (inCamera.x <= DECIMAL(1e-9)) continue;
        decimal focalFactor = camera.FocalLength() / inCamera.x;
        decimal px = -inCamera.y * focalFactor + camera.XCenter();
        decimal py = -inCamera.z * focalFactor + camera.YCenter();
        if (px < DECIMAL(0.0) || px >= (decimal)camera.XResolution() ||
            py < DECIMAL(0.0) || py >= (decimal)camera.YResolution()) continue;
        outPx[numProjected] = px;
        outPy[numProjected] = py;
        outIndex[numProjected] = i;
        numProjected++;
    }
    return numProjected;
}

decimal MekfTracker::AdaptiveAssocRadius2(decimal basePx, decimal kSigma, decimal maxPx) const {
    const decimal *P = accelModel ? covariance9 : covariance;
    int n = accelModel ? 9 : 6;
    decimal attitudeVariance = (P[0] + P[n + 1] + P[2 * n + 2]) / DECIMAL(3.0);  // mean, rad^2
    decimal sigmaPx = camera.FocalLength() *
                      DECIMAL_SQRT(attitudeVariance > DECIMAL(0.0) ? attitudeVariance : DECIMAL(0.0));
    decimal radius = DECIMAL_SQRT(basePx * basePx + (kSigma * sigmaPx) * (kSigma * sigmaPx));
    return radius > maxPx ? maxPx * maxPx : radius * radius;
}

int MekfTracker::Associate(decimal px, decimal py, const decimal *projPx, const decimal *projPy,
                           const int *projIndex, int numProjected, decimal radius2) const {
    int best = -1;
    decimal bestDistance2 = radius2 < DECIMAL(0.0) ? params.assocRadiusPx * params.assocRadiusPx : radius2;
    for (int k = 0; k < numProjected; k++) {
        decimal dx = projPx[k] - px, dy = projPy[k] - py;
        decimal distance2 = dx * dx + dy * dy;
        if (distance2 <= bestDistance2) {
            bestDistance2 = distance2;
            best = projIndex[k];
        }
    }
    return best;
}

bool MekfTracker::Update(const Vec3 &starSpatial, decimal px, decimal py) {
    if (accelModel) return UpdateAccel(starSpatial, px, py);
    // Predicted measurement.
    Vec3 inCamera = attitude.Rotate(starSpatial);
    if (inCamera.x <= DECIMAL(1e-9)) return false;
    decimal focalFactor = camera.FocalLength() / inCamera.x;
    decimal hx = -inCamera.y * focalFactor + camera.XCenter();
    decimal hy = -inCamera.z * focalFactor + camera.YCenter();
    decimal yx = px - hx, yy = py - hy;  // innovation

    // H = [ Hcam * R(q) , 0 ]  (2x6), with Hcam (2x3) = pixel_jac(inCamera) * (-[inCamera]x).
    decimal X = inCamera.x, Y = inCamera.y, Z = inCamera.z, f = camera.FocalLength();
    decimal Jp[6] = { Y * f / (X * X), -f / X,        DECIMAL(0.0),      // d px / d inCamera
                      Z * f / (X * X),  DECIMAL(0.0), -f / X };          // d py / d inCamera
    decimal S0[9] = { DECIMAL(0.0),  Z,            -Y,
                     -Z,             DECIMAL(0.0),  X,
                      Y,            -X,             DECIMAL(0.0) };      // -[inCamera]x
    decimal Hc[6];
    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 3; j++) {
            decimal sum = DECIMAL(0.0);
            for (int k = 0; k < 3; k++) sum += Jp[i * 3 + k] * S0[k * 3 + j];
            Hc[i * 3 + j] = sum;
        }
    }
    Mat3 R = QuaternionToDCM(attitude);
    decimal H[12];
    for (int i = 0; i < 12; i++) H[i] = DECIMAL(0.0);
    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 3; j++) {
            decimal sum = DECIMAL(0.0);
            for (int k = 0; k < 3; k++) sum += Hc[i * 3 + k] * R.At(k, j);
            H[i * 6 + j] = sum;
        }
    }
    // PHt = P * H^T  (6x2)
    decimal PHt[12];
    for (int i = 0; i < 6; i++) {
        for (int c = 0; c < 2; c++) {
            decimal sum = DECIMAL(0.0);
            for (int k = 0; k < 6; k++) sum += covariance[i * 6 + k] * H[c * 6 + k];
            PHt[i * 2 + c] = sum;
        }
    }
    // S = H * PHt + sigma2 I  (2x2)
    decimal sigma2 = params.sigmaPx * params.sigmaPx;
    decimal S00 = DECIMAL(0.0), S01 = DECIMAL(0.0), S10 = DECIMAL(0.0), S11 = DECIMAL(0.0);
    for (int k = 0; k < 6; k++) {
        S00 += H[0 * 6 + k] * PHt[k * 2 + 0];
        S01 += H[0 * 6 + k] * PHt[k * 2 + 1];
        S10 += H[1 * 6 + k] * PHt[k * 2 + 0];
        S11 += H[1 * 6 + k] * PHt[k * 2 + 1];
    }
    S00 += sigma2;
    S11 += sigma2;
    decimal det = S00 * S11 - S01 * S10;
    if (DECIMAL_ABS(det) < DECIMAL(1e-12)) return false;
    decimal Si00 = S11 / det, Si01 = -S01 / det, Si10 = -S10 / det, Si11 = S00 / det;
    // Mahalanobis gate.
    decimal mahalanobis = yx * (Si00 * yx + Si01 * yy) + yy * (Si10 * yx + Si11 * yy);
    if (mahalanobis > params.gateChi2) return false;
    // K = PHt * Sinv  (6x2)
    decimal K[12];
    for (int i = 0; i < 6; i++) {
        K[i * 2 + 0] = PHt[i * 2 + 0] * Si00 + PHt[i * 2 + 1] * Si10;
        K[i * 2 + 1] = PHt[i * 2 + 0] * Si01 + PHt[i * 2 + 1] * Si11;
    }
    // dx = K * y  (6)
    decimal dx[6];
    for (int i = 0; i < 6; i++) dx[i] = K[i * 2 + 0] * yx + K[i * 2 + 1] * yy;
    // Inject: q <- q (x) smallquat(dbeta); omega += domega.
    attitude = RightMultiplyRotationVector(attitude, dx);
    angularVelocity.x += dx[3];
    angularVelocity.y += dx[4];
    angularVelocity.z += dx[5];
    // Joseph form: P = (I-KH) P (I-KH)^T + K sigma2 K^T.
    decimal IKH[36];
    for (int i = 0; i < 6; i++) {
        for (int j = 0; j < 6; j++) {
            decimal value = (i == j) ? DECIMAL(1.0) : DECIMAL(0.0);
            value -= K[i * 2 + 0] * H[0 * 6 + j] + K[i * 2 + 1] * H[1 * 6 + j];
            IKH[i * 6 + j] = value;
        }
    }
    decimal temp[36], newP[36];
    Mat6Mul(IKH, covariance, temp);
    Mat6MulTransposed(temp, IKH, newP);
    for (int i = 0; i < 6; i++)
        for (int j = 0; j < 6; j++)
            newP[i * 6 + j] += sigma2 * (K[i * 2 + 0] * K[j * 2 + 0] + K[i * 2 + 1] * K[j * 2 + 1]);
    for (int i = 0; i < 36; i++) covariance[i] = newP[i];
    numUpdates++;
    return true;
}

// ====================== 9-DOF constant-acceleration (white-noise-on-jerk) path ======================
// Same formulation as the validated tracker's accel mode: state [q, omega, alpha]; error
// [dbeta, domega, dalpha]; jerk PSD psi. Reduces to the 6-DOF behaviour as psi -> 0 with a zero
// alpha prior.

void MekfTracker::PredictAccel(decimal dt) {
    const decimal w0[3] = {angularVelocity.x, angularVelocity.y, angularVelocity.z};
    // Differentiable slew gate: scale the acceleration's prediction contribution by g(|w|) in [0,1].
    decimal wMagnitude = DECIMAL_SQRT(w0[0] * w0[0] + w0[1] * w0[1] + w0[2] * w0[2]);
    decimal gateRatio = wMagnitude / params.slewGateW0;
    decimal gate = DECIMAL_EXP(-gateRatio * gateRatio);  // 1 at low slew, -> 0 at high slew (smooth)
    const decimal aEff[3] = {angularAcceleration.x * gate, angularAcceleration.y * gate,
                             angularAcceleration.z * gate};
    // State: rotate by phi_vec = omega*dt + 0.5*aEff*dt^2; then omega += aEff*dt.
    decimal rotation[3];
    for (int i = 0; i < 3; i++) rotation[i] = w0[i] * dt + DECIMAL(0.5) * aEff[i] * dt * dt;
    decimal magnitude = DECIMAL_SQRT(rotation[0] * rotation[0] + rotation[1] * rotation[1] +
                                     rotation[2] * rotation[2]);
    if (magnitude > DECIMAL(1e-15)) {
        attitude = RightMultiplyRotationVector(attitude, rotation);
    }
    angularVelocity.x += aEff[0] * dt;
    angularVelocity.y += aEff[1] * dt;
    angularVelocity.z += aEff[2] * dt;
    // Covariance: newP = F P9 F^T + Q, exploiting F's triple-integrator SPARSITY.
    // F = I + U with only blocks U[0:3,0:3]=-[w]x dt, U[0:3,3:6]=dt I, U[0:3,6:9]=dt^2/2 I,
    // U[3:6,6:9]=dt I (rows 6:8 of F are identity). applyFLeft(M) = F@M touches only rows 0-5 and
    // costs one 3x3*3x9 skew-multiply (the only mults) instead of a full 9x9 matmul.
    const decimal halfDt2 = DECIMAL(0.5) * dt * dt;
    // Bx = -[w]x dt (3x3)
    const decimal Bx[9] = { DECIMAL(0.0),  w0[2] * dt,   -w0[1] * dt,
                           -w0[2] * dt,    DECIMAL(0.0),  w0[0] * dt,
                            w0[1] * dt,   -w0[0] * dt,    DECIMAL(0.0) };
    auto applyFLeft = [&](const decimal M[81], decimal out[81]) {
        for (int j = 0; j < 9; j++) {
            // rows 0-2: M[a][j] + (Bx@M[0:3])[a][j] + dt*M[a+3][j] + halfDt2*M[a+6][j]
            for (int a = 0; a < 3; a++) {
                decimal bx = Bx[a * 3 + 0] * M[0 * 9 + j] + Bx[a * 3 + 1] * M[1 * 9 + j] +
                             Bx[a * 3 + 2] * M[2 * 9 + j];
                out[a * 9 + j] = M[a * 9 + j] + bx + dt * M[(a + 3) * 9 + j] + halfDt2 * M[(a + 6) * 9 + j];
            }
            // rows 3-5: M[a+3][j] + dt*M[a+6][j]
            for (int a = 0; a < 3; a++) out[(a + 3) * 9 + j] = M[(a + 3) * 9 + j] + dt * M[(a + 6) * 9 + j];
            // rows 6-8: unchanged
            for (int a = 0; a < 3; a++) out[(a + 6) * 9 + j] = M[(a + 6) * 9 + j];
        }
    };
    decimal G[81], GT[81], newP[81];
    applyFLeft(covariance9, G);                          // G = F P9
    for (int i = 0; i < 9; i++)
        for (int j = 0; j < 9; j++) GT[j * 9 + i] = G[i * 9 + j];  // GT = G^T = P9 F^T
    applyFLeft(GT, newP);                                // newP = F (P9 F^T) = F P9 F^T
    // + Q (discrete WNOJ, PSD psi): scaled-identity blocks -> add only to in-block diagonals.
    const decimal d = dt, d2 = d * d, d3 = d2 * d, d4 = d3 * d, d5 = d4 * d;
    const decimal q11 = params.psi * d5 / DECIMAL(20.0), q12 = params.psi * d4 / DECIMAL(8.0),
                  q13 = params.psi * d3 / DECIMAL(6.0),  q22 = params.psi * d3 / DECIMAL(3.0),
                  q23 = params.psi * d2 / DECIMAL(2.0),  q33 = params.psi * d;
    for (int a = 0; a < 3; a++) {
        newP[a * 9 + a]             += q11;
        newP[a * 9 + (a + 3)]       += q12;
        newP[a * 9 + (a + 6)]       += q13;
        newP[(a + 3) * 9 + a]       += q12;
        newP[(a + 3) * 9 + (a + 3)] += q22;
        newP[(a + 3) * 9 + (a + 6)] += q23;
        newP[(a + 6) * 9 + a]       += q13;
        newP[(a + 6) * 9 + (a + 3)] += q23;
        newP[(a + 6) * 9 + (a + 6)] += q33;
    }
    for (int i = 0; i < 81; i++) covariance9[i] = newP[i];
}

bool MekfTracker::UpdateAccel(const Vec3 &starSpatial, decimal px, decimal py) {
    // Predicted measurement.
    Vec3 inCamera = attitude.Rotate(starSpatial);
    if (inCamera.x <= DECIMAL(1e-9)) return false;
    decimal focalFactor = camera.FocalLength() / inCamera.x;
    decimal hx = -inCamera.y * focalFactor + camera.XCenter();
    decimal hy = -inCamera.z * focalFactor + camera.YCenter();
    decimal yx = px - hx, yy = py - hy;

    decimal X = inCamera.x, Y = inCamera.y, Z = inCamera.z, f = camera.FocalLength();
    decimal Jp[6] = { Y * f / (X * X), -f / X,        DECIMAL(0.0),
                      Z * f / (X * X),  DECIMAL(0.0), -f / X };
    decimal S0[9] = { DECIMAL(0.0),  Z,            -Y,
                     -Z,             DECIMAL(0.0),  X,
                      Y,            -X,             DECIMAL(0.0) };
    decimal Hc[6];
    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 3; j++) {
            decimal sum = DECIMAL(0.0);
            for (int k = 0; k < 3; k++) sum += Jp[i * 3 + k] * S0[k * 3 + j];
            Hc[i * 3 + j] = sum;
        }
    }
    Mat3 R = QuaternionToDCM(attitude);
    // H (2x9): first 3 cols = Hc*R, cols 3..8 = 0 (omega/alpha have no instantaneous pixel effect).
    decimal H[18];
    for (int i = 0; i < 18; i++) H[i] = DECIMAL(0.0);
    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 3; j++) {
            decimal sum = DECIMAL(0.0);
            for (int k = 0; k < 3; k++) sum += Hc[i * 3 + k] * R.At(k, j);
            H[i * 9 + j] = sum;
        }
    }
    // PHt = P9 * H^T (9x2)
    decimal PHt[18];
    for (int i = 0; i < 9; i++) {
        for (int c = 0; c < 2; c++) {
            decimal sum = DECIMAL(0.0);
            for (int k = 0; k < 9; k++) sum += covariance9[i * 9 + k] * H[c * 9 + k];
            PHt[i * 2 + c] = sum;
        }
    }
    // S = H * PHt + sigma2 I (2x2)
    decimal sigma2 = params.sigmaPx * params.sigmaPx;
    decimal S00 = DECIMAL(0.0), S01 = DECIMAL(0.0), S10 = DECIMAL(0.0), S11 = DECIMAL(0.0);
    for (int k = 0; k < 9; k++) {
        S00 += H[0 * 9 + k] * PHt[k * 2 + 0];
        S01 += H[0 * 9 + k] * PHt[k * 2 + 1];
        S10 += H[1 * 9 + k] * PHt[k * 2 + 0];
        S11 += H[1 * 9 + k] * PHt[k * 2 + 1];
    }
    S00 += sigma2;
    S11 += sigma2;
    decimal det = S00 * S11 - S01 * S10;
    if (DECIMAL_ABS(det) < DECIMAL(1e-12)) return false;
    decimal Si00 = S11 / det, Si01 = -S01 / det, Si10 = -S10 / det, Si11 = S00 / det;
    decimal mahalanobis = yx * (Si00 * yx + Si01 * yy) + yy * (Si10 * yx + Si11 * yy);
    if (mahalanobis > params.gateChi2) return false;
    decimal K[18];
    for (int i = 0; i < 9; i++) {
        K[i * 2 + 0] = PHt[i * 2 + 0] * Si00 + PHt[i * 2 + 1] * Si10;
        K[i * 2 + 1] = PHt[i * 2 + 0] * Si01 + PHt[i * 2 + 1] * Si11;
    }
    decimal dx[9];
    for (int i = 0; i < 9; i++) dx[i] = K[i * 2 + 0] * yx + K[i * 2 + 1] * yy;
    // Inject: q <- q (x) smallquat(dbeta); omega += domega; alpha += dalpha.
    attitude = RightMultiplyRotationVector(attitude, dx);
    angularVelocity.x += dx[3];
    angularVelocity.y += dx[4];
    angularVelocity.z += dx[5];
    angularAcceleration.x += dx[6];
    angularAcceleration.y += dx[7];
    angularAcceleration.z += dx[8];
    // Joseph: P = (I-KH) P (I-KH)^T + K sigma2 K^T, exploiting H having only 3 nonzero cols.
    // H[:,0:3]=Hc@R, H[:,3:9]=0  ->  KH is 9x9 but nonzero only in columns 0,1,2. So I-KH differs
    // from identity only in those 3 columns, collapsing both 9x9 matmuls to ~9x9x3 work.
    decimal KH[27];  // 9x3: KH[i][k] = K[i][0] H[0][k] + K[i][1] H[1][k]
    for (int i = 0; i < 9; i++)
        for (int k = 0; k < 3; k++)
            KH[i * 3 + k] = K[i * 2 + 0] * H[0 * 9 + k] + K[i * 2 + 1] * H[1 * 9 + k];
    decimal M[81];   // M = (I-KH) P9 : subtract only k = 0,1,2
    for (int i = 0; i < 9; i++)
        for (int j = 0; j < 9; j++)
            M[i * 9 + j] = covariance9[i * 9 + j] -
                           (KH[i * 3 + 0] * covariance9[0 * 9 + j] +
                            KH[i * 3 + 1] * covariance9[1 * 9 + j] +
                            KH[i * 3 + 2] * covariance9[2 * 9 + j]);
    for (int i = 0; i < 9; i++)  // newP = M (I-KH)^T + sigma2 K K^T
        for (int j = 0; j < 9; j++)
            covariance9[i * 9 + j] = M[i * 9 + j] -
                                     (M[i * 9 + 0] * KH[j * 3 + 0] + M[i * 9 + 1] * KH[j * 3 + 1] +
                                      M[i * 9 + 2] * KH[j * 3 + 2]) +
                                     sigma2 * (K[i * 2 + 0] * K[j * 2 + 0] + K[i * 2 + 1] * K[j * 2 + 1]);
    numUpdates++;
    return true;
}

}  // namespace lost
