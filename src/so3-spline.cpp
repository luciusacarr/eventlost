#include "so3-spline.hpp"

#include <math.h>

#include <vector>

namespace lost {

Quaternion NormalizedQuaternion(const Quaternion &q) {
    decimal n = DECIMAL_SQRT(q.real * q.real + q.i * q.i + q.j * q.j + q.k * q.k);
    // The guard only matters for a pathological all-zero quaternion.
    if (n < DECIMAL(1e-30)) return Quaternion(DECIMAL(1.0), DECIMAL(0.0), DECIMAL(0.0), DECIMAL(0.0));
    return Quaternion(q.real / n, q.i / n, q.j / n, q.k / n);
}

Quaternion So3Exp(const Vec3 &v) {
    decimal theta = DECIMAL_SQRT(v.x * v.x + v.y * v.y + v.z * v.z);
    if (theta < DECIMAL(1e-12)) {
        return NormalizedQuaternion(Quaternion(DECIMAL(1.0), DECIMAL(0.5) * v.x, DECIMAL(0.5) * v.y,
                                               DECIMAL(0.5) * v.z));
    }
    Vec3 axis = {v.x / theta, v.y / theta, v.z / theta};
    return Quaternion(axis, theta);  // [cos(theta/2), axis*sin(theta/2)]
}

Vec3 So3Log(const Quaternion &qin) {
    Quaternion q = NormalizedQuaternion(qin);
    decimal w = q.real;
    decimal nv = DECIMAL_SQRT(q.i * q.i + q.j * q.j + q.k * q.k);
    if (nv < DECIMAL(1e-12)) return {DECIMAL(2.0) * q.i, DECIMAL(2.0) * q.j, DECIMAL(2.0) * q.k};
    decimal theta = DECIMAL(2.0) * DECIMAL_ATAN2(nv, w);
    if (theta > DECIMAL_M_PI) theta -= DECIMAL(2.0) * DECIMAL_M_PI;
    decimal s = theta / nv;
    return {s * q.i, s * q.j, s * q.k};
}

// Cumulative cubic B-spline basis lambda(u) = (1/6) C [1,u,u^2,u^3]; lambda[0] == 1 is absorbed
// into the base control.
static const decimal kCumulativeBasis[16] = {
    DECIMAL(6.0), DECIMAL(0.0), DECIMAL(0.0),  DECIMAL(0.0),
    DECIMAL(5.0), DECIMAL(3.0), DECIMAL(-3.0), DECIMAL(1.0),
    DECIMAL(1.0), DECIMAL(3.0), DECIMAL(3.0),  DECIMAL(-2.0),
    DECIMAL(0.0), DECIMAL(0.0), DECIMAL(0.0),  DECIMAL(1.0)};

/**
 * Clamped segment index and basis weights for time t.
 * The upper clamp is applied before the lower one: with numControls < 4 the upper bound is
 * negative, and clamping in the other order would leave a negative segment index that indexes
 * before the start of the control array. Callers still must not pass numControls < 4 (the
 * segment then covers fewer than the four controls a cubic needs); the public entry points
 * reject that case.
 */
static void SplineBasis(int numControls, double t0, double knotDt, double t,
                        int *segment, decimal lambda[4]) {
    int s = (int)std::floor((t - t0) / knotDt);
    if (s > numControls - 4) s = numControls - 4;
    if (s < 0) s = 0;
    double uDouble = (t - t0) / knotDt - s;
    if (uDouble < 0.0) uDouble = 0.0;
    if (uDouble > 1.0) uDouble = 1.0;
    decimal u = (decimal)uDouble;
    decimal uu[4] = {DECIMAL(1.0), u, u * u, u * u * u};
    for (int i = 0; i < 4; i++) {
        decimal a = DECIMAL(0.0);
        for (int j = 0; j < 4; j++) a += kCumulativeBasis[i * 4 + j] * uu[j];
        lambda[i] = a / DECIMAL(6.0);
    }
    *segment = s;
}

Quaternion So3SplineQuery(const Quaternion *controls, int numControls, double t0, double knotDt,
                          double t) {
    if (numControls < 4) {
        // A cubic segment needs four controls; degrade gracefully rather than read out of bounds.
        return numControls > 0 ? NormalizedQuaternion(controls[0])
                               : Quaternion(DECIMAL(1.0), DECIMAL(0.0), DECIMAL(0.0), DECIMAL(0.0));
    }
    int s;
    decimal lambda[4];
    SplineBasis(numControls, t0, knotDt, t, &s, lambda);
    Quaternion q = controls[s];
    for (int j = 1; j <= 3; j++) {
        Vec3 d = So3Log(controls[s + j - 1].Conjugate() * controls[s + j]);
        Vec3 ld = {lambda[j] * d.x, lambda[j] * d.y, lambda[j] * d.z};
        q = q * So3Exp(ld);
    }
    return NormalizedQuaternion(q);
}

/// Pinhole projection; false if the star is behind the sensor.
static bool ProjectStar(const Quaternion &q, const Vec3 &star, const Camera &camera,
                        decimal *px, decimal *py) {
    Vec3 inCamera = q.Rotate(star);
    if (inCamera.x <= DECIMAL(1e-9)) return false;
    decimal f = camera.FocalLength() / inCamera.x;
    *px = -inCamera.y * f + camera.XCenter();
    *py = -inCamera.z * f + camera.YCenter();
    return true;
}

static Mat3 SkewSymmetric(const Vec3 &v) {
    Mat3 m;
    m.x[0] = DECIMAL(0.0); m.x[1] = -v.z;          m.x[2] = v.y;
    m.x[3] = v.z;          m.x[4] = DECIMAL(0.0);  m.x[5] = -v.x;
    m.x[6] = -v.y;         m.x[7] = v.x;           m.x[8] = DECIMAL(0.0);
    return m;
}

/// SO(3) right Jacobian: Exp(a + da) ~= Exp(a) Exp(Jr(a) da).
static Mat3 RightJacobian(const Vec3 &w) {
    decimal theta2 = w.x * w.x + w.y * w.y + w.z * w.z, theta = DECIMAL_SQRT(theta2);
    Mat3 K = SkewSymmetric(w);
    if (theta < DECIMAL(1e-8)) return kIdentityMat3 + K * DECIMAL(-0.5);
    decimal a = (DECIMAL(1.0) - DECIMAL_COS(theta)) / theta2;
    decimal b = (theta - DECIMAL_SIN(theta)) / (theta2 * theta);
    return kIdentityMat3 + K * (-a) + (K * K) * b;
}

/// Inverse SO(3) right Jacobian.
static Mat3 RightJacobianInverse(const Vec3 &w) {
    decimal theta2 = w.x * w.x + w.y * w.y + w.z * w.z, theta = DECIMAL_SQRT(theta2);
    Mat3 K = SkewSymmetric(w);
    if (theta < DECIMAL(1e-8)) return kIdentityMat3 + K * DECIMAL(0.5);
    decimal c = DECIMAL(1.0) / theta2 -
                (DECIMAL(1.0) + DECIMAL_COS(theta)) / (DECIMAL(2.0) * theta * DECIMAL_SIN(theta));
    return kIdentityMat3 + K * DECIMAL(0.5) + (K * K) * c;
}

/// Zero a residual/Jacobian block (star behind the camera, or too few controls).
static void ZeroResidualBlock(decimal residual[2], decimal jacobian[2][12]) {
    residual[0] = residual[1] = DECIMAL(0.0);
    for (int a = 0; a < 2; a++)
        for (int b = 0; b < 12; b++) jacobian[a][b] = DECIMAL(0.0);
}

void So3SplineResidualBlock(const Quaternion *controls, int numControls, double t0, double knotDt,
                            const Camera &camera, const SplineEvent &event, decimal invSigma,
                            decimal residual[2], decimal jacobian[2][12]) {
    if (numControls < 4) {
        ZeroResidualBlock(residual, jacobian);
        return;
    }
    int s;
    decimal lambda[4];
    SplineBasis(numControls, t0, knotDt, event.t, &s, lambda);
    Vec3 d1 = So3Log(controls[s].Conjugate() * controls[s + 1]);
    Vec3 d2 = So3Log(controls[s + 1].Conjugate() * controls[s + 2]);
    Vec3 d3 = So3Log(controls[s + 2].Conjugate() * controls[s + 3]);
    Vec3 l1d1 = {lambda[1] * d1.x, lambda[1] * d1.y, lambda[1] * d1.z};
    Vec3 l2d2 = {lambda[2] * d2.x, lambda[2] * d2.y, lambda[2] * d2.z};
    Vec3 l3d3 = {lambda[3] * d3.x, lambda[3] * d3.y, lambda[3] * d3.z};
    Quaternion A1 = So3Exp(l1d1), A2 = So3Exp(l2d2), A3 = So3Exp(l3d3);
    Quaternion q = NormalizedQuaternion(controls[s] * A1 * A2 * A3);
    Vec3 inCamera = q.Rotate(event.star);
    if (inCamera.x <= DECIMAL(1e-9)) {
        ZeroResidualBlock(residual, jacobian);
        return;
    }
    decimal F = camera.FocalLength(), x0 = inCamera.x, f = F / x0;
    residual[0] = (-inCamera.y * f + camera.XCenter() - event.px) * invSigma;
    residual[1] = (-inCamera.z * f + camera.YCenter() - event.py) * invSigma;
    // d(projection)/d(camera vector)
    decimal D[2][3] = {{inCamera.y * F / (x0 * x0), -f, DECIMAL(0.0)},
                       {inCamera.z * F / (x0 * x0), DECIMAL(0.0), -f}};
    // d(camera vector)/d(xi), xi = body right-perturbation of q
    Mat3 E = (QuaternionToDCM(q) * SkewSymmetric(event.star)) * DECIMAL(-1.0);
    decimal Mr[2][3];  // dr/dxi = invSigma * D * E (2x3)
    for (int a = 0; a < 2; a++)
        for (int c = 0; c < 3; c++) {
            decimal v = DECIMAL(0.0);
            for (int m = 0; m < 3; m++) v += D[a][m] * E.At(m, c);
            Mr[a][c] = invSigma * v;
        }
    // dxi/d(control_k): cumulative-B-spline control derivatives via right-Jacobians + adjoints
    // (the adjoint of a rotation is its matrix).
    Mat3 R3 = QuaternionToDCM(A3), R23 = QuaternionToDCM(A2) * R3, R123 = QuaternionToDCM(A1) * R23;
    Mat3 Jr1 = RightJacobian(l1d1), Jr2 = RightJacobian(l2d2), Jr3 = RightJacobian(l3d3);
    Mat3 JriD1 = RightJacobianInverse(d1), JriD2 = RightJacobianInverse(d2), JriD3 = RightJacobianInverse(d3);
    Mat3 JliD1 = JriD1.Transpose(), JliD2 = JriD2.Transpose(), JliD3 = JriD3.Transpose();
    Mat3 Js = R123.Transpose() + (R23.Transpose() * (Jr1 * lambda[1])) * (JliD1 * DECIMAL(-1.0));
    Mat3 Js1 = (R23.Transpose() * (Jr1 * lambda[1])) * JriD1 +
               (R3.Transpose() * (Jr2 * lambda[2])) * (JliD2 * DECIMAL(-1.0));
    Mat3 Js2 = (R3.Transpose() * (Jr2 * lambda[2])) * JriD2 + (Jr3 * lambda[3]) * (JliD3 * DECIMAL(-1.0));
    Mat3 Js3 = (Jr3 * lambda[3]) * JriD3;
    const Mat3 *Jk[4] = {&Js, &Js1, &Js2, &Js3};
    for (int kk = 0; kk < 4; kk++)
        for (int a = 0; a < 2; a++)
            for (int c = 0; c < 3; c++) {
                decimal v = DECIMAL(0.0);
                for (int m = 0; m < 3; m++) v += Mr[a][m] * Jk[kk]->At(m, c);
                jacobian[a][3 * kk + c] = v;
            }
}

/// Dense Cholesky solve of the SPD system A x = b (A row-major n*n, overwritten). False if not PD.
static bool CholeskySolve(decimal *A, const decimal *b, decimal *x, int n) {
    for (int j = 0; j < n; j++) {
        decimal sum = A[j * n + j];
        for (int k = 0; k < j; k++) sum -= A[j * n + k] * A[j * n + k];
        if (sum <= DECIMAL(1e-18)) return false;
        A[j * n + j] = DECIMAL_SQRT(sum);
        for (int i = j + 1; i < n; i++) {
            decimal s = A[i * n + j];
            for (int k = 0; k < j; k++) s -= A[i * n + k] * A[j * n + k];
            A[i * n + j] = s / A[j * n + j];
        }
    }
    decimal y[3 * kMaxSplineControls];
    for (int i = 0; i < n; i++) {
        decimal s = b[i];
        for (int k = 0; k < i; k++) s -= A[i * n + k] * y[k];
        y[i] = s / A[i * n + i];
    }
    for (int i = n - 1; i >= 0; i--) {
        decimal s = y[i];
        for (int k = i + 1; k < n; k++) s -= A[k * n + i] * x[k];
        x[i] = s / A[i * n + i];
    }
    return true;
}

int FitSo3Spline(const std::vector<SplineEvent> &events, Quaternion *controls, int numControls,
                 double t0, double knotDt, const Camera &camera, const SplineFitParams &params) {
    // The working arrays below are fixed-size for kMaxSplineControls; refuse rather than smash
    // the stack if a caller asks for more (or for fewer than one cubic segment). -1 rather than 0
    // so the caller can tell rejection from a fit that legitimately took zero iterations.
    if (numControls < 4 || numControls > kMaxSplineControls) {
        return -1;
    }
    const int N = numControls;
    const int nx = 3 * N;
    const int ne = (int)events.size();
    const int njerk = (params.jerkWeight > DECIMAL(0.0) && N > 3) ? (N - 3) : 0;
    const decimal sw = DECIMAL_SQRT(params.jerkWeight > DECIMAL(0.0) ? params.jerkWeight : DECIMAL(0.0));
    const decimal invSigma = DECIMAL(1.0) / params.sigmaPx;

    Quaternion base[kMaxSplineControls];
    for (int k = 0; k < N; k++) base[k] = controls[k];
    std::vector<decimal> x(nx, DECIMAL(0.0));
    Quaternion C[kMaxSplineControls];
    const decimal eps = DECIMAL(1e-6), invEps = DECIMAL(1.0) / eps;

    // Pre-bin each event to its 4-control support segment (the only controls it depends on).
    std::vector<int> seg(ne);
    for (int i = 0; i < ne; i++) {
        int s = (int)std::floor((events[i].t - t0) / knotDt);
        if (s > N - 4) s = N - 4;
        if (s < 0) s = 0;
        seg[i] = s;
    }
    auto setC = [&](int k) {
        Vec3 xk = {x[3 * k], x[3 * k + 1], x[3 * k + 2]};
        C[k] = NormalizedQuaternion(base[k] * So3Exp(xk));
    };

    int it = 0;
    for (; it < params.iterations; it++) {
        for (int k = 0; k < N; k++) setC(k);
        // Normal equations A = J^T J (+ridge +lm), g = J^T r, assembled from LOCAL per-event
        // blocks (each event touches only its 4 support controls = 12 DOF): O(ne), not O(nx*ne).
        static thread_local std::vector<decimal> Abuf;
        Abuf.assign((size_t)nx * nx, DECIMAL(0.0));
        decimal *A = Abuf.data();
        decimal g[3 * kMaxSplineControls], dx[3 * kMaxSplineControls];
        for (int i = 0; i < nx; i++) g[i] = DECIMAL(0.0);

        // ---- event reprojection residuals ----
        for (int i = 0; i < ne; i++) {
            int s = seg[i];
            decimal r0 = DECIMAL(0.0), r1 = DECIMAL(0.0), Jl[2][12];
            if (params.analytic) {
                decimal rr[2];
                So3SplineResidualBlock(C, N, t0, knotDt, camera, events[i], invSigma, rr, Jl);
                r0 = rr[0];
                r1 = rr[1];
            } else {
                Quaternion q = So3SplineQuery(C, N, t0, knotDt, events[i].t);
                decimal px, py;
                if (ProjectStar(q, events[i].star, camera, &px, &py)) {
                    r0 = (px - events[i].px) * invSigma;
                    r1 = (py - events[i].py) * invSigma;
                }
                for (int l = 0; l < 12; l++) {
                    int kc = s + l / 3, ax = l % 3;
                    decimal sv = x[3 * kc + ax];
                    x[3 * kc + ax] += eps;
                    setC(kc);
                    Quaternion qp = So3SplineQuery(C, N, t0, knotDt, events[i].t);
                    decimal pxp, pyp, rp0 = DECIMAL(0.0), rp1 = DECIMAL(0.0);
                    if (ProjectStar(qp, events[i].star, camera, &pxp, &pyp)) {
                        rp0 = (pxp - events[i].px) * invSigma;
                        rp1 = (pyp - events[i].py) * invSigma;
                    }
                    Jl[0][l] = (rp0 - r0) * invEps;
                    Jl[1][l] = (rp1 - r1) * invEps;
                    x[3 * kc + ax] = sv;
                    setC(kc);
                }
            }
            // IRLS soft-L1 robust weights (recomputed each iteration).
            decimal w0 = DECIMAL(1.0), w1 = DECIMAL(1.0);
            if (params.robustScale > DECIMAL(0.0)) {
                decimal invFs2 = DECIMAL(1.0) / (params.robustScale * params.robustScale);
                w0 = DECIMAL(1.0) / DECIMAL_SQRT(DECIMAL(1.0) + r0 * r0 * invFs2);
                w1 = DECIMAL(1.0) / DECIMAL_SQRT(DECIMAL(1.0) + r1 * r1 * invFs2);
            }
            int g0 = 3 * s;
            for (int a = 0; a < 12; a++) {
                g[g0 + a] += w0 * Jl[0][a] * r0 + w1 * Jl[1][a] * r1;
                for (int b = 0; b < 12; b++)
                    A[(g0 + a) * nx + (g0 + b)] += w0 * Jl[0][a] * Jl[0][b] + w1 * Jl[1][a] * Jl[1][b];
            }
        }

        // ---- WNOJ jerk prior: term m = sw*(d[m+2]-2d[m+1]+d[m]); depends on controls m..m+3 ----
        if (njerk) {
            auto jerkResidual = [&](int m, decimal out[3]) {
                Vec3 d0 = So3Log(C[m].Conjugate() * C[m + 1]);
                Vec3 d1 = So3Log(C[m + 1].Conjugate() * C[m + 2]);
                Vec3 d2 = So3Log(C[m + 2].Conjugate() * C[m + 3]);
                out[0] = sw * (d2.x - DECIMAL(2.0) * d1.x + d0.x);
                out[1] = sw * (d2.y - DECIMAL(2.0) * d1.y + d0.y);
                out[2] = sw * (d2.z - DECIMAL(2.0) * d1.z + d0.z);
            };
            for (int m = 0; m < njerk; m++) {
                decimal r0[3];
                jerkResidual(m, r0);
                decimal Jl[3][12];
                for (int l = 0; l < 12; l++) {
                    int kc = m + l / 3, ax = l % 3;
                    decimal sv = x[3 * kc + ax];
                    x[3 * kc + ax] += eps;
                    setC(kc);
                    decimal rp[3];
                    jerkResidual(m, rp);
                    for (int c = 0; c < 3; c++) Jl[c][l] = (rp[c] - r0[c]) * invEps;
                    x[3 * kc + ax] = sv;
                    setC(kc);
                }
                int g0 = 3 * m;
                for (int a = 0; a < 12; a++) {
                    for (int c = 0; c < 3; c++) g[g0 + a] += Jl[c][a] * r0[c];
                    for (int b = 0; b < 12; b++)
                        for (int c = 0; c < 3; c++) A[(g0 + a) * nx + (g0 + b)] += Jl[c][a] * Jl[c][b];
                }
            }
        }

        // ---- ridge (pull toward warm start) + Levenberg damping ----
        for (int k = 0; k < nx; k++) {
            A[k * nx + k] += params.ridge + params.lm;
            g[k] += params.ridge * x[k];
        }

        decimal rhs[3 * kMaxSplineControls];
        for (int k = 0; k < nx; k++) rhs[k] = -g[k];
        if (!CholeskySolve(A, rhs, dx, nx)) break;
        decimal step = DECIMAL(0.0);
        for (int k = 0; k < nx; k++) {
            x[k] += dx[k];
            step += dx[k] * dx[k];
        }
        if (step < DECIMAL(1e-18)) {
            ++it;
            break;
        }
    }
    // Write back the fitted controls.
    for (int k = 0; k < N; k++) {
        Vec3 xk = {x[3 * k], x[3 * k + 1], x[3 * k + 2]};
        controls[k] = NormalizedQuaternion(base[k] * So3Exp(xk));
    }
    return it;
}

}  // namespace lost
