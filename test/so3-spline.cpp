#include <math.h>

#include <algorithm>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include <catch.hpp>

#include "attitude-utils.hpp"
#include "camera.hpp"
#include "so3-spline.hpp"

using namespace lost;  // NOLINT

namespace {

const double kSplineFocal = 6985.14, kSplineXCenter = 640.25, kSplineYCenter = 360.5;

Quaternion SplineBaseAttitude() {
    Quaternion q(DECIMAL(0.9), DECIMAL(0.1), DECIMAL(0.2), DECIMAL(0.3));
    return NormalizedQuaternion(q);
}

#ifndef LOST_FLOAT_MODE
Camera SplineCamera() {
    return Camera(DECIMAL(kSplineFocal), DECIMAL(kSplineXCenter), DECIMAL(kSplineYCenter), 1280, 720);
}

/// True trajectory of the golden scenario: base slew + sinusoidal wobble.
Quaternion TrueAttitude(double t) {
    Vec3 v = {(decimal)(0.02 * t + 0.001 * std::sin(20.0 * t)),
              (decimal)(-0.03 * t + 0.001 * std::cos(17.0 * t)),
              (decimal)(0.01 * t)};
    return NormalizedQuaternion(SplineBaseAttitude() * So3Exp(v));
}

std::vector<Vec3> SplineStars() {
    const double starPx[6][2] = {{200, 150}, {640, 360}, {1000, 600}, {320, 500}, {900, 200}, {500, 300}};
    Quaternion conjugate = SplineBaseAttitude().Conjugate();
    std::vector<Vec3> stars;
    for (int i = 0; i < 6; i++) {
        Vec3 ray = {DECIMAL(1.0),
                    (decimal)((kSplineXCenter - starPx[i][0]) / kSplineFocal),
                    (decimal)((kSplineYCenter - starPx[i][1]) / kSplineFocal)};
        stars.push_back(conjugate.Rotate(ray.Normalize()));
    }
    return stars;
}

bool ProjectAt(const Quaternion &q, const Vec3 &star, double *px, double *py) {
    Vec3 inCamera = q.Rotate(star);
    if ((double)inCamera.x <= 1e-9) return false;
    double f = kSplineFocal / (double)inCamera.x;
    *px = -(double)inCamera.y * f + kSplineXCenter;
    *py = -(double)inCamera.z * f + kSplineYCenter;
    return true;
}

/// The golden scenario's events (kept in sync with the generator that made spline-golden.csv).
std::vector<SplineEvent> GoldenEvents() {
    std::vector<Vec3> stars = SplineStars();
    std::vector<SplineEvent> events;
    for (int k = 1; k <= 2000; k++) {
        double t = 0.00014 * k;
        const Vec3 &s = stars[k % 6];
        double px, py;
        if (!ProjectAt(TrueAttitude(t), s, &px, &py)) continue;
        px += 0.4 * std::sin(k * 0.7);
        py += 0.4 * std::cos(k * 1.3);
        if (k % 40 == 0) px += 12.0;
        events.push_back(SplineEvent((decimal)t, (decimal)px, (decimal)py, s, DECIMAL(0.0)));
    }
    return events;
}

const int kNumControls = 10;
const double kT0 = -0.05, kKnotDt = 0.05;

void GoldenWarmStart(Quaternion *controls) {
    for (int k = 0; k < kNumControls; k++) {
        Vec3 p = {(decimal)(0.002 * std::sin(k * 1.1)), (decimal)(-0.002 * std::cos(k * 0.9)),
                  (decimal)(0.001 * std::sin(k * 1.7))};
        controls[k] = NormalizedQuaternion(TrueAttitude(kT0 + k * kKnotDt) * So3Exp(p));
    }
}
#endif

}  // namespace

TEST_CASE("So3 exp/log round trip", "[so3-spline]") {
    Vec3 vectors[4] = {{DECIMAL(0.1), DECIMAL(-0.2), DECIMAL(0.3)},
                       {DECIMAL(1e-9), DECIMAL(0.0), DECIMAL(0.0)},
                       {DECIMAL(2.5), DECIMAL(1.0), DECIMAL(-0.5)},
                       {DECIMAL(0.0), DECIMAL(0.0), DECIMAL(0.0)}};
    for (const Vec3 &v : vectors) {
        Vec3 back = So3Log(So3Exp(v));
        CHECK((double)back.x == Approx((double)v.x).margin(1e-6));
        CHECK((double)back.y == Approx((double)v.y).margin(1e-6));
        CHECK((double)back.z == Approx((double)v.z).margin(1e-6));
    }
}

TEST_CASE("Constant-control spline is constant", "[so3-spline]") {
    Quaternion q = SplineBaseAttitude();
    Quaternion controls[6] = {q, q, q, q, q, q};
    for (double t = -0.1; t <= 0.3; t += 0.05) {
        Quaternion at = So3SplineQuery(controls, 6, DECIMAL(-0.05), DECIMAL(0.05), (decimal)t);
        CHECK((double)DECIMAL_ABS(at.real * q.real + at.i * q.i + at.j * q.j + at.k * q.k) ==
              Approx(1.0).epsilon(1e-9));
    }
}

TEST_CASE("Spline entry points refuse control counts they cannot support", "[so3-spline]") {
    // Regression guard: a cubic segment needs 4 controls, and the fit's working arrays are sized
    // for kMaxSplineControls. Out-of-range counts must degrade, never index out of bounds.
    Quaternion q = SplineBaseAttitude();
    std::vector<Quaternion> controls(kMaxSplineControls + 8, q);
    Camera camera(DECIMAL(1000.0), 1280, 720);

    SECTION("query with fewer than four controls returns a defined attitude") {
        for (int n = 0; n < 4; n++) {
            Quaternion at = So3SplineQuery(controls.data(), n, 0.0, 0.05, 0.5);
            // Unit quaternion, no out-of-bounds read (ASAN would catch the latter).
            CHECK((double)(at.real * at.real + at.i * at.i + at.j * at.j + at.k * at.k) ==
                  Approx(1.0).epsilon(1e-6));
        }
    }

    SECTION("residual block with fewer than four controls is zeroed") {
        SplineEvent event(0.5, DECIMAL(640.0), DECIMAL(360.0),
                          {DECIMAL(1.0), DECIMAL(0.0), DECIMAL(0.0)}, DECIMAL(4.0));
        decimal residual[2] = {DECIMAL(1.0), DECIMAL(1.0)};
        decimal jacobian[2][12];
        for (int a = 0; a < 2; a++)
            for (int b = 0; b < 12; b++) jacobian[a][b] = DECIMAL(1.0);
        So3SplineResidualBlock(controls.data(), 3, 0.0, 0.05, camera, event, DECIMAL(1.0),
                               residual, jacobian);
        CHECK((double)residual[0] == 0.0);
        CHECK((double)residual[1] == 0.0);
        for (int a = 0; a < 2; a++)
            for (int b = 0; b < 12; b++) CHECK((double)jacobian[a][b] == 0.0);
    }

    SECTION("fit refuses out-of-range control counts and leaves controls untouched") {
        std::vector<SplineEvent> events;
        for (int k = 0; k < 100; k++) {
            events.push_back(SplineEvent(0.001 * k, DECIMAL(640.0), DECIMAL(360.0),
                                         {DECIMAL(1.0), DECIMAL(0.0), DECIMAL(0.0)}, DECIMAL(4.0)));
        }
        SplineFitParams params;
        for (int n : {0, 1, 3, kMaxSplineControls + 1, kMaxSplineControls + 8}) {
            std::vector<Quaternion> working(controls);
            // -1 marks rejection; 0 would be ambiguous with a fit that took zero iterations.
            CHECK(FitSo3Spline(events, working.data(), n, 0.0, 0.05, camera, params) == -1);
            for (size_t k = 0; k < working.size(); k++) {
                CHECK((double)working[k].real == (double)controls[k].real);
            }
        }
        // The boundary value itself is accepted (iteration count is data-dependent, so only the
        // absence of rejection is asserted here).
        std::vector<Quaternion> working(controls);
        CHECK(FitSo3Spline(events, working.data(), kMaxSplineControls, 0.0, 0.05, camera, params) >= 0);
    }
}

#ifndef LOST_FLOAT_MODE
TEST_CASE("Analytic residual block matches forward differences", "[so3-spline]") {
    Camera camera = SplineCamera();
    Quaternion controls[kNumControls];
    GoldenWarmStart(controls);
    std::vector<SplineEvent> events = GoldenEvents();
    const decimal invSigma = DECIMAL(1.0) / DECIMAL(1.5);
    const double eps = 1e-6;

    int checked = 0;
    for (size_t i = 0; i < events.size(); i += 97) {  // a spread of events across segments
        const SplineEvent &event = events[i];
        decimal residual[2], analytic[2][12];
        So3SplineResidualBlock(controls, kNumControls, DECIMAL(kT0), DECIMAL(kKnotDt), camera,
                               event, invSigma, residual, analytic);

        // Forward-difference the residual through So3SplineQuery + projection.
        int s = (int)std::floor(((double)event.t - kT0) / kKnotDt);
        if (s < 0) s = 0;
        if (s > kNumControls - 4) s = kNumControls - 4;
        for (int l = 0; l < 12; l++) {
            Quaternion perturbed[kNumControls];
            for (int k = 0; k < kNumControls; k++) perturbed[k] = controls[k];
            Vec3 dv = {DECIMAL(0.0), DECIMAL(0.0), DECIMAL(0.0)};
            if (l % 3 == 0) dv.x = (decimal)eps;
            if (l % 3 == 1) dv.y = (decimal)eps;
            if (l % 3 == 2) dv.z = (decimal)eps;
            int kc = s + l / 3;
            perturbed[kc] = NormalizedQuaternion(controls[kc] * So3Exp(dv));

            double p0x, p0y, p1x, p1y;
            Quaternion q0 = So3SplineQuery(controls, kNumControls, DECIMAL(kT0), DECIMAL(kKnotDt), event.t);
            Quaternion q1 = So3SplineQuery(perturbed, kNumControls, DECIMAL(kT0), DECIMAL(kKnotDt), event.t);
            REQUIRE(ProjectAt(q0, event.star, &p0x, &p0y));
            REQUIRE(ProjectAt(q1, event.star, &p1x, &p1y));
            double numeric0 = ((p1x - p0x) / eps) * (double)invSigma;
            double numeric1 = ((p1y - p0y) / eps) * (double)invSigma;

            // FD truncation error ~ eps * curvature; agree to 1e-3 absolute or 0.1% relative.
            double tolerance0 = std::max(1e-3, 1e-3 * std::fabs((double)analytic[0][l]));
            double tolerance1 = std::max(1e-3, 1e-3 * std::fabs((double)analytic[1][l]));
            CHECK((double)analytic[0][l] == Approx(numeric0).margin(tolerance0));
            CHECK((double)analytic[1][l] == Approx(numeric1).margin(tolerance1));
        }
        checked++;
    }
    CHECK(checked >= 20);
}

TEST_CASE("Spline fit matches the golden traces of the original smoother", "[so3-spline]") {
    std::ifstream fixture("test/fixtures/spline-golden.csv");
    REQUIRE(fixture.is_open());
    std::string line;
    std::getline(fixture, line);  // header

    Camera camera = SplineCamera();
    std::vector<SplineEvent> events = GoldenEvents();
    CHECK(events.size() == 2000);

    while (std::getline(fixture, line)) {
        std::stringstream ss(line);
        std::string config, field;
        std::getline(ss, config, ',');
        std::getline(ss, field, ',');
        int goldenIters = std::stoi(field);
        std::vector<double> golden;
        while (std::getline(ss, field, ',')) golden.push_back(std::stod(field));
        REQUIRE(golden.size() == (size_t)kNumControls * 4);

        INFO(config);
        Quaternion controls[kNumControls];
        GoldenWarmStart(controls);
        SplineFitParams params;
        params.analytic = (config == "analytic");
        params.robustScale = DECIMAL(3.0);
        int iters = FitSo3Spline(events, controls, kNumControls, DECIMAL(kT0), DECIMAL(kKnotDt),
                                 camera, params);
        CHECK(iters == goldenIters);
        for (int k = 0; k < kNumControls; k++) {
            CHECK((double)controls[k].real == Approx(golden[k * 4 + 0]).margin(1e-12));
            CHECK((double)controls[k].i == Approx(golden[k * 4 + 1]).margin(1e-12));
            CHECK((double)controls[k].j == Approx(golden[k * 4 + 2]).margin(1e-12));
            CHECK((double)controls[k].k == Approx(golden[k * 4 + 3]).margin(1e-12));
        }
    }
}

TEST_CASE("Spline fit recovers the true trajectory", "[so3-spline]") {
    Camera camera = SplineCamera();
    std::vector<SplineEvent> events = GoldenEvents();
    Quaternion controls[kNumControls];
    GoldenWarmStart(controls);
    SplineFitParams params;
    params.robustScale = DECIMAL(3.0);  // the golden events include planted 12 px outliers
    FitSo3Spline(events, controls, kNumControls, DECIMAL(kT0), DECIMAL(kKnotDt), camera, params);

    // Compare the fitted spline against the true trajectory across the event window.
    double worstArcsec = 0;
    for (double t = 0.02; t <= 0.26; t += 0.02) {
        Quaternion fitted = So3SplineQuery(controls, kNumControls, DECIMAL(kT0), DECIMAL(kKnotDt), (decimal)t);
        Quaternion truth = TrueAttitude(t);
        Quaternion error = fitted.Conjugate() * truth;
        double w = std::fabs((double)error.real);
        if (w > 1.0) w = 1.0;
        double arcsec = 2 * std::acos(w) * 180.0 / M_PI * 3600.0;
        if (arcsec > worstArcsec) worstArcsec = arcsec;
    }
    // 0.4 px deterministic noise at ~7000 px focal ~ 12 arcsec/event; the fit averages hundreds
    // of events per knot. The warm-start perturbation alone is ~400 arcsec.
    CHECK(worstArcsec < 60.0);
}
#endif
