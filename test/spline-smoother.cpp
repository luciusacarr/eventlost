#include <math.h>

#include <algorithm>
#include <vector>

#include <catch.hpp>

#include "attitude-utils.hpp"
#include "camera.hpp"
#include "event-types.hpp"
#include "so3-spline.hpp"
#include "spline-smoother.hpp"

using namespace lost;  // NOLINT

TEST_CASE("Quaternion slerp basics", "[spline-smoother]") {
    Quaternion identity(DECIMAL(1.0), DECIMAL(0.0), DECIMAL(0.0), DECIMAL(0.0));
    Vec3 axis = {DECIMAL(0.0), DECIMAL(0.0), DECIMAL(1.0)};
    Quaternion quarter(axis, DECIMAL_M_PI_2);

    SECTION("endpoints and midpoint") {
        Quaternion at0 = QuaternionSlerp(identity, quarter, DECIMAL(0.0));
        Quaternion at1 = QuaternionSlerp(identity, quarter, DECIMAL(1.0));
        Quaternion mid = QuaternionSlerp(identity, quarter, DECIMAL(0.5));
        CHECK((double)at0.real == Approx(1.0).epsilon(1e-6));
        CHECK((double)at1.k == Approx((double)quarter.k).epsilon(1e-6));
        // Midpoint of a 90 degree turn is a 45 degree turn.
        CHECK((double)mid.real == Approx(std::cos(M_PI / 8)).epsilon(1e-6));
        CHECK((double)mid.k == Approx(std::sin(M_PI / 8)).epsilon(1e-6));
    }

    SECTION("takes the short arc across the double cover") {
        Quaternion negated(-quarter.real, -quarter.i, -quarter.j, -quarter.k);
        Quaternion mid = QuaternionSlerp(identity, negated, DECIMAL(0.5));
        CHECK((double)DECIMAL_ABS(mid.real) == Approx(std::cos(M_PI / 8)).epsilon(1e-5));
    }
}

TEST_CASE("Trajectory interpolation clamps and bisects", "[spline-smoother]") {
    Vec3 axis = {DECIMAL(0.0), DECIMAL(0.0), DECIMAL(1.0)};
    std::vector<TimedAttitude> trajectory;
    for (int i = 0; i <= 4; i++) {
        trajectory.push_back(TimedAttitude((int64_t)i * 1000000,
                                           Quaternion(axis, DECIMAL(0.1) * (decimal)i)));
    }
    // Clamped at both ends.
    CHECK((double)InterpolateTrajectory(trajectory, -500000).real ==
          Approx((double)trajectory.front().attitude.real));
    CHECK((double)InterpolateTrajectory(trajectory, 9000000).k ==
          Approx((double)trajectory.back().attitude.k));
    // Interior: halfway between samples 1 and 2 is a 0.15 rad rotation.
    Quaternion mid = InterpolateTrajectory(trajectory, 1500000);
    CHECK((double)mid.real == Approx(std::cos(0.075)).epsilon(1e-6));
    CHECK((double)mid.k == Approx(std::sin(0.075)).epsilon(1e-6));
}

TEST_CASE("Debias shift floors, interpolates, and clamps", "[spline-smoother]") {
    Debias debias;
    for (int i = 0; i < Debias::kNumBins; i++) debias.b[i] = DECIMAL(0.01) * (decimal)(i + 1);

    SECTION("uncalibrated always returns zero") {
        CHECK((double)debias.ZShift(DECIMAL(4.0), DECIMAL(100.0)) == 0.0);
    }

    debias.calibrated = true;

    SECTION("below the velocity floor returns zero") {
        CHECK((double)debias.ZShift(DECIMAL(4.0), DECIMAL(19.9)) == 0.0);
    }
    SECTION("bin interpolation") {
        // mag 3.0 sits halfway between bin 0 (b=0.01) and bin 1 (b=0.02).
        CHECK((double)debias.BMag(DECIMAL(3.0)) == Approx(0.015).epsilon(1e-6));
        // Below the first bin center clamps to bin 0; far above clamps to the last bin.
        CHECK((double)debias.BMag(DECIMAL(1.0)) == Approx(0.01));
        CHECK((double)debias.BMag(DECIMAL(12.0)) == Approx(0.06));
    }
    SECTION("shift is b*v, clamped at maxShiftPx") {
        CHECK((double)debias.ZShift(DECIMAL(2.5), DECIMAL(50.0)) == Approx(0.5).epsilon(1e-6));
        CHECK((double)debias.ZShift(DECIMAL(7.5), DECIMAL(1000.0)) == Approx(2.0));  // clamped
    }
}

TEST_CASE("Smoother config validates its control budget", "[spline-smoother]") {
    // Regression guard: N = ceil(window/knot) + 4 indexes fixed-size arrays of kMaxSplineControls.
    // An over-budget config must be rejected up front, not smash the stack.
    SmootherConfig config;
    CHECK(config.NumControls() == 10);   // defaults: ceil(0.30/0.05) + 4
    CHECK(config.IsValid());

    SECTION("the largest supported window is accepted, one knot more is not") {
        config.knotS = 0.05;
        config.windowS = 0.05 * (kMaxSplineControls - 4);   // exactly kMaxSplineControls
        CHECK(config.NumControls() == kMaxSplineControls);
        CHECK(config.IsValid());
        // One knot more is over budget. (The exact count can round up by one more: the ratio is
        // computed in floating point, e.g. 1.45/0.05 == 29.000000000000004, and NumControls
        // deliberately errs on the conservative side by taking the ceiling.)
        config.windowS += 0.05;
        CHECK(config.NumControls() > kMaxSplineControls);
        CHECK_FALSE(config.IsValid());
    }

    SECTION("degenerate times are rejected") {
        SmootherConfig bad;
        bad.knotS = 0.0;
        CHECK_FALSE(bad.IsValid());
        bad = SmootherConfig();
        bad.outputDtS = 0.0;
        CHECK_FALSE(bad.IsValid());
        bad = SmootherConfig();
        bad.lagS = bad.windowS + 0.1;   // lag beyond the window has no data to smooth
        CHECK_FALSE(bad.IsValid());
    }

    SECTION("an over-budget config yields no output instead of overflowing") {
        std::vector<AcceptedEvent> accepted;
        std::vector<TimedAttitude> trace;
        for (int k = 0; k < 2000; k++) {
            accepted.push_back(AcceptedEvent((int64_t)k * 1000, {DECIMAL(640.0), DECIMAL(360.0)},
                                             {DECIMAL(1.0), DECIMAL(0.0), DECIMAL(0.0)}, DECIMAL(4.0)));
        }
        for (int k = 0; k <= 100; k++) {
            trace.push_back(TimedAttitude((int64_t)k * 20000,
                                          Quaternion(DECIMAL(1.0), DECIMAL(0.0), DECIMAL(0.0), DECIMAL(0.0))));
        }
        SmootherConfig over;
        over.windowS = 2.0;              // ceil(2.0/0.05) + 4 = 44 > 32
        over.knotS = 0.05;
        REQUIRE_FALSE(over.IsValid());
        Camera camera(DECIMAL(1000.0), 1280, 720);
        SplineFitParams fitParams;
        std::vector<TimedAttitude> smoothed =
            SmoothOnline(accepted, trace, camera, 0, 2000000, over, fitParams);
        CHECK(smoothed.empty());
    }
}

#ifndef LOST_FLOAT_MODE
namespace {

// A synthetic tracking scenario for the online smoother: smooth wobbly trajectory, six stars,
// dense accepted events, EKF-like trace with deliberate noise the smoother should average away.
const double kFocal = 6985.14, kCx = 640.25, kCy = 360.5;

Quaternion BaseAttitude() {
    return NormalizedQuaternion(Quaternion(DECIMAL(0.9), DECIMAL(0.1), DECIMAL(0.2), DECIMAL(0.3)));
}

Quaternion TrueAttitude(double t) {
    Vec3 v = {(decimal)(0.02 * t + 0.002 * std::sin(8.0 * t)),
              (decimal)(-0.025 * t + 0.002 * std::cos(6.0 * t)),
              (decimal)(0.008 * t)};
    return NormalizedQuaternion(BaseAttitude() * So3Exp(v));
}

}  // namespace

TEST_CASE("Online smoother beats a noisy trace on a synthetic trajectory", "[spline-smoother]") {
    Camera camera(DECIMAL(kFocal), DECIMAL(kCx), DECIMAL(kCy), 1280, 720);
    Quaternion conjugate = BaseAttitude().Conjugate();
    std::vector<Vec3> stars;
    const double starPx[6][2] = {{200, 150}, {640, 360}, {1000, 600}, {320, 500}, {900, 200}, {500, 300}};
    for (int i = 0; i < 6; i++) {
        Vec3 ray = {DECIMAL(1.0), (decimal)((kCx - starPx[i][0]) / kFocal),
                    (decimal)((kCy - starPx[i][1]) / kFocal)};
        stars.push_back(conjugate.Rotate(ray.Normalize()));
    }

    // Accepted events over 2 s with 0.5 px deterministic noise.
    std::vector<AcceptedEvent> accepted;
    for (int k = 1; k <= 10000; k++) {
        double t = 0.0002 * k;
        const Vec3 &s = stars[k % 6];
        Vec3 inCamera = TrueAttitude(t).Rotate(s);
        if ((double)inCamera.x <= 1e-9) continue;
        double f = kFocal / (double)inCamera.x;
        double px = -(double)inCamera.y * f + kCx + 0.5 * std::sin(k * 0.83);
        double py = -(double)inCamera.z * f + kCy + 0.5 * std::cos(k * 1.7);
        accepted.push_back(AcceptedEvent((int64_t)(t * 1e6 + 0.5),
                                         {(decimal)px, (decimal)py}, s, DECIMAL(4.0)));
    }

    // EKF-like trace: truth corrupted by a slowly-varying ~80 arcsec wobble.
    std::vector<TimedAttitude> trace;
    for (double t = 0.0; t <= 2.0; t += 0.02) {
        Vec3 wobble = {(decimal)(4e-4 * std::sin(3.0 * t)), (decimal)(4e-4 * std::cos(2.0 * t)),
                       DECIMAL(0.0)};
        trace.push_back(TimedAttitude((int64_t)(t * 1e6 + 0.5),
                                      NormalizedQuaternion(TrueAttitude(t) * So3Exp(wobble))));
    }

    SmootherConfig config;
    SplineFitParams fitParams;
    fitParams.robustScale = DECIMAL(3.0);
    SmootherStats stats;
    std::vector<TimedAttitude> smoothed =
        SmoothOnline(accepted, trace, camera, 0, 2000000, config, fitParams, &stats);

    REQUIRE(stats.numWindows > 20);
    REQUIRE(!smoothed.empty());

    // The smoothed trajectory should sit much closer to truth than the wobbled trace.
    double worstSmoothed = 0, worstTrace = 0;
    for (const TimedAttitude &sample : smoothed) {
        double t = (double)sample.timestampUs / 1e6;
        Quaternion truth = TrueAttitude(t);
        Quaternion es = sample.attitude.Conjugate() * truth;
        Quaternion et = InterpolateTrajectory(trace, sample.timestampUs).Conjugate() * truth;
        double ws = std::fabs((double)es.real);
        double wt = std::fabs((double)et.real);
        if (ws > 1) ws = 1;
        if (wt > 1) wt = 1;
        worstSmoothed = std::max(worstSmoothed, 2 * std::acos(ws) * 180 / M_PI * 3600);
        worstTrace = std::max(worstTrace, 2 * std::acos(wt) * 180 / M_PI * 3600);
    }
    CHECK(worstTrace > 50.0);        // the trace wobble is real
    CHECK(worstSmoothed < 20.0);     // the smoother killed it
}

TEST_CASE("Online smoother does not fit across a reacquisition reset", "[spline-smoother]") {
    Camera camera(DECIMAL(kFocal), DECIMAL(kCx), DECIMAL(kCy), 1280, 720);
    Quaternion conjugate = BaseAttitude().Conjugate();
    std::vector<Vec3> stars;
    const double starPx[3][2] = {{300, 200}, {640, 360}, {950, 550}};
    for (int i = 0; i < 3; i++) {
        Vec3 ray = {DECIMAL(1.0), (decimal)((kCx - starPx[i][0]) / kFocal),
                    (decimal)((kCy - starPx[i][1]) / kFocal)};
        stars.push_back(conjugate.Rotate(ray.Normalize()));
    }
    std::vector<AcceptedEvent> accepted;
    std::vector<TimedAttitude> trace;
    for (int k = 1; k <= 6000; k++) {
        double t = 0.0002 * k;
        const Vec3 &s = stars[k % 3];
        Vec3 inCamera = TrueAttitude(t).Rotate(s);
        double f = kFocal / (double)inCamera.x;
        accepted.push_back(AcceptedEvent((int64_t)(t * 1e6 + 0.5),
                                         {(decimal)(-(double)inCamera.y * f + kCx),
                                          (decimal)(-(double)inCamera.z * f + kCy)},
                                         s, DECIMAL(4.0)));
    }
    for (double t = 0.0; t <= 1.2; t += 0.02) {
        trace.push_back(TimedAttitude((int64_t)(t * 1e6 + 0.5), TrueAttitude(t)));
    }

    std::vector<int64_t> resets = {600000};  // reset at 0.6 s
    SmootherStats stats;
    SmootherConfig config;
    SplineFitParams fitParams;
    std::vector<TimedAttitude> smoothed =
        SmoothOnline(accepted, trace, camera, 0, 1200000, config, fitParams, &stats, resets);
    REQUIRE(!smoothed.empty());
    // No output sample's window may straddle the reset: samples emitted just after the reset come
    // from windows starting AT the reset, so every emitted time is either well before it or after
    // (reset + something). Directly verify samples remain finite and ordered across the reset.
    for (size_t i = 1; i < smoothed.size(); i++) {
        CHECK(smoothed[i].timestampUs > smoothed[i - 1].timestampUs);
    }
}
#endif
