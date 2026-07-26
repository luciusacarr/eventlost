#include <math.h>

#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include <catch.hpp>

#include "attitude-utils.hpp"
#include "camera.hpp"
#include "event-tracker.hpp"
#include "initial-attitude.hpp"

using namespace lost;  // NOLINT

// The golden scenario must be kept in exact sync with the generator that produced
// test/fixtures/mekf-golden.csv from the original validated tracker (see that file's header).
namespace {

const double kGoldenFocal = 6985.14, kGoldenXCenter = 640.25, kGoldenYCenter = 360.5;

Quaternion GoldenInitialAttitude() {
    Quaternion q(DECIMAL(0.9), DECIMAL(0.1), DECIMAL(0.2), DECIMAL(0.3));
    decimal n = DECIMAL_SQRT(q.real * q.real + q.i * q.i + q.j * q.j + q.k * q.k);
    return Quaternion(q.real / n, q.i / n, q.j / n, q.k / n);
}

std::vector<Vec3> GoldenStars() {
    const double starPx[6][2] = {{200, 150}, {640, 360}, {1000, 600}, {320, 500}, {900, 200}, {500, 300}};
    Quaternion conjugate = GoldenInitialAttitude().Conjugate();
    std::vector<Vec3> stars;
    for (int i = 0; i < 6; i++) {
        Vec3 ray = {DECIMAL(1.0),
                    (decimal)((kGoldenXCenter - starPx[i][0]) / kGoldenFocal),
                    (decimal)((kGoldenYCenter - starPx[i][1]) / kGoldenFocal)};
        stars.push_back(conjugate.Rotate(ray.Normalize()));
    }
    return stars;
}

MekfTracker GoldenTracker(const MekfParams &params = MekfParams()) {
    Camera camera(DECIMAL(kGoldenFocal), DECIMAL(kGoldenXCenter), DECIMAL(kGoldenYCenter), 1280, 720);
    InitialAttitude initial;
    initial.attitude = GoldenInitialAttitude();
    initial.angularVelocity = {DECIMAL(0.01), DECIMAL(-0.02), DECIMAL(0.005)};
    initial.valid = true;
    MekfTracker tracker(params);
    tracker.Init(initial, 0, camera);
    return tracker;
}

/// Predicted pixel of a star at the tracker's current attitude (same formula as the filter's).
bool PredictPixel(const MekfTracker &tracker, const Vec3 &star, double *hx, double *hy) {
    Vec3 inCamera = tracker.Attitude().Rotate(star);
    if ((double)inCamera.x <= 1e-9) return false;
    double focalFactor = kGoldenFocal / (double)inCamera.x;
    *hx = -(double)inCamera.y * focalFactor + kGoldenXCenter;
    *hy = -(double)inCamera.z * focalFactor + kGoldenYCenter;
    return true;
}

}  // namespace

#ifndef LOST_FLOAT_MODE
TEST_CASE("MEKF matches the golden trace of the original tracker", "[event-tracker]") {
    std::ifstream fixture("test/fixtures/mekf-golden.csv");
    REQUIRE(fixture.is_open());

    std::vector<Vec3> stars = GoldenStars();
    MekfTracker tracker = GoldenTracker();

    std::string line;
    std::getline(fixture, line);  // header comment
    long accepted = 0;
    int nextCheckStep = -1;
    std::vector<double> golden;

    auto readCheckpoint = [&]() {
        if (!std::getline(fixture, line)) return false;
        golden.clear();
        std::stringstream ss(line);
        std::string field;
        while (std::getline(ss, field, ',')) golden.push_back(std::stod(field));
        nextCheckStep = (int)golden[0];
        return true;
    };
    REQUIRE(readCheckpoint());

    int checkpointsCompared = 0;
    for (int k = 1; k <= 4000; k++) {
        tracker.Predict((int64_t)k * 500);
        const Vec3 &star = stars[k % 6];
        double hx, hy;
        if (PredictPixel(tracker, star, &hx, &hy)) {
            double px = hx + 0.8 * std::sin(k * 0.37);
            double py = hy + 0.8 * std::cos(k * 0.91);
            if (k % 97 == 0) px += 25.0;
            if (tracker.Update(star, (decimal)px, (decimal)py)) accepted++;
        }
        if (k == nextCheckStep) {
            CHECK((double)tracker.Attitude().real == Approx(golden[1]).margin(1e-12));
            CHECK((double)tracker.Attitude().i == Approx(golden[2]).margin(1e-12));
            CHECK((double)tracker.Attitude().j == Approx(golden[3]).margin(1e-12));
            CHECK((double)tracker.Attitude().k == Approx(golden[4]).margin(1e-12));
            CHECK((double)tracker.AngularVelocity().x == Approx(golden[5]).margin(1e-12));
            CHECK((double)tracker.AngularVelocity().y == Approx(golden[6]).margin(1e-12));
            CHECK((double)tracker.AngularVelocity().z == Approx(golden[7]).margin(1e-12));
            CHECK(accepted == (long)golden[8]);
            for (int i = 0; i < 36; i++) {
                CHECK((double)tracker.CovarianceEntry(i / 6, i % 6) == Approx(golden[9 + i]).margin(1e-12));
            }
            checkpointsCompared++;
            if (!readCheckpoint()) break;
        }
    }
    CHECK(checkpointsCompared == 100);
    CHECK(accepted == 3959);   // 41 outliers rejected by the Mahalanobis gate
}

TEST_CASE("9-DOF MEKF matches the golden traces of the original tracker", "[event-tracker]") {
    struct FixtureCase {
        const char *path;
        decimal slewGateW0;
    };
    // Same scenario as the 6-DOF golden trace; psi = 2e-4 enables the WNOJ model. The second
    // fixture runs with the differentiable slew gate active (|omega| ~ 0.023 rad/s vs w0 = 0.03).
    const FixtureCase cases[2] = {
        {"test/fixtures/mekf9-golden.csv", DECIMAL(1e18)},
        {"test/fixtures/mekf9-slew-golden.csv", DECIMAL(0.03)},
    };
    for (const FixtureCase &fixtureCase : cases) {
        INFO(fixtureCase.path);
        std::ifstream fixture(fixtureCase.path);
        REQUIRE(fixture.is_open());

        MekfParams params;
        params.psi = DECIMAL(2e-4);
        params.slewGateW0 = fixtureCase.slewGateW0;
        std::vector<Vec3> stars = GoldenStars();
        MekfTracker tracker = GoldenTracker(params);
        REQUIRE(tracker.IsAccelModel());

        std::string line;
        std::getline(fixture, line);  // header comment
        long accepted = 0;
        int nextCheckStep = -1;
        std::vector<double> golden;
        auto readCheckpoint = [&]() {
            if (!std::getline(fixture, line)) return false;
            golden.clear();
            std::stringstream ss(line);
            std::string field;
            while (std::getline(ss, field, ',')) golden.push_back(std::stod(field));
            nextCheckStep = (int)golden[0];
            return true;
        };
        REQUIRE(readCheckpoint());

        int checkpointsCompared = 0;
        for (int k = 1; k <= 4000; k++) {
            tracker.Predict((int64_t)k * 500);
            const Vec3 &star = stars[k % 6];
            double hx, hy;
            if (PredictPixel(tracker, star, &hx, &hy)) {
                double px = hx + 0.8 * std::sin(k * 0.37);
                double py = hy + 0.8 * std::cos(k * 0.91);
                if (k % 97 == 0) px += 25.0;
                if (tracker.Update(star, (decimal)px, (decimal)py)) accepted++;
            }
            if (k == nextCheckStep) {
                // Columns: step, q[4], omega[3], alpha[3], accepted, adaptR2, P9[81].
                CHECK((double)tracker.Attitude().real == Approx(golden[1]).margin(1e-12));
                CHECK((double)tracker.Attitude().i == Approx(golden[2]).margin(1e-12));
                CHECK((double)tracker.Attitude().j == Approx(golden[3]).margin(1e-12));
                CHECK((double)tracker.Attitude().k == Approx(golden[4]).margin(1e-12));
                CHECK((double)tracker.AngularVelocity().x == Approx(golden[5]).margin(1e-12));
                CHECK((double)tracker.AngularVelocity().y == Approx(golden[6]).margin(1e-12));
                CHECK((double)tracker.AngularVelocity().z == Approx(golden[7]).margin(1e-12));
                CHECK((double)tracker.AngularAcceleration().x == Approx(golden[8]).margin(1e-12));
                CHECK((double)tracker.AngularAcceleration().y == Approx(golden[9]).margin(1e-12));
                CHECK((double)tracker.AngularAcceleration().z == Approx(golden[10]).margin(1e-12));
                CHECK(accepted == (long)golden[11]);
                CHECK((double)tracker.AdaptiveAssocRadius2(DECIMAL(4.0), DECIMAL(3.0), DECIMAL(30.0)) ==
                      Approx(golden[12]).margin(1e-12));
                for (int i = 0; i < 81; i++) {
                    CHECK((double)tracker.CovarianceEntry(i / 9, i % 9) == Approx(golden[13 + i]).margin(1e-12));
                }
                checkpointsCompared++;
                if (!readCheckpoint()) break;
            }
        }
        CHECK(checkpointsCompared == 100);
        CHECK(accepted == 3959);
    }
}
#endif

TEST_CASE("MEKF invariants hold through a tracking run", "[event-tracker]") {
    // Precision floors differ by decimal mode.
#ifdef LOST_FLOAT_MODE
    const double kNormEpsilon = 1e-5, kSymmetryMargin = 1e-7;
#else
    const double kNormEpsilon = 1e-9, kSymmetryMargin = 1e-14;
#endif
    std::vector<Vec3> stars = GoldenStars();
    MekfTracker tracker = GoldenTracker();

    for (int k = 1; k <= 1500; k++) {
        tracker.Predict((int64_t)k * 700);
        const Vec3 &star = stars[(k * 5) % 6];
        double hx, hy;
        if (PredictPixel(tracker, star, &hx, &hy)) {
            tracker.Update(star, (decimal)(hx + 0.5 * std::sin(k * 0.61)), (decimal)(hy - 0.5 * std::cos(k * 0.23)));
        }
        if (k % 250 != 0) continue;

        // Quaternion stays unit.
        const Quaternion &q = tracker.Attitude();
        CHECK((double)(q.real * q.real + q.i * q.i + q.j * q.j + q.k * q.k) == Approx(1.0).epsilon(kNormEpsilon));
        // Covariance stays symmetric with positive diagonal.
        for (int i = 0; i < 6; i++) {
            CHECK((double)tracker.CovarianceEntry(i, i) > 0.0);
            for (int j = 0; j < i; j++) {
                double a = (double)tracker.CovarianceEntry(i, j), b = (double)tracker.CovarianceEntry(j, i);
                CHECK(a == Approx(b).margin(kSymmetryMargin));
            }
        }
    }
    CHECK(tracker.numUpdates > 1000);
}

TEST_CASE("9-DOF MEKF invariants hold through a tracking run", "[event-tracker]") {
#ifdef LOST_FLOAT_MODE
    const double kNormEpsilon = 1e-5, kSymmetryMargin = 1e-7;
#else
    const double kNormEpsilon = 1e-9, kSymmetryMargin = 1e-14;
#endif
    MekfParams params;
    params.psi = DECIMAL(2e-4);
    params.slewGateW0 = DECIMAL(0.03);  // gate active
    std::vector<Vec3> stars = GoldenStars();
    MekfTracker tracker = GoldenTracker(params);

    for (int k = 1; k <= 1500; k++) {
        tracker.Predict((int64_t)k * 700);
        const Vec3 &star = stars[(k * 5) % 6];
        double hx, hy;
        if (PredictPixel(tracker, star, &hx, &hy)) {
            tracker.Update(star, (decimal)(hx + 0.5 * std::sin(k * 0.61)), (decimal)(hy - 0.5 * std::cos(k * 0.23)));
        }
        if (k % 250 != 0) continue;

        const Quaternion &q = tracker.Attitude();
        CHECK((double)(q.real * q.real + q.i * q.i + q.j * q.j + q.k * q.k) == Approx(1.0).epsilon(kNormEpsilon));
        for (int i = 0; i < 9; i++) {
            CHECK((double)tracker.CovarianceEntry(i, i) > 0.0);
            for (int j = 0; j < i; j++) {
                double a = (double)tracker.CovarianceEntry(i, j), b = (double)tracker.CovarianceEntry(j, i);
                CHECK(a == Approx(b).margin(kSymmetryMargin));
            }
        }
    }
    CHECK(tracker.numUpdates > 1000);
}

TEST_CASE("Adaptive association radius: capped when uncertain, near base when locked", "[event-tracker]") {
    // Fresh off Init the attitude sigma (sqrt(1e-4) rad ~ 70 px here) exceeds the cap: the radius
    // must sit exactly at the cap — that's the "wide after (re)acquisition" half of the design.
    MekfTracker fresh = GoldenTracker();
    CHECK((double)fresh.AdaptiveAssocRadius2(DECIMAL(4.0), DECIMAL(3.0), DECIMAL(30.0)) == Approx(900.0));

    // After converging on measurements, the covariance term shrinks and the radius approaches the
    // base — the "tight when locked" half.
    std::vector<Vec3> stars = GoldenStars();
    MekfTracker locked = GoldenTracker();
    for (int k = 1; k <= 1200; k++) {
        locked.Predict((int64_t)k * 500);
        const Vec3 &star = stars[k % 6];
        double hx, hy;
        if (PredictPixel(locked, star, &hx, &hy)) {
            locked.Update(star, (decimal)(hx + 0.3 * std::sin(k * 0.5)), (decimal)(hy + 0.3 * std::cos(k * 0.4)));
        }
    }
    double locked2 = (double)locked.AdaptiveAssocRadius2(DECIMAL(4.0), DECIMAL(3.0), DECIMAL(30.0));
    // Converged radius is set by the phi/measurement-noise balance (sigma ~ a couple px at this
    // tuning), so: well off the cap, never tighter than the base radius.
    CHECK(locked2 < 300.0);
    CHECK(locked2 >= 16.0);
}

TEST_CASE("MEKF state is defined before Init", "[event-tracker]") {
    // Regression guard: the constructor must fully initialize. A pre-Init read used to hit
    // indeterminate quaternion storage (UB), and IsAccelModel() disagreed with params.
    MekfParams sixDof;
    MekfTracker fresh(sixDof);
    const Quaternion &q = fresh.Attitude();
    CHECK((double)q.real == 1.0);
    CHECK((double)q.i == 0.0);
    CHECK((double)q.j == 0.0);
    CHECK((double)q.k == 0.0);
    CHECK((double)fresh.AngularVelocity().x == 0.0);
    CHECK((double)fresh.AngularAcceleration().z == 0.0);
    CHECK(fresh.TimestampUs() == 0);
    CHECK_FALSE(fresh.IsAccelModel());

    MekfParams nineDof;
    nineDof.psi = DECIMAL(2e-4);
    MekfTracker freshAccel(nineDof);
    CHECK(freshAccel.IsAccelModel());   // consistent with params, not just after Init
    CHECK((double)freshAccel.Attitude().real == 1.0);
}

TEST_CASE("MEKF projection and association basics", "[event-tracker]") {
    std::vector<Vec3> stars = GoldenStars();
    MekfTracker tracker = GoldenTracker();

    decimal projPx[8], projPy[8];
    int projIndex[8];
    int numProjected = tracker.ProjectCandidates(stars.data(), (int)stars.size(), projPx, projPy, projIndex);
    REQUIRE(numProjected == 6);  // all six were constructed in-frame

    SECTION("stars project where they were constructed") {
        const double starPx[6][2] = {{200, 150}, {640, 360}, {1000, 600}, {320, 500}, {900, 200}, {500, 300}};
        for (int k = 0; k < numProjected; k++) {
            CHECK((double)projPx[k] == Approx(starPx[projIndex[k]][0]).margin(1e-6));
            CHECK((double)projPy[k] == Approx(starPx[projIndex[k]][1]).margin(1e-6));
        }
    }

    SECTION("association picks the nearest within the radius") {
        CHECK(tracker.Associate(DECIMAL(201.0), DECIMAL(151.0), projPx, projPy, projIndex, numProjected) == 0);
        CHECK(tracker.Associate(DECIMAL(998.0), DECIMAL(601.0), projPx, projPy, projIndex, numProjected) == 2);
        // 5 px away from star 0, fixed radius is 4 px: no association.
        CHECK(tracker.Associate(DECIMAL(205.0), DECIMAL(150.0), projPx, projPy, projIndex, numProjected) == -1);
        // ...but an explicit wider radius^2 accepts it.
        CHECK(tracker.Associate(DECIMAL(205.0), DECIMAL(150.0), projPx, projPy, projIndex, numProjected,
                                DECIMAL(36.0)) == 0);
    }

    SECTION("behind-camera stars are not projected") {
        Vec3 behind = {-stars[0].x, -stars[0].y, -stars[0].z};
        CHECK(tracker.ProjectCandidates(&behind, 1, projPx, projPy, projIndex) == 0);
    }
}
