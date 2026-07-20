#include <algorithm>
#include <vector>

#include <catch.hpp>

#include "attitude-utils.hpp"
#include "event-pipeline.hpp"
#include "track-output.hpp"

using namespace lost;  // NOLINT

static Quaternion RotationAboutZ(decimal radians) {
    return Quaternion(DECIMAL_COS(radians / DECIMAL(2.0)), DECIMAL(0.0), DECIMAL(0.0),
                      DECIMAL_SIN(radians / DECIMAL(2.0)));
}

// Float mode has a much higher angle-difference noise floor: near-identity quaternions lose the
// angle entirely (cos(theta/2) rounds to 1.0f below ~400 arcsec), so test angles and tolerances
// are calibrated per mode.
#ifdef LOST_FLOAT_MODE
const double kTestAngleArcsec = 3600.0, kAngleEpsilon = 1e-3, kZeroMargin = 1e-2, kDeltaMargin = 400.0;
#else
const double kTestAngleArcsec = 100.0, kAngleEpsilon = 1e-6, kZeroMargin = 1e-9, kDeltaMargin = 1e-5;
#endif

TEST_CASE("Attitude difference in arcseconds", "[track-output]") {
    Quaternion identity(DECIMAL(1.0), DECIMAL(0.0), DECIMAL(0.0), DECIMAL(0.0));
    Quaternion small = RotationAboutZ(DegToRad(DECIMAL(kTestAngleArcsec) / DECIMAL(3600.0)));
    CHECK((double)AttitudeDifferenceArcsec(identity, small) == Approx(kTestAngleArcsec).epsilon(kAngleEpsilon));
    // q and -q are the same rotation.
    Quaternion negated(-small.real, -small.i, -small.j, -small.k);
    CHECK((double)AttitudeDifferenceArcsec(identity, negated) == Approx(kTestAngleArcsec).epsilon(kAngleEpsilon));
    CHECK((double)AttitudeDifferenceArcsec(small, small) == Approx(0.0).margin(kZeroMargin));
}

TEST_CASE("Track comparison uses per-interval deltas and skips unknown samples", "[track-output]") {
    // Expected trajectory: rotate about z by 1 degree every 0.5 s.
    std::vector<TimedAttitude> expected;
    for (int i = 0; i < 6; i++) {
        expected.push_back(TimedAttitude((int64_t)i * 500000, RotationAboutZ(DegToRad((decimal)i))));
    }

    EventPipelineOutput output;
    output.valid = true;
    output.attitudeAtExpected.resize(expected.size());
    output.attitudeKnown.assign(expected.size(), true);
    for (int i = 0; i < 6; i++) {
        // Tracker matches the deltas exactly, but with a fixed 90-degree frame offset:
        // the delta-based metric must report zero error anyway.
        output.attitudeAtExpected[i] = TimedAttitude(
            expected[i].timestampUs,
            RotationAboutZ(DegToRad((decimal)i) + DECIMAL_M_PI_2));
    }

    SECTION("perfect deltas, fixed offset: zero error") {
        TrackComparison comparison = CompareTrackOutput(output, expected);
        REQUIRE(comparison.valid);
        CHECK(comparison.numIntervals == 5);
        CHECK((double)comparison.trackerArcsecMedian == Approx(0.0).margin(kDeltaMargin));
    }

    SECTION("one bad sample perturbs exactly two intervals") {
        output.attitudeAtExpected[3] = TimedAttitude(
            expected[3].timestampUs,
            RotationAboutZ(DegToRad(DECIMAL(3.0)) + DECIMAL_M_PI_2 + DegToRad(DECIMAL(0.1))));
        TrackComparison comparison = CompareTrackOutput(output, expected);
        // 5 intervals: three near zero (acos noise floor), two at ~360 arcsec (0.1 deg).
        // Median = the largest of the near-zero three.
        CHECK(comparison.numIntervals == 5);
        CHECK((double)comparison.trackerArcsecMedian == Approx(0.0).margin(std::max(0.05, kDeltaMargin)));
    }

    SECTION("unknown samples drop their intervals") {
        output.attitudeKnown[0] = false;  // drops interval 0-1
        output.attitudeKnown[1] = false;  // drops interval 1-2
        TrackComparison comparison = CompareTrackOutput(output, expected);
        CHECK(comparison.numIntervals == 3);
    }

    SECTION("all unknown: invalid comparison") {
        output.attitudeKnown.assign(expected.size(), false);
        TrackComparison comparison = CompareTrackOutput(output, expected);
        CHECK_FALSE(comparison.valid);
    }
}
