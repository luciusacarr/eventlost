#include <stdio.h>

#include <fstream>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <catch.hpp>

#include "attitude-utils.hpp"
#include "camera.hpp"
#include "event-io.hpp"
#include "event-types.hpp"
#include "serialize-helpers.hpp"

using namespace lost;  // NOLINT

/// RAII helper: a temp file path removed at the end of the test.
class TempEventFile {
public:
    explicit TempEventFile(const std::string &path) : path(path) { }
    ~TempEventFile() { remove(path.c_str()); }
    const std::string path;
};

static EbinEventInput MakeTestInput() {
    Camera camera(DECIMAL(1200.5), DECIMAL(640.25), DECIMAL(360.75), 1280, 720);
    EventStream events;
    events.push_back(Event(1000000, 12, 34));
    events.push_back(Event(1000500, 56, 78));
    events.push_back(Event(1002000, 1279, 719));
    std::vector<TimedAttitude> trajectory;
    trajectory.push_back(TimedAttitude(1000000, Quaternion(DECIMAL(1.0), DECIMAL(0.0), DECIMAL(0.0), DECIMAL(0.0))));
    trajectory.push_back(TimedAttitude(1500000, Quaternion(DECIMAL(0.5), DECIMAL(0.5), DECIMAL(0.5), DECIMAL(0.5))));
    TimedAttitude initialAttitude(1000000, Quaternion(DECIMAL(0.9), DECIMAL(0.1), DECIMAL(0.2), DECIMAL(0.3)));
    Vec3 initialOmega = {DECIMAL(0.01), DECIMAL(-0.02), DECIMAL(0.03)};
    return EbinEventInput(camera, std::move(events), std::move(trajectory), initialAttitude, initialOmega);
}

TEST_CASE("EBIN v1 round trip", "[event-io]") {
    TempEventFile temp("test-event-io-roundtrip.ebin");
    EbinEventInput original = MakeTestInput();
    {
        std::ofstream file(temp.path, std::ios::binary);
        WriteEbin(original, &file);
    }

    std::unique_ptr<EventInput> readBack = OpenEventInput(temp.path);
    REQUIRE(readBack.get() != NULL);

    CHECK(readBack->InputCamera().XResolution() == 1280);
    CHECK(readBack->InputCamera().YResolution() == 720);
    CHECK(readBack->InputCamera().FocalLength() == Approx(1200.5));
    CHECK(readBack->InputCamera().XCenter() == Approx(640.25));
    CHECK(readBack->InputCamera().YCenter() == Approx(360.75));

    REQUIRE(readBack->Events().size() == original.Events().size());
    for (size_t i = 0; i < original.Events().size(); i++) {
        CHECK(readBack->Events()[i].timestampUs == original.Events()[i].timestampUs);
        CHECK(readBack->Events()[i].x == original.Events()[i].x);
        CHECK(readBack->Events()[i].y == original.Events()[i].y);
    }

    REQUIRE(readBack->ExpectedTrajectory() != NULL);
    REQUIRE(readBack->ExpectedTrajectory()->size() == 2);
    CHECK((*readBack->ExpectedTrajectory())[1].timestampUs == 1500000);
    CHECK((*readBack->ExpectedTrajectory())[1].attitude.real == Approx(0.5));

    REQUIRE(readBack->ProvidedInitialAttitude() != NULL);
    CHECK(readBack->ProvidedInitialAttitude()->timestampUs == 1000000);
    CHECK(readBack->ProvidedInitialAttitude()->attitude.k == Approx(0.3));
    REQUIRE(readBack->ProvidedInitialAngularVelocity() != NULL);
    CHECK(readBack->ProvidedInitialAngularVelocity()->y == Approx(-0.02));
}

TEST_CASE("Legacy headerless dump parses", "[event-io]") {
    TempEventFile temp("test-event-io-legacy.bin");

    // Hand-build a legacy dump: focal,cx,cy; ne,ng (int32); q0[4]; om0[3]; tstart;
    // ng * (t, q[4]); ne * (t, x, y) — all doubles except the two int32 counts.
    SerializeContext ser;
    SerializePrimitive<double>(&ser, 1200.5);
    SerializePrimitive<double>(&ser, 640.0);
    SerializePrimitive<double>(&ser, 360.0);
    SerializePrimitive<int32_t>(&ser, 2);   // numEvents
    SerializePrimitive<int32_t>(&ser, 1);   // numTrajectorySamples
    const double q0[4] = {0.9, 0.1, 0.2, 0.3};
    for (double component : q0) SerializePrimitive<double>(&ser, component);
    SerializePrimitive<double>(&ser, 0.01);
    SerializePrimitive<double>(&ser, -0.02);
    SerializePrimitive<double>(&ser, 0.03);
    SerializePrimitive<double>(&ser, 5.0);  // tstart seconds
    const double gt[5] = {5.5, 1.0, 0.0, 0.0, 0.0};
    for (double value : gt) SerializePrimitive<double>(&ser, value);
    const double eventTriples[6] = {5.0, 100.0, 200.0, 5.25, 101.0, 201.0};
    for (double value : eventTriples) SerializePrimitive<double>(&ser, value);
    {
        std::ofstream file(temp.path, std::ios::binary);
        file.write((const char *)ser.buffer.data(), ser.buffer.size());
    }

    std::unique_ptr<EventInput> input = OpenEventInput(temp.path);
    REQUIRE(input.get() != NULL);

    // Legacy format assumes 1280x720 and second-based timestamps.
    CHECK(input->InputCamera().XResolution() == 1280);
    CHECK(input->InputCamera().YResolution() == 720);
    REQUIRE(input->Events().size() == 2);
    CHECK(input->Events()[0].timestampUs == 5000000);
    CHECK(input->Events()[1].timestampUs == 5250000);
    CHECK(input->Events()[1].x == 101);
    CHECK(input->Events()[1].y == 201);
    REQUIRE(input->ExpectedTrajectory() != NULL);
    CHECK((*input->ExpectedTrajectory())[0].timestampUs == 5500000);
    REQUIRE(input->ProvidedInitialAttitude() != NULL);
    CHECK(input->ProvidedInitialAttitude()->timestampUs == 5000000);
    CHECK(input->ProvidedInitialAttitude()->attitude.real == Approx(0.9));
}

TEST_CASE("Missing and truncated event files fail gracefully", "[event-io]") {
    CHECK(OpenEventInput("this-file-does-not-exist.ebin").get() == NULL);

    TempEventFile temp("test-event-io-truncated.bin");
    {
        std::ofstream file(temp.path, std::ios::binary);
        const char just12Bytes[12] = {0};
        file.write(just12Bytes, sizeof(just12Bytes));
    }
    CHECK(OpenEventInput(temp.path).get() == NULL);
}
