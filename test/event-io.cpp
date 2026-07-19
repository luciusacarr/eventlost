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

TEST_CASE("Non-EBIN files are rejected by magic", "[event-io]") {
    TempEventFile temp("test-event-io-notebin.bin");
    {
        // A plausible-looking binary file that isn't EBIN (starts with a double, like the
        // retired legacy dump format did).
        std::ofstream file(temp.path, std::ios::binary);
        SerializeContext ser;
        for (int i = 0; i < 20; i++) SerializePrimitive<double>(&ser, 1200.5 + i);
        file.write((const char *)ser.buffer.data(), ser.buffer.size());
    }
    CHECK(OpenEventInput(temp.path).get() == NULL);
}

TEST_CASE("Missing and truncated event files fail gracefully", "[event-io]") {
    CHECK(OpenEventInput("this-file-does-not-exist.ebin").get() == NULL);

    // Valid magic, but the file ends inside the fixed header.
    TempEventFile temp("test-event-io-truncated.bin");
    {
        std::ofstream file(temp.path, std::ios::binary);
        SerializeContext ser;
        SerializePrimitive<uint32_t>(&ser, kEbinMagicValue);
        SerializePrimitive<uint32_t>(&ser, kEbinCurrentVersion);
        SerializePrimitive<uint32_t>(&ser, 7);
        file.write((const char *)ser.buffer.data(), ser.buffer.size());
    }
    CHECK(OpenEventInput(temp.path).get() == NULL);

    // Complete header, but the declared event count doesn't fit in the file.
    TempEventFile overdeclared("test-event-io-overdeclared.ebin");
    {
        EbinEventInput original = MakeTestInput();
        SerializeContext ser;
        std::ofstream file(overdeclared.path, std::ios::binary);
        WriteEbin(original, &file);
    }
    {
        // Corrupt numEvents (offset 48) to a huge value.
        std::fstream file(overdeclared.path, std::ios::binary | std::ios::in | std::ios::out);
        file.seekp(48);
        uint64_t huge = ~(uint64_t)0 / 2;
        file.write((const char *)&huge, sizeof(huge));
    }
    CHECK(OpenEventInput(overdeclared.path).get() == NULL);
}
