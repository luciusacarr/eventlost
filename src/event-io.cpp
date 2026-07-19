#include "event-io.hpp"

#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "attitude-utils.hpp"
#include "serialize-helpers.hpp"

namespace lost {

/// Slurp an entire file into a byte buffer. Empty on error.
static std::vector<unsigned char> ReadWholeFile(const std::string &path) {
    std::ifstream file(path, std::ios::binary | std::ios::ate);
    if (!file.is_open()) {
        std::cerr << "Cannot open event file: " << path << std::endl;
        return std::vector<unsigned char>();
    }

    std::streamsize size = file.tellg();
    file.seekg(0, std::ios::beg);
    std::vector<unsigned char> buffer(size);

    if (!file.read((char *)buffer.data(), size)) {
        std::cerr << "Cannot read event file: " << path << std::endl;
        return std::vector<unsigned char>();
    }
    return buffer;
}

static Quaternion DeserializeQuaternion(DeserializeContext *des) {
    double real = DeserializePrimitive<double>(des);
    double i = DeserializePrimitive<double>(des);
    double j = DeserializePrimitive<double>(des);
    double k = DeserializePrimitive<double>(des);

    return Quaternion((decimal)real, (decimal)i, (decimal)j, (decimal)k);
}

// Serialized sizes of the fixed headers, for bounds checks before parsing.
const size_t kEbinHeaderBytes = 128;
const size_t kEbinTrajectorySampleBytes = 40;
const size_t kEbinEventBytes = 12;
const size_t kLegacyHeaderBytes = 96;

/// Parse an EBIN v1 buffer (the magic value has already been checked, not consumed).
static std::unique_ptr<EventInput> ParseEbin(const std::vector<unsigned char> &buffer, const std::string &path) {
    // DeserializePrimitive doesn't bounds-check--prove the fixed header exists first.
    if (buffer.size() < kEbinHeaderBytes) {
        std::cerr << "Truncated EBIN file: " << path << std::endl;
        return std::unique_ptr<EventInput>();
    }

    DeserializeContext des(buffer.data());
    DeserializePrimitive<uint32_t>(&des); // magic, skip.

    // Check for version mismatch. Add a switch in future versions to keep backward-compatibility.
    uint32_t version = DeserializePrimitive<uint32_t>(&des);
    if (version != kEbinCurrentVersion) {
        std::cerr << "Unsupported EBIN version " << version << " in " << path << std::endl;
        return std::unique_ptr<EventInput>();
    }

    // Load camera params and load reading params.
    uint32_t width = DeserializePrimitive<uint32_t>(&des);
    uint32_t height = DeserializePrimitive<uint32_t>(&des);
    double focalLength = DeserializePrimitive<double>(&des);
    double xCenter = DeserializePrimitive<double>(&des);
    double yCenter = DeserializePrimitive<double>(&des);

    DeserializePrimitive<uint32_t>(&des);  // flags, reserved

    uint64_t numEvents = DeserializePrimitive<uint64_t>(&des);
    uint64_t numTrajectorySamples = DeserializePrimitive<uint64_t>(&des);
    Quaternion initialAttitude = DeserializeQuaternion(&des);
    double omegaX = DeserializePrimitive<double>(&des);
    double omegaY = DeserializePrimitive<double>(&des);
    double omegaZ = DeserializePrimitive<double>(&des);
    int64_t startTimestampUs = DeserializePrimitive<int64_t>(&des);

    // Verify the event sizes match the header.
    if (numTrajectorySamples > (buffer.size() - kEbinHeaderBytes) / kEbinTrajectorySampleBytes ||
        numEvents > (buffer.size() - kEbinHeaderBytes - numTrajectorySamples * kEbinTrajectorySampleBytes) / kEbinEventBytes) {
        std::cerr << "Truncated EBIN file: " << path << std::endl;
        return std::unique_ptr<EventInput>();
    }

    // Load camera-ground-truth coordinates. Not used by pipeline--only testing.
    std::vector<TimedAttitude> expectedTrajectory;
    expectedTrajectory.reserve(numTrajectorySamples);
    for (uint64_t i = 0; i < numTrajectorySamples; i++) {
        int64_t timestampUs = DeserializePrimitive<int64_t>(&des);
        Quaternion attitude = DeserializeQuaternion(&des);
        expectedTrajectory.push_back(TimedAttitude(timestampUs, attitude));
    }

    // Gathers each column ts[], xs[], ys[] and 'zips' them together into the events array.
    const int64_t *timestamps = DeserializeArray<int64_t>(&des, numEvents);
    const uint16_t *xs = DeserializeArray<uint16_t>(&des, numEvents);
    const uint16_t *ys = DeserializeArray<uint16_t>(&des, numEvents);
    EventStream events;
    events.reserve(numEvents);
    for (uint64_t i = 0; i < numEvents; i++) {
        events.push_back(Event(timestamps[i], xs[i], ys[i]));
    }

    // Builds the camera object and returns the pipeline input.
    Camera camera((decimal)focalLength, (decimal)xCenter, (decimal)yCenter, width, height);
    return std::unique_ptr<EventInput>(new EbinEventInput(
        camera, std::move(events), std::move(expectedTrajectory),
        TimedAttitude(startTimestampUs, initialAttitude),
        Vec3{(decimal)omegaX, (decimal)omegaY, (decimal)omegaZ}));
}

// Resolution of the legacy dump format, which does not store it (the recordings come from an
// IMX636 event camera).
const int kLegacyXResolution = 1280;
const int kLegacyYResolution = 720;

/// Parse the legacy headerless dump produced by the research repo's tracker/dump_track.py.
static std::unique_ptr<EventInput> ParseLegacyDump(const std::vector<unsigned char> &buffer, const std::string &path) {
    if (buffer.size() < kLegacyHeaderBytes) {
        std::cerr << "Truncated legacy event dump: " << path << std::endl;
        return std::unique_ptr<EventInput>();
    }
    DeserializeContext des(buffer.data());
    double focalLength = DeserializePrimitive<double>(&des);
    double xCenter = DeserializePrimitive<double>(&des);
    double yCenter = DeserializePrimitive<double>(&des);
    int32_t numEvents = DeserializePrimitive<int32_t>(&des);
    int32_t numTrajectorySamples = DeserializePrimitive<int32_t>(&des);
    Quaternion initialAttitude = DeserializeQuaternion(&des);
    double omegaX = DeserializePrimitive<double>(&des);
    double omegaY = DeserializePrimitive<double>(&des);
    double omegaZ = DeserializePrimitive<double>(&des);
    double startT = DeserializePrimitive<double>(&des);
    if (numEvents < 0 || numTrajectorySamples < 0 ||
        buffer.size() < des.GetOffset() + sizeof(double) * (5 * (size_t)numTrajectorySamples + 3 * (size_t)numEvents)) {
        std::cerr << "Truncated legacy event dump: " << path << std::endl;
        return std::unique_ptr<EventInput>();
    }

    std::vector<TimedAttitude> expectedTrajectory;
    expectedTrajectory.reserve(numTrajectorySamples);
    for (int32_t i = 0; i < numTrajectorySamples; i++) {
        double t = DeserializePrimitive<double>(&des);
        Quaternion attitude = DeserializeQuaternion(&des);
        expectedTrajectory.push_back(TimedAttitude(SToTimestampUs((decimal)t), attitude));
    }

    const double *eventDoubles = DeserializeArray<double>(&des, 3 * (int64_t)numEvents);
    EventStream events;
    events.reserve(numEvents);
    for (int32_t i = 0; i < numEvents; i++) {
        events.push_back(Event(SToTimestampUs((decimal)eventDoubles[3 * i]),
                               (uint16_t)eventDoubles[3 * i + 1],
                               (uint16_t)eventDoubles[3 * i + 2]));
    }

    Camera camera((decimal)focalLength, (decimal)xCenter, (decimal)yCenter,
                  kLegacyXResolution, kLegacyYResolution);
    return std::unique_ptr<EventInput>(new EbinEventInput(
        camera, std::move(events), std::move(expectedTrajectory),
        TimedAttitude(SToTimestampUs((decimal)startT), initialAttitude),
        Vec3{(decimal)omegaX, (decimal)omegaY, (decimal)omegaZ}));
}

std::unique_ptr<EventInput> OpenEventInput(const std::string &path) {
    std::vector<unsigned char> buffer = ReadWholeFile(path);
    if (buffer.size() < sizeof(uint32_t)) {
        if (!buffer.empty()) {
            std::cerr << "Event file too short: " << path << std::endl;
        }
        return std::unique_ptr<EventInput>();
    }
    DeserializeContext des(buffer.data());
    uint32_t magic = DeserializePrimitive<uint32_t>(&des);
    if (magic == kEbinMagicValue) {
        return ParseEbin(buffer, path);
    }
    return ParseLegacyDump(buffer, path);
}

static void SerializeQuaternion(SerializeContext *ser, const Quaternion &quaternion) {
    SerializePrimitive<double>(ser, (double)quaternion.real);
    SerializePrimitive<double>(ser, (double)quaternion.i);
    SerializePrimitive<double>(ser, (double)quaternion.j);
    SerializePrimitive<double>(ser, (double)quaternion.k);
}

void WriteEbin(const EventInput &input, std::ostream *stream) {
    const Camera &camera = input.InputCamera();
    const EventStream &events = input.Events();
    const std::vector<TimedAttitude> *expectedTrajectory = input.ExpectedTrajectory();
    const TimedAttitude *providedInitialAttitude = input.ProvidedInitialAttitude();
    const Vec3 *providedInitialAngularVelocity = input.ProvidedInitialAngularVelocity();

    SerializeContext ser;
    SerializePrimitive<uint32_t>(&ser, kEbinMagicValue);
    SerializePrimitive<uint32_t>(&ser, kEbinCurrentVersion);
    SerializePrimitive<uint32_t>(&ser, camera.XResolution());
    SerializePrimitive<uint32_t>(&ser, camera.YResolution());
    SerializePrimitive<double>(&ser, (double)camera.FocalLength());
    SerializePrimitive<double>(&ser, (double)camera.XCenter());
    SerializePrimitive<double>(&ser, (double)camera.YCenter());
    SerializePrimitive<uint32_t>(&ser, 0);  // flags, reserved
    SerializePrimitive<uint64_t>(&ser, events.size());
    SerializePrimitive<uint64_t>(&ser, expectedTrajectory == NULL ? 0 : expectedTrajectory->size());
    SerializeQuaternion(&ser, providedInitialAttitude == NULL
                                  ? Quaternion(DECIMAL(1.0), DECIMAL(0.0), DECIMAL(0.0), DECIMAL(0.0))
                                  : providedInitialAttitude->attitude);
    Vec3 omega = providedInitialAngularVelocity == NULL
                     ? Vec3{DECIMAL(0.0), DECIMAL(0.0), DECIMAL(0.0)}
                     : *providedInitialAngularVelocity;
    SerializePrimitive<double>(&ser, (double)omega.x);
    SerializePrimitive<double>(&ser, (double)omega.y);
    SerializePrimitive<double>(&ser, (double)omega.z);
    SerializePrimitive<int64_t>(&ser, providedInitialAttitude == NULL ? 0 : providedInitialAttitude->timestampUs);

    if (expectedTrajectory != NULL) {
        for (const TimedAttitude &sample : *expectedTrajectory) {
            SerializePrimitive<int64_t>(&ser, sample.timestampUs);
            SerializeQuaternion(&ser, sample.attitude);
        }
    }
    for (const Event &event : events) {
        SerializePrimitive<int64_t>(&ser, event.timestampUs);
    }
    for (const Event &event : events) {
        SerializePrimitive<uint16_t>(&ser, event.x);
    }
    for (const Event &event : events) {
        SerializePrimitive<uint16_t>(&ser, event.y);
    }

    stream->write((const char *)ser.buffer.data(), ser.buffer.size());
}

}  // namespace lost
