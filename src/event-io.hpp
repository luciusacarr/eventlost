#ifndef EVENT_IO_H
#define EVENT_IO_H

#include <stdint.h>

#include <memory>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

#include "camera.hpp"
#include "event-types.hpp"

namespace lost {

/// Magic value at the beginning of every EBIN event recording ("EVBN", little-endian).
const uint32_t kEbinMagicValue = 0x4E425645;
/// The EBIN version written by WriteEbin.
const uint32_t kEbinCurrentVersion = 1;

/**
 * An event recording, plus everything else known about how it was captured.
 * The analogue of LOST's PipelineInput: concrete subclasses read events from different sources,
 * and the tracking pipeline consumes this interface only. All expected/initial accessors may
 * return NULL when the source does not provide them.
 */
class EventInput {
public:
    virtual ~EventInput() { }

    /// The camera the events were recorded with.
    virtual const Camera &InputCamera() const = 0;
    /// The recorded events, sorted by timestamp.
    virtual const EventStream &Events() const = 0;
    /// The true trajectory, if known. Used for comparison, never by the pipeline itself.
    virtual const std::vector<TimedAttitude> *ExpectedTrajectory() const { return NULL; }
    /// A bootstrap attitude sample provided with the recording, if any (see the "gt" initial-attitude algorithm).
    virtual const TimedAttitude *ProvidedInitialAttitude() const { return NULL; }
    /// A bootstrap angular velocity (rad/s, camera frame) provided with the recording, if any.
    virtual const Vec3 *ProvidedInitialAngularVelocity() const { return NULL; }
};

/**
 * An event recording read from an EBIN file.
 *
 * EBIN v1 layout (all values little-endian, serialized with serialize-helpers, so every value is
 * naturally aligned relative to the start of the file):
 *
 *     uint32 magic = kEbinMagicValue
 *     uint32 version
 *     uint32 width, uint32 height
 *     double focalLength, double xCenter, double yCenter    (pixels)
 *     uint32 flags                                          (reserved, 0)
 *     uint64 numEvents, uint64 numTrajectorySamples
 *     double q0[4] (real,i,j,k), double omega0[3]           (bootstrap attitude + angular velocity)
 *     int64  startTimestampUs
 *     numTrajectorySamples * { int64 timestampUs, double q[4] }
 *     int64  eventTimestampsUs[numEvents]                   (bulk arrays, structure-of-arrays)
 *     uint16 eventXs[numEvents]
 *     uint16 eventYs[numEvents]
 *
 * On-disk types are fixed (double/int64) regardless of the decimal mode of the build, so files are
 * portable between float and double builds.
 *
 * EBIN files contain ON-polarity events only (see the Event polarity note in event-types.hpp);
 * whatever produces an EBIN file is responsible for the polarity filter.
 *
 * For compatibility, this class also reads the legacy headerless dump format produced by the
 * research repo's tracker/dump_track.py (sniffed by the absence of the magic value): doubles
 * focal,cx,cy; int32 numEvents,numGt; double q0[4]; double omega0[3]; double startT; numGt *
 * { double t, double q[4] }; numEvents * { double t, x, y }; camera resolution assumed 1280x720
 * and timestamps in seconds.
 */
class EbinEventInput final : public EventInput {
public:
    EbinEventInput(const Camera &camera, EventStream &&events,
                   std::vector<TimedAttitude> &&expectedTrajectory,
                   const TimedAttitude &providedInitialAttitude,
                   const Vec3 &providedInitialAngularVelocity)
        : camera(camera), events(std::move(events)), expectedTrajectory(std::move(expectedTrajectory)),
          providedInitialAttitude(providedInitialAttitude),
          providedInitialAngularVelocity(providedInitialAngularVelocity) { }

    const Camera &InputCamera() const override { return camera; }
    const EventStream &Events() const override { return events; }
    const std::vector<TimedAttitude> *ExpectedTrajectory() const override {
        return expectedTrajectory.empty() ? NULL : &expectedTrajectory;
    }
    const TimedAttitude *ProvidedInitialAttitude() const override { return &providedInitialAttitude; }
    const Vec3 *ProvidedInitialAngularVelocity() const override { return &providedInitialAngularVelocity; }

private:
    Camera camera;
    EventStream events;
    std::vector<TimedAttitude> expectedTrajectory;
    TimedAttitude providedInitialAttitude;
    Vec3 providedInitialAngularVelocity;
};

/**
 * Read an event recording from \p path, sniffing the format (EBIN v1 or the legacy headerless dump).
 * @return The recording, or NULL on error (a message is printed to stderr).
 */
std::unique_ptr<EventInput> OpenEventInput(const std::string &path);

/// Serialize \p input to \p stream in EBIN v1 format.
void WriteEbin(const EventInput &input, std::ostream *stream);

}  // namespace lost

#endif  // EVENT_IO_H
