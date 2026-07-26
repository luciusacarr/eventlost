#ifndef EVENT_TYPES_H
#define EVENT_TYPES_H

#include <stdint.h>

#include <vector>

#include "attitude-utils.hpp"
#include "decimal.hpp"

namespace lost {

/**
 * A single event from a neuromorphic (event) camera.
 * Timestamps are integer microseconds, matching what event-camera hardware produces. Using an
 * integer type (rather than #decimal) keeps microsecond precision at any absolute time, even when
 * built in float mode.
 * @note Polarity is not stored because the pipeline consumes ON events only; readers of raw
 * sensor formats must filter to ON before constructing Events. On the real sensor, ON events form
 * a compact head leading the star center by ~+0.5 px (a stable centroid), while OFF events form a
 * long diffuse trailing wake (-2.3 to -3.6 px, aperture-dependent) with no stable centroid, so
 * including them measurably hurts accuracy (measured on real recordings; the ON/OFF-midpoint
 * bias-cancellation hypothesis was tested and does not hold).
 */
struct Event {
    Event() = default;
    Event(int64_t timestampUs, uint16_t x, uint16_t y)
        : timestampUs(timestampUs), x(x), y(y) { }

    /// Event timestamp in microseconds.
    int64_t timestampUs;
    /// Pixel column of the event.
    uint16_t x;
    /// Pixel row of the event.
    uint16_t y;
};

/// A time-ordered sequence of events.
typedef std::vector<Event> EventStream;

/// An attitude sample at a specific time. Used for ground truth, the tracker trace, and smoother output.
struct TimedAttitude {
    TimedAttitude() = default;
    TimedAttitude(int64_t timestampUs, const Quaternion &attitude)
        : timestampUs(timestampUs), attitude(attitude) { }

    /// Sample timestamp in microseconds (same epoch as Event::timestampUs).
    int64_t timestampUs;
    /// Attitude of the camera at ::timestampUs.
    Quaternion attitude;
};

/**
 * An event that passed the tracker's association and residual gates, together with the catalog
 * star it was associated to. These are the measurements the smoother refits.
 */
struct AcceptedEvent {
    AcceptedEvent() = default;
    AcceptedEvent(int64_t timestampUs, const Vec2 &position, const Vec3 &catalogSpatial, decimal magnitude)
        : timestampUs(timestampUs), position(position), catalogSpatial(catalogSpatial), magnitude(magnitude) { }

    /// Event timestamp in microseconds.
    int64_t timestampUs;
    /// Raw event position on the sensor, in pixels.
    Vec2 position;
    /// Unit vector to the associated catalog star, in the celestial frame.
    Vec3 catalogSpatial;
    /// Visual magnitude of the associated star.
    decimal magnitude;
};

/**
 * Convert a *duration* in microseconds to seconds as a #decimal.
 * Correct for differences of timestamps (e.g. a filter's dt), which are small and feed decimal
 * math directly. Do NOT use it on an absolute timestamp in float mode: a float has ~7 significant
 * digits, so an absolute time of 30 s already quantizes to ~2 us and an hour-scale sensor clock
 * to hundreds of us. Use TimestampUsToSeconds for absolute time.
 */
constexpr decimal TimestampUsToS(int64_t timestampUs) {
    return timestampUs / DECIMAL(1e6);
}

/**
 * Convert an absolute timestamp in microseconds to seconds as a `double`, independent of the
 * decimal mode. Time is a coordinate whose required resolution (microseconds) is fixed while its
 * magnitude grows without bound, so it never follows #decimal — the same reasoning that makes
 * Event::timestampUs an int64_t.
 */
constexpr double TimestampUsToSeconds(int64_t timestampUs) {
    return timestampUs / 1e6;
}

/// Convert a #decimal duration in seconds to microseconds, rounding to nearest.
constexpr int64_t SToTimestampUs(decimal seconds) {
    return (int64_t)(seconds * DECIMAL(1e6) + (seconds >= DECIMAL(0.0) ? DECIMAL(0.5) : DECIMAL(-0.5)));
}

/// Convert an absolute time in seconds (double, see TimestampUsToSeconds) to microseconds.
constexpr int64_t SecondsToTimestampUs(double seconds) {
    return (int64_t)(seconds * 1e6 + (seconds >= 0.0 ? 0.5 : -0.5));
}

}  // namespace lost

#endif  // EVENT_TYPES_H
