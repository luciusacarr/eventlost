#ifndef EVENT_CENTROIDERS_H
#define EVENT_CENTROIDERS_H

#include <vector>

#include "camera.hpp"
#include "decimal.hpp"
#include "event-types.hpp"
#include "star-utils.hpp"

namespace lost {

/**
 * An event-count image: how many events landed on each pixel during an accumulation window.
 * The event analogue of LOST's 8-bit Image, but with float counts because the blur stage needs
 * fractional values.
 */
class AccumulatedImage {
public:
    AccumulatedImage(int width, int height)
        : counts((size_t)width * height, 0.0f), width(width), height(height) { }

    /// Count at pixel (x,y). No bounds checking.
    float At(int x, int y) const { return counts[(size_t)y * width + x]; }

    std::vector<float> counts;
    int width;
    int height;
};

/// Tuning for DetectBrightCentroids. Defaults match the validated tracker configuration.
class EventCentroidParams {
public:
    /// Maximum number of centroids to return (brightest first).
    int maxCentroids = 14;
    /// Standard deviation of the Gaussian blur applied to the accumulated image, in pixels.
    decimal blurSigma = DECIMAL(2.0);
    /// Peaks dimmer than this fraction of the brightest blurred pixel are ignored.
    decimal relativeThreshold = DECIMAL(0.06);
    /// Minimum separation between two returned centroids, in pixels.
    int minSeparation = 12;
    /// Half-width of the sub-pixel center-of-gravity window, in pixels.
    int subpixelWindow = 3;
    /**
     * Use the iterative background-gated center of gravity instead of the fixed single-pass
     * window: recenter up to three times, counting only pixels confidently above the local
     * background (25% of the local peak). De-biases centroids of stars with asymmetric halos.
     */
    bool backgroundGated = false;
};

/// Accumulate \p numEvents events into a per-pixel count image of \p camera's resolution.
AccumulatedImage AccumulateEvents(const Event *events, int numEvents, const Camera &camera);

/**
 * Detect bright-star sub-pixel centroids in an accumulation window of events.
 *
 * Pipeline: accumulate events per pixel, separable Gaussian blur, local-maximum peak detection
 * with a minimum-separation window, then an intensity-weighted sub-pixel center of gravity on the
 * raw (unblurred) accumulator around each peak. Peaks are returned brightest-first.
 *
 * This is the event analogue of a CentroidAlgorithm: it is used by the lost-in-space
 * initialization and by re-acquisition, never in the per-event hot loop.
 */
Stars DetectBrightCentroids(const Event *events, int numEvents, const Camera &camera,
                            const EventCentroidParams &params);

}  // namespace lost

#endif  // EVENT_CENTROIDERS_H
