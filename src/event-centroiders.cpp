#include "event-centroiders.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace lost {

AccumulatedImage AccumulateEvents(const Event *events, int numEvents, const Camera &camera) {
    AccumulatedImage image(camera.XResolution(), camera.YResolution());
    for (int i = 0; i < numEvents; i++) {
        int x = events[i].x;
        int y = events[i].y;
        if (x < image.width && y < image.height) {
            image.counts[(size_t)y * image.width + x] += 1.0f;
        }
    }
    return image;
}

/// Separable Gaussian blur of an accumulated image. Kernel radius is 3 sigma.
// Internal arithmetic is deliberately float-image/double-sums, matching the validated tracker
// numerics in both decimal modes.
static std::vector<float> GaussianBlur(const AccumulatedImage &image, double sigma) {
    const int width = image.width, height = image.height;
    int radius = std::max(1, (int)std::ceil(3 * sigma));
    std::vector<double> kernel(2 * radius + 1);
    double kernelSum = 0;
    for (int i = -radius; i <= radius; i++) {
        kernel[i + radius] = std::exp(-0.5 * i * i / (sigma * sigma));
        kernelSum += kernel[i + radius];
    }
    for (double &value : kernel) {
        value /= kernelSum;
    }

    std::vector<float> horizontal((size_t)width * height, 0.0f);
    for (int y = 0; y < height; y++) {
        for (int x = 0; x < width; x++) {
            double sum = 0;
            for (int d = -radius; d <= radius; d++) {
                int xx = x + d;
                if (xx >= 0 && xx < width) {
                    sum += (double)image.counts[(size_t)y * width + xx] * kernel[d + radius];
                }
            }
            horizontal[(size_t)y * width + x] = (float)sum;
        }
    }
    std::vector<float> blurred((size_t)width * height, 0.0f);
    for (int y = 0; y < height; y++) {
        for (int x = 0; x < width; x++) {
            double sum = 0;
            for (int d = -radius; d <= radius; d++) {
                int yy = y + d;
                if (yy >= 0 && yy < height) {
                    sum += (double)horizontal[(size_t)yy * width + x] * kernel[d + radius];
                }
            }
            blurred[(size_t)y * width + x] = (float)sum;
        }
    }
    return blurred;
}

/// Single-pass intensity-weighted center of gravity on the raw accumulator.
static bool CenterOfGravity(const AccumulatedImage &image, int peakX, int peakY, int window,
                            double *centroidX, double *centroidY) {
    double sumX = 0, sumY = 0, sumWeight = 0;
    for (int dy = -window; dy <= window; dy++) {
        for (int dx = -window; dx <= window; dx++) {
            int xx = peakX + dx, yy = peakY + dy;
            if (xx < 0 || xx >= image.width || yy < 0 || yy >= image.height) continue;
            double weight = image.At(xx, yy);
            sumX += xx * weight;
            sumY += yy * weight;
            sumWeight += weight;
        }
    }
    if (sumWeight <= 0) {
        return false;
    }
    *centroidX = sumX / sumWeight;
    *centroidY = sumY / sumWeight;
    return true;
}

/**
 * Iterative background-gated center of gravity: recenter up to three times, each time counting
 * only pixels above 25% of the local peak, so halo and background pixels don't bias the centroid.
 */
static void BackgroundGatedCenterOfGravity(const AccumulatedImage &image, int peakX, int peakY,
                                           int window, double *centroidX, double *centroidY) {
    double currentX = peakX, currentY = peakY;
    int gateWindow = window + 1;
    for (int iteration = 0; iteration < 3; iteration++) {
        int centerX = (int)std::lround(currentX), centerY = (int)std::lround(currentY);
        double peak = 0;
        for (int dy = -gateWindow; dy <= gateWindow; dy++) {
            for (int dx = -gateWindow; dx <= gateWindow; dx++) {
                int xx = centerX + dx, yy = centerY + dy;
                if (xx < 0 || xx >= image.width || yy < 0 || yy >= image.height) continue;
                peak = std::max(peak, (double)image.At(xx, yy));
            }
        }
        double background = 0.25 * peak;
        double sumX = 0, sumY = 0, sumWeight = 0;
        for (int dy = -gateWindow; dy <= gateWindow; dy++) {
            for (int dx = -gateWindow; dx <= gateWindow; dx++) {
                int xx = centerX + dx, yy = centerY + dy;
                if (xx < 0 || xx >= image.width || yy < 0 || yy >= image.height) continue;
                double weight = (double)image.At(xx, yy) - background;
                if (weight <= 0) continue;
                sumX += xx * weight;
                sumY += yy * weight;
                sumWeight += weight;
            }
        }
        if (sumWeight <= 0) break;
        currentX = sumX / sumWeight;
        currentY = sumY / sumWeight;
    }
    *centroidX = currentX;
    *centroidY = currentY;
}

Stars DetectBrightCentroids(const Event *events, int numEvents, const Camera &camera,
                            const EventCentroidParams &params) {
    AccumulatedImage image = AccumulateEvents(events, numEvents, camera);
    std::vector<float> blurred = GaussianBlur(image, (double)params.blurSigma);

    float globalMax = 0;
    for (float value : blurred) {
        globalMax = std::max(globalMax, value);
    }
    Stars result;
    if (globalMax <= 0) {
        return result;
    }

    // Local maxima above the relative threshold, within a minSeparation window.
    struct Peak {
        float value;
        int x, y;
    };
    std::vector<Peak> peaks;
    const int width = image.width, height = image.height, window = params.minSeparation;
    for (int y = 0; y < height; y++) {
        for (int x = 0; x < width; x++) {
            float value = blurred[(size_t)y * width + x];
            if ((double)value < (double)params.relativeThreshold * (double)globalMax) continue;
            bool isMax = true;
            for (int dy = -window; dy <= window && isMax; dy++) {
                for (int dx = -window; dx <= window; dx++) {
                    int xx = x + dx, yy = y + dy;
                    if (xx < 0 || xx >= width || yy < 0 || yy >= height) continue;
                    if (blurred[(size_t)yy * width + xx] > value) {
                        isMax = false;
                        break;
                    }
                }
            }
            if (isMax) {
                peaks.push_back({value, x, y});
            }
        }
    }
    std::sort(peaks.begin(), peaks.end(), [](const Peak &a, const Peak &b) { return a.value > b.value; });

    for (const Peak &peak : peaks) {
        bool separated = true;
        for (const Star &star : result) {
            double dx = peak.x - (double)star.position.x;
            double dy = peak.y - (double)star.position.y;
            if (std::hypot(dx, dy) < params.minSeparation) {
                separated = false;
                break;
            }
        }
        if (!separated) continue;

        double centroidX, centroidY;
        if (params.backgroundGated) {
            BackgroundGatedCenterOfGravity(image, peak.x, peak.y,
                                           params.subpixelWindow, &centroidX, &centroidY);
        } else if (!CenterOfGravity(image, peak.x, peak.y, params.subpixelWindow, &centroidX, &centroidY)) {
            continue;
        }
        result.push_back(Star((decimal)centroidX, (decimal)centroidY, DECIMAL(1.0)));
        if ((int)result.size() >= params.maxCentroids) break;
    }
    return result;
}

}  // namespace lost
