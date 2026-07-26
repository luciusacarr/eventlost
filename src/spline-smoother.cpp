#include "spline-smoother.hpp"

#include <math.h>

#include <algorithm>
#include <chrono>
#include <iostream>
#include <vector>

namespace lost {

int SmootherConfig::NumControls() const {
    if (!(knotS > 0.0) || !(windowS >= 0.0)) return 0;  // also catches NaN
    return (int)std::ceil(windowS / knotS) + 4;
}

bool SmootherConfig::IsValid() const {
    int numControls = NumControls();
    return numControls >= 4 && numControls <= kMaxSplineControls && outputDtS > 0.0 &&
           lagS >= 0.0 && lagS <= windowS;
}

Quaternion QuaternionSlerp(Quaternion a, Quaternion b, decimal u) {
    decimal dot = a.real * b.real + a.i * b.i + a.j * b.j + a.k * b.k;
    if (dot < DECIMAL(0.0)) {
        b = Quaternion(-b.real, -b.i, -b.j, -b.k);
        dot = -dot;
    }
    if (dot > DECIMAL(0.9995)) {
        return NormalizedQuaternion(Quaternion(a.real + u * (b.real - a.real), a.i + u * (b.i - a.i),
                                               a.j + u * (b.j - a.j), a.k + u * (b.k - a.k)));
    }
    decimal theta = DECIMAL_ACOS(dot), s = DECIMAL_SIN(theta);
    decimal wa = DECIMAL_SIN((DECIMAL(1.0) - u) * theta) / s, wb = DECIMAL_SIN(u * theta) / s;
    return NormalizedQuaternion(Quaternion(wa * a.real + wb * b.real, wa * a.i + wb * b.i,
                                           wa * a.j + wb * b.j, wa * a.k + wb * b.k));
}

Quaternion InterpolateTrajectory(const std::vector<TimedAttitude> &trajectory, int64_t timestampUs) {
    if (trajectory.empty()) return Quaternion(DECIMAL(1.0), DECIMAL(0.0), DECIMAL(0.0), DECIMAL(0.0));
    if (timestampUs <= trajectory.front().timestampUs) return trajectory.front().attitude;
    if (timestampUs >= trajectory.back().timestampUs) return trajectory.back().attitude;
    int lo = 0, hi = (int)trajectory.size() - 1;
    while (hi - lo > 1) {
        int m = (lo + hi) / 2;
        if (trajectory[m].timestampUs <= timestampUs) lo = m;
        else hi = m;
    }
    decimal u = (decimal)(timestampUs - trajectory[lo].timestampUs) /
                (decimal)(trajectory[hi].timestampUs - trajectory[lo].timestampUs);
    return QuaternionSlerp(trajectory[lo].attitude, trajectory[hi].attitude, u);
}

decimal Debias::BMag(decimal magnitude) const {
    decimal x = magnitude - DECIMAL(2.5);
    if (x < DECIMAL(0.0)) x = DECIMAL(0.0);
    int i = (int)x;
    if (i >= kNumBins - 1) return b[kNumBins - 1];
    decimal f = x - i;
    return b[i] * (DECIMAL(1.0) - f) + b[i + 1] * f;
}

decimal Debias::ZShift(decimal magnitude, decimal pxPerSecond) const {
    if (!calibrated || pxPerSecond < velocityFloor) return DECIMAL(0.0);
    decimal z = BMag(magnitude) * pxPerSecond;
    if (z > maxShiftPx) z = maxShiftPx;
    if (z < -maxShiftPx) z = -maxShiftPx;
    return z;
}

/// Pinhole projection (same convention as the spline fit); false if behind the sensor.
static bool ProjectStar(const Quaternion &q, const Vec3 &star, const Camera &camera,
                        decimal *px, decimal *py) {
    Vec3 inCamera = q.Rotate(star);
    if (inCamera.x <= DECIMAL(1e-9)) return false;
    decimal f = camera.FocalLength() / inCamera.x;
    *px = -inCamera.y * f + camera.XCenter();
    *py = -inCamera.z * f + camera.YCenter();
    return true;
}

Debias CalibrateDebias(const std::vector<AcceptedEvent> &accepted,
                       const std::vector<TimedAttitude> &trace, const Camera &camera,
                       int64_t trainUntilUs, decimal velocityFloor) {
    Debias result;
    result.velocityFloor = velocityFloor;
    std::vector<std::vector<decimal>> samples(Debias::kNumBins);
    for (const AcceptedEvent &e : accepted) {
        if (e.timestampUs >= trainUntilUs) break;
        Quaternion q1 = InterpolateTrajectory(trace, e.timestampUs);
        Quaternion q2 = InterpolateTrajectory(trace, e.timestampUs + 20000);
        decimal p1x, p1y, p2x, p2y;
        if (!ProjectStar(q1, e.catalogSpatial, camera, &p1x, &p1y) ||
            !ProjectStar(q2, e.catalogSpatial, camera, &p2x, &p2y)) continue;
        decimal fx = p2x - p1x, fy = p2y - p1y;
        decimal fn = DECIMAL_SQRT(fx * fx + fy * fy), v = fn / DECIMAL(0.02);
        if (v < velocityFloor || fn < DECIMAL(1e-9)) continue;
        decimal along = ((e.position.x - p1x) * fx + (e.position.y - p1y) * fy) / fn;
        int bin = (int)(e.magnitude - DECIMAL(2.0));
        if (bin >= 0 && bin < Debias::kNumBins) samples[bin].push_back(along / v);
    }
    for (int i = 0; i < Debias::kNumBins; i++) {
        if (samples[i].size() >= 30) {
            std::sort(samples[i].begin(), samples[i].end());
            result.b[i] = samples[i][samples[i].size() / 2];
        }
    }
    result.calibrated = true;
    return result;
}

std::vector<TimedAttitude> SmoothOnline(const std::vector<AcceptedEvent> &accepted,
                                        const std::vector<TimedAttitude> &trace,
                                        const Camera &camera, int64_t startUs, int64_t endUs,
                                        const SmootherConfig &config, SplineFitParams fitParams,
                                        SmootherStats *stats,
                                        const std::vector<int64_t> &resetsUs,
                                        const Debias *debias) {
    std::vector<TimedAttitude> out;
    if (!config.IsValid()) {
        std::cerr << "Smoother disabled: window " << config.windowS << " s / knot " << config.knotS
                  << " s needs " << config.NumControls() << " spline controls, but the fit supports "
                  << kMaxSplineControls << " (and requires lag in [0, window], output-dt > 0)."
                  << std::endl;
        return out;
    }

    // The window arithmetic runs in seconds, exactly like the validated driver; events are
    // converted once here. Time is double regardless of the decimal mode (see SplineEvent).
    std::vector<SplineEvent> events;
    events.reserve(accepted.size());
    for (const AcceptedEvent &e : accepted) {
        events.push_back(SplineEvent(TimestampUsToSeconds(e.timestampUs), e.position.x, e.position.y,
                                     e.catalogSpatial, e.magnitude));
    }
    std::vector<double> resets;
    for (int64_t t : resetsUs) resets.push_back(TimestampUsToSeconds(t));
    double seg0 = TimestampUsToSeconds(startUs), seg1 = TimestampUsToSeconds(endUs);

    const int N = config.NumControls();
    Quaternion previousControls[kMaxSplineControls];
    double previousT0 = 0.0;
    bool havePrevious = false;
    long totalIterations = 0;
    int numWindows = 0;
    double fitMs = 0;
    long totalEvents = 0;
    size_t lo = 0, hi = 0;                       // moving event-window pointers (events sorted by t)
    size_t resetIndex = 0;
    double lastReset = -1e18;          // reacq resets: never smooth across a jump

    for (double wend = seg0 + config.windowS; wend <= seg1; wend += config.outputDtS) {
        double w0 = wend - config.windowS, t0 = w0 - config.knotS;
        while (resetIndex < resets.size() && resets[resetIndex] <= wend) {
            lastReset = resets[resetIndex];
            resetIndex++;
            havePrevious = false;
        }
        if (lastReset > w0) {                    // window starts at the reset
            w0 = lastReset;
            t0 = w0 - config.knotS;
            havePrevious = false;
        }
        while (lo < events.size() && events[lo].t < w0) lo++;
        while (hi < events.size() && events[hi].t <= wend) hi++;
        if ((int)(hi - lo) < 40) continue;
        std::vector<SplineEvent> windowEvents;
        int stride = std::max(1, (int)(hi - lo) / config.maxEventsPerWindow);
        for (size_t i = lo; i < hi; i += stride) windowEvents.push_back(events[i]);
        totalEvents += (long)windowEvents.size();
        if (debias != NULL && debias->calibrated) {  // velocity-scaled magnitude debias (along flow)
            for (SplineEvent &e : windowEvents) {
                int64_t tUs = SecondsToTimestampUs(e.t);
                Quaternion q1 = InterpolateTrajectory(trace, tUs);
                Quaternion q2 = InterpolateTrajectory(trace, tUs + 20000);
                decimal p1x, p1y, p2x, p2y;
                if (ProjectStar(q1, e.star, camera, &p1x, &p1y) &&
                    ProjectStar(q2, e.star, camera, &p2x, &p2y)) {
                    decimal fx = p2x - p1x, fy = p2y - p1y, fn = DECIMAL_SQRT(fx * fx + fy * fy);
                    if (fn > DECIMAL(1e-9)) {
                        decimal z = debias->ZShift(e.magnitude, fn / DECIMAL(0.02));
                        e.px -= z * fx / fn;
                        e.py -= z * fy / fn;
                    }
                }
            }
        }

        Quaternion controls[kMaxSplineControls];
        if (!havePrevious) {
            for (int k = 0; k < N; k++) {
                controls[k] = InterpolateTrajectory(trace, SecondsToTimestampUs(t0 + k * config.knotS));
            }
            fitParams.iterations = 8;
        } else {
            double previousValidMax = previousT0 + (N - 3) * config.knotS;
            for (int k = 0; k < N; k++) {
                double tk = t0 + k * config.knotS;
                if (tk <= previousValidMax) {
                    controls[k] = So3SplineQuery(previousControls, N, previousT0, config.knotS, tk);
                } else {
                    // Leading-edge knots: constant-omega extrapolation (causal).
                    Vec3 d = So3Log(controls[k - 2].Conjugate() * controls[k - 1]);
                    controls[k] = NormalizedQuaternion(controls[k - 1] * So3Exp(d));
                }
            }
            fitParams.iterations = 2;
        }
        auto fitStart = std::chrono::high_resolution_clock::now();
        int iterations = FitSo3Spline(windowEvents, controls, N, t0, config.knotS, camera, fitParams);
        auto fitEnd = std::chrono::high_resolution_clock::now();
        fitMs += std::chrono::duration<double, std::milli>(fitEnd - fitStart).count();
        totalIterations += iterations;
        numWindows++;
        for (int k = 0; k < N; k++) previousControls[k] = controls[k];
        previousT0 = t0;
        havePrevious = true;
        double emitT = wend - config.lagS;
        out.push_back(TimedAttitude(SecondsToTimestampUs(emitT),
                                    So3SplineQuery(controls, N, t0, config.knotS, emitT)));
    }
    if (stats != NULL && numWindows > 0) {
        stats->numWindows = numWindows;
        stats->avgIterations = (double)totalIterations / numWindows;
        stats->avgFitMs = fitMs / numWindows;
        stats->refitsPerSecond = 1000.0 * numWindows / fitMs;
        stats->avgEventsPerWindow = (double)totalEvents / numWindows;
    }
    return out;
}

}  // namespace lost
