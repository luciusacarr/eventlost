#include "initial-attitude.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

#include "attitude-estimators.hpp"
#include "star-id.hpp"

namespace lost {

// Internal geometry runs in double regardless of decimal mode, mirroring the validated tracker
// numerics (initialization is not in the hot loop; determinism across modes matters more).

/// Camera-frame unit ray through a pixel.
static Vec3 PixelToRay(double x, double y, const Camera &camera) {
    Vec3 ray = {DECIMAL(1.0),
                (decimal)(((double)camera.XCenter() - x) / (double)camera.FocalLength()),
                (decimal)(((double)camera.YCenter() - y) / (double)camera.FocalLength())};
    return ray.Normalize();
}

/// Orthonormal frame from two vectors (u along e1, v in the e1-e2 plane). Columns are e1,e2,e3.
static Mat3 Frame2(const Vec3 &u, const Vec3 &v) {
    Vec3 e1 = u.Normalize();
    Vec3 e2 = (v - e1 * (v * e1)).Normalize();
    Vec3 e3 = e1.CrossProduct(e2);
    return {e1.x, e2.x, e3.x, e1.y, e2.y, e3.y, e1.z, e2.z, e3.z};
}

/// Rotation R (world->camera) with R*b_i ~ a_i, from two correspondences (a = camera rays, b = world directions).
static Mat3 RotationFromTwoCorrespondences(const Vec3 &a1, const Vec3 &a2, const Vec3 &b1, const Vec3 &b2) {
    return Frame2(a1, a2) * Frame2(b1, b2).Transpose();
}

/// Number of detections within tolerance of some projected verification star.
static int CountInliers(const Mat3 &rotation, const Stars &detections,
                        const std::vector<Vec3> &verificationStars, const Camera &camera,
                        double tolerancePx) {
    int inliers = 0;
    double tolerance2 = tolerancePx * tolerancePx;
    for (const Star &detection : detections) {
        double best = 1e18;
        for (const Vec3 &spatial : verificationStars) {
            Vec3 inCamera = rotation * spatial;
            if ((double)inCamera.x <= 1e-6) continue;
            double focalFactor = (double)camera.FocalLength() / (double)inCamera.x;
            double px = -(double)inCamera.y * focalFactor + (double)camera.XCenter();
            double py = -(double)inCamera.z * focalFactor + (double)camera.YCenter();
            if (px < 0 || px >= camera.XResolution() || py < 0 || py >= camera.YResolution()) continue;
            double dx = px - (double)detection.position.x;
            double dy = py - (double)detection.position.y;
            double distance2 = dx * dx + dy * dy;
            if (distance2 < best) best = distance2;
        }
        if (best < tolerance2) inliers++;
    }
    return inliers;
}

/// The subset of \p events with timestamps in [windowStart, windowStart + seconds).
static int EventsWithinSeconds(const Event *events, int numEvents, decimal seconds) {
    if (numEvents == 0) return 0;
    int64_t limit = events[0].timestampUs + SToTimestampUs(seconds);
    int count = 0;
    while (count < numEvents && events[count].timestampUs < limit) count++;
    return count;
}

Vec3 SeedAngularVelocity(const Event *events, int numEvents, const Quaternion &attitude,
                         const Camera &camera, const SeedOmegaParams &params) {
    Vec3 zero = {DECIMAL(0.0), DECIMAL(0.0), DECIMAL(0.0)};
    if (numEvents < 10) return zero;

    // Two centroiding sub-windows at the start and end of the baseline.
    int64_t t0 = events[0].timestampUs;
    int64_t windowUs = SToTimestampUs(params.windowS);
    int64_t spanUs = SToTimestampUs(params.spanS);
    EventStream startWindow, endWindow;
    for (int i = 0; i < numEvents; i++) {
        int64_t t = events[i].timestampUs;
        if (t >= t0 && t < t0 + windowUs) startWindow.push_back(events[i]);
        if (t >= t0 + spanUs - windowUs && t < t0 + spanUs) endWindow.push_back(events[i]);
    }
    EventCentroidParams centroidParams;
    centroidParams.maxCentroids = params.maxCentroids;
    Stars startStars = DetectBrightCentroids(startWindow.data(), (int)startWindow.size(), camera, centroidParams);
    Stars endStars = DetectBrightCentroids(endWindow.data(), (int)endWindow.size(), camera, centroidParams);
    if (startStars.size() < 3 || endStars.size() < 3) return zero;
    double dt = (double)params.spanS - (double)params.windowS;  // center-to-center baseline (approx)

    // Numeric rotational-flow basis J(p) (2x3): pixel velocity per unit angular velocity.
    Mat3 rotationTranspose = QuaternionToDCM(attitude).Transpose();
    auto flowBasis = [&](const Star &star, double *J) {
        Vec3 ray = PixelToRay((double)star.position.x, (double)star.position.y, camera);
        Vec3 world = (rotationTranspose * ray).Normalize();
        Vec3 inCamera = attitude.Rotate(world);
        double focalFactor = (double)camera.FocalLength() / (double)inCamera.x;
        double baseX = -(double)inCamera.y * focalFactor + (double)camera.XCenter();
        double baseY = -(double)inCamera.z * focalFactor + (double)camera.YCenter();
        const double epsilon = 1e-4;
        for (int axis = 0; axis < 3; axis++) {
            double axisX = axis == 0 ? 1.0 : 0.0, axisY = axis == 1 ? 1.0 : 0.0, axisZ = axis == 2 ? 1.0 : 0.0;
            Quaternion delta((decimal)std::cos(epsilon / 2),
                             (decimal)(axisX * std::sin(epsilon / 2)),
                             (decimal)(axisY * std::sin(epsilon / 2)),
                             (decimal)(axisZ * std::sin(epsilon / 2)));
            Quaternion perturbed = attitude * delta;
            Vec3 perturbedCamera = perturbed.Rotate(world);
            double f = (double)camera.FocalLength() / (double)perturbedCamera.x;
            double px = -(double)perturbedCamera.y * f + (double)camera.XCenter();
            double py = -(double)perturbedCamera.z * f + (double)camera.YCenter();
            J[0 * 3 + axis] = (px - baseX) / epsilon;
            J[1 * 3 + axis] = (py - baseY) / epsilon;
        }
    };

    // One-directional nearest matching (each start star takes its closest end star within
    // maxMatchPx; mismatches are caught by the residual gate below), accumulating the 3x3
    // normal equations N * omega = rhs.
    auto nearestEndStar = [&](const Star &star) {
        int best = -1;
        double bestDistance = (double)params.maxMatchPx * (double)params.maxMatchPx;
        for (size_t j = 0; j < endStars.size(); j++) {
            double dx = (double)star.position.x - (double)endStars[j].position.x;
            double dy = (double)star.position.y - (double)endStars[j].position.y;
            double distance = dx * dx + dy * dy;
            if (distance < bestDistance) {
                bestDistance = distance;
                best = (int)j;
            }
        }
        return best;
    };

    double N[9] = {0}, rhs[3] = {0};
    int used = 0;
    for (const Star &star : startStars) {
        int match = nearestEndStar(star);
        if (match < 0) continue;
        double J[6];
        flowBasis(star, J);
        double vx = ((double)endStars[match].position.x - (double)star.position.x) / dt;
        double vy = ((double)endStars[match].position.y - (double)star.position.y) / dt;
        for (int r = 0; r < 3; r++) {
            for (int c = 0; c < 3; c++) {
                N[r * 3 + c] += J[0 * 3 + r] * J[0 * 3 + c] + J[1 * 3 + r] * J[1 * 3 + c];
            }
            rhs[r] += J[0 * 3 + r] * vx + J[1 * 3 + r] * vy;
        }
        used++;
    }
    if (used < 5) return zero;
    Mat3 normalMatrix = {(decimal)N[0], (decimal)N[1], (decimal)N[2],
                         (decimal)N[3], (decimal)N[4], (decimal)N[5],
                         (decimal)N[6], (decimal)N[7], (decimal)N[8]};
    if (std::fabs((double)normalMatrix.Det()) < 1e-9) return zero;
    Mat3 inverse = normalMatrix.Inverse();
    Vec3 omega = {inverse.At(0, 0) * (decimal)rhs[0] + inverse.At(0, 1) * (decimal)rhs[1] + inverse.At(0, 2) * (decimal)rhs[2],
                  inverse.At(1, 0) * (decimal)rhs[0] + inverse.At(1, 1) * (decimal)rhs[1] + inverse.At(1, 2) * (decimal)rhs[2],
                  inverse.At(2, 0) * (decimal)rhs[0] + inverse.At(2, 1) * (decimal)rhs[1] + inverse.At(2, 2) * (decimal)rhs[2]};

    // Residual gate: refuse omega if the flow fit is poor.
    double residualSum = 0;
    int residualCount = 0;
    for (const Star &star : startStars) {
        int match = nearestEndStar(star);
        if (match < 0) continue;
        double J[6];
        flowBasis(star, J);
        double vx = ((double)endStars[match].position.x - (double)star.position.x) / dt;
        double vy = ((double)endStars[match].position.y - (double)star.position.y) / dt;
        double predictedX = J[0] * (double)omega.x + J[1] * (double)omega.y + J[2] * (double)omega.z;
        double predictedY = J[3] * (double)omega.x + J[4] * (double)omega.y + J[5] * (double)omega.z;
        residualSum += (predictedX - vx) * (predictedX - vx) + (predictedY - vy) * (predictedY - vy);
        residualCount++;
    }
    double rms = std::sqrt(residualSum / std::max(1, residualCount));
    if (rms > (double)params.maxRmsPxPerS) return zero;
    return omega;
}

InitialAttitude KVectorInitialAttitudeAlgorithm::Go(const EventInput &input, int beginIndex, int endIndex,
                                                    const Catalog &catalog, const unsigned char *database) const {
    InitialAttitude result;
    const Camera &camera = input.InputCamera();
    const Event *window = input.Events().data() + beginIndex;
    int windowLength = endIndex - beginIndex;
    if (database == NULL || windowLength <= 0) return result;

    int detectCount = EventsWithinSeconds(window, windowLength, detectWindowS);
    Stars stars = DetectBrightCentroids(window, detectCount, camera, centroidParams);
    if ((int)stars.size() < 4) return result;

    PyramidStarIdAlgorithm pyramid(tolerance, numFalseStars, maxMismatchProbability, cutoff);
    StarIdentifiers identifiers = pyramid.Go(database, stars, catalog, camera);
    if ((int)identifiers.size() < minIdentifiedStars) return result;

    QuestAlgorithm quest;
    Attitude attitude = quest.Go(camera, stars, catalog, identifiers);
    if (!attitude.IsKnown()) return result;

    result.attitude = attitude.GetQuaternion();
    result.numIdentifiedStars = (int)identifiers.size();
    result.valid = true;
    result.angularVelocity = SeedAngularVelocity(window, windowLength, result.attitude, camera, seedParams);
    return result;
}

InitialAttitude ChordInitialAttitudeAlgorithm::Go(const EventInput &input, int beginIndex, int endIndex,
                                                  const Catalog &catalog, const unsigned char *) const {
    InitialAttitude result;
    const Camera &camera = input.InputCamera();
    const Event *window = input.Events().data() + beginIndex;
    int windowLength = endIndex - beginIndex;
    if (windowLength <= 0) return result;

    int detectCount = EventsWithinSeconds(window, windowLength, detectWindowS);
    Stars detections = DetectBrightCentroids(window, detectCount, camera, centroidParams);
    if (detections.size() < 4) return result;

    // Brightest-first star direction subsets for hypotheses and verification.
    Catalog sorted = catalog;
    std::sort(sorted.begin(), sorted.end(),
              [](const CatalogStar &a, const CatalogStar &b) { return a.magnitude < b.magnitude; });
    std::vector<Vec3> hypothesisStars, verificationStars;
    for (int i = 0; i < (int)sorted.size() && i < numHypothesisStars; i++) hypothesisStars.push_back(sorted[i].spatial);
    for (int i = 0; i < (int)sorted.size() && i < numVerificationStars; i++) verificationStars.push_back(sorted[i].spatial);

    std::vector<Vec3> rays;
    for (const Star &detection : detections) {
        rays.push_back(PixelToRay((double)detection.position.x, (double)detection.position.y, camera));
    }
    int needGood = std::max(6, (int)detections.size() / 2);
    Mat3 bestRotation = kIdentityMat3;
    int bestInliers = 0;

    // Try several anchor detections (not just the brightest) so a single noisy blob can't sink the
    // solve; for each anchor pair (A,B) match the angular separation against catalog pairs.
    int numAnchors = std::min(4, (int)rays.size());
    bool goodEnough = false;
    for (int ai = 0; ai < numAnchors && !goodEnough; ai++) {
        const Vec3 &a = rays[ai];
        for (int bi = 0; bi < std::min(numBrightAnchors, (int)rays.size()) && !goodEnough; bi++) {
            if (bi == ai) continue;
            const Vec3 &b = rays[bi];
            double chord = (double)(a - b).Magnitude();  // = 2 sin(theta/2), pose-invariant
            for (size_t i = 0; i < hypothesisStars.size(); i++) {
                for (size_t j = 0; j < hypothesisStars.size(); j++) {
                    if (i == j) continue;
                    if (std::fabs((double)(hypothesisStars[i] - hypothesisStars[j]).Magnitude() - chord) >
                        (double)chordTolerance) continue;
                    Mat3 rotation = RotationFromTwoCorrespondences(a, b, hypothesisStars[i], hypothesisStars[j]);
                    int inliers = CountInliers(rotation, detections, verificationStars, camera,
                                               (double)inlierTolerancePx);
                    if (inliers > bestInliers) {
                        bestInliers = inliers;
                        bestRotation = rotation;
                    }
                }
            }
            goodEnough = bestInliers >= needGood;  // good enough; stop early
        }
    }
    if (bestInliers == 0) return result;
    result.attitude = DCMToQuaternion(bestRotation);
    result.numIdentifiedStars = bestInliers;
    result.valid = true;
    result.angularVelocity = SeedAngularVelocity(window, windowLength, result.attitude, camera, seedParams);
    return result;
}

InitialAttitude GroundTruthInitialAttitudeAlgorithm::Go(const EventInput &input, int, int,
                                                        const Catalog &, const unsigned char *) const {
    InitialAttitude result;
    const TimedAttitude *provided = input.ProvidedInitialAttitude();
    if (provided == NULL) return result;
    result.attitude = provided->attitude;
    if (input.ProvidedInitialAngularVelocity() != NULL) {
        result.angularVelocity = *input.ProvidedInitialAngularVelocity();
    }
    result.valid = true;
    return result;
}

}  // namespace lost
