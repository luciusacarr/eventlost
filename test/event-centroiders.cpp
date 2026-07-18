#include <cmath>
#include <vector>

#include <catch.hpp>

#include "camera.hpp"
#include "event-centroiders.hpp"
#include "event-types.hpp"
#include "star-utils.hpp"

using namespace lost;  // NOLINT

/**
 * Deterministically add a Gaussian star blob to an event stream: each pixel near the center gets
 * round(amplitude * exp(-r^2 / 2 sigma^2)) events. Sub-pixel centers shift the weights, so the
 * center of gravity should recover them.
 */
static void AddBlob(EventStream *events, double centerX, double centerY, double sigma, double amplitude) {
    int x0 = (int)centerX, y0 = (int)centerY;
    for (int dy = -6; dy <= 6; dy++) {
        for (int dx = -6; dx <= 6; dx++) {
            double xx = x0 + dx, yy = y0 + dy;
            double r2 = (xx - centerX) * (xx - centerX) + (yy - centerY) * (yy - centerY);
            int count = (int)std::lround(amplitude * std::exp(-r2 / (2 * sigma * sigma)));
            for (int i = 0; i < count; i++) {
                events->push_back(Event(0, (uint16_t)xx, (uint16_t)yy));
            }
        }
    }
}

TEST_CASE("Event centroiding recovers sub-pixel blob centers", "[event-centroiders]") {
    Camera camera(DECIMAL(1000.0), 320, 240);
    EventStream events;
    AddBlob(&events, 100.4, 50.7, 1.8, 60);
    AddBlob(&events, 200.5, 150.25, 1.8, 45);
    AddBlob(&events, 60.0, 200.0, 1.8, 30);

    EventCentroidParams params;
    Stars stars = DetectBrightCentroids(events.data(), (int)events.size(), camera, params);
    REQUIRE(stars.size() == 3);

    // Brightest first.
    CHECK(stars[0].position.x == Approx(100.4).margin(0.3));
    CHECK(stars[0].position.y == Approx(50.7).margin(0.3));
    CHECK(stars[1].position.x == Approx(200.5).margin(0.3));
    CHECK(stars[1].position.y == Approx(150.25).margin(0.3));
    CHECK(stars[2].position.x == Approx(60.0).margin(0.3));
    CHECK(stars[2].position.y == Approx(200.0).margin(0.3));
}

TEST_CASE("Event centroiding suppresses close peaks and dim peaks", "[event-centroiders]") {
    Camera camera(DECIMAL(1000.0), 320, 240);
    EventStream events;
    AddBlob(&events, 100.0, 100.0, 1.8, 60);
    AddBlob(&events, 106.0, 100.0, 1.8, 40);   // closer than minSeparation=12 to the first
    AddBlob(&events, 200.0, 60.0, 1.8, 1);     // far below 6% of the global max

    EventCentroidParams params;
    Stars stars = DetectBrightCentroids(events.data(), (int)events.size(), camera, params);
    // The two close peaks merge into the brighter one; the dim blob is ignored.
    REQUIRE(stars.size() == 1);
    CHECK(stars[0].position.x == Approx(102.0).margin(3.0));  // pulled slightly toward the neighbor
    CHECK(stars[0].position.y == Approx(100.0).margin(0.5));
}

TEST_CASE("Event centroiding respects maxCentroids", "[event-centroiders]") {
    Camera camera(DECIMAL(1000.0), 320, 240);
    EventStream events;
    for (int i = 0; i < 8; i++) {
        AddBlob(&events, 40.0 + 30.0 * i, 120.0, 1.8, 50 - 2 * i);
    }
    EventCentroidParams params;
    params.maxCentroids = 5;
    Stars stars = DetectBrightCentroids(events.data(), (int)events.size(), camera, params);
    REQUIRE(stars.size() == 5);
    // The five brightest are the five leftmost.
    for (int i = 0; i < 5; i++) {
        CHECK(stars[i].position.x == Approx(40.0 + 30.0 * i).margin(0.5));
    }
}

TEST_CASE("Background-gated centroiding also recovers centers", "[event-centroiders]") {
    Camera camera(DECIMAL(1000.0), 320, 240);
    EventStream events;
    AddBlob(&events, 100.4, 50.7, 1.8, 60);

    EventCentroidParams params;
    params.backgroundGated = true;
    Stars stars = DetectBrightCentroids(events.data(), (int)events.size(), camera, params);
    REQUIRE(stars.size() == 1);
    CHECK(stars[0].position.x == Approx(100.4).margin(0.3));
    CHECK(stars[0].position.y == Approx(50.7).margin(0.3));
}

TEST_CASE("Empty event window yields no centroids", "[event-centroiders]") {
    Camera camera(DECIMAL(1000.0), 320, 240);
    EventCentroidParams params;
    Stars stars = DetectBrightCentroids(NULL, 0, camera, params);
    CHECK(stars.empty());
}
