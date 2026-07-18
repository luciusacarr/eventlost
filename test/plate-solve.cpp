#include <random>
#include <vector>

#include <catch.hpp>

#include "attitude-estimators.hpp"
#include "attitude-utils.hpp"
#include "camera.hpp"
#include "database-build.hpp"
#include "databases.hpp"
#include "star-id.hpp"
#include "star-utils.hpp"

using namespace lost;  // NOLINT

/// Same deterministic sphere-uniform catalog generator as test/kvector.cpp.
static Catalog PlateSolveCatalog(int numStars, uint32_t seed) {
    std::mt19937 rng(seed);
    Catalog catalog;
    catalog.reserve(numStars);
    for (int i = 0; i < numStars; i++) {
        double u = rng() / 4294967296.0;
        double v = rng() / 4294967296.0;
        catalog.push_back(CatalogStar((decimal)(2.0 * M_PI * u), (decimal)std::asin(2.0 * v - 1.0), 300, i));
    }
    return catalog;
}

TEST_CASE("Pyramid + QUEST plate solve on a synthetic field", "[plate-solve]") {
    Catalog catalog = PlateSolveCatalog(2500, 0x50F4);

    // Build the multi-database exactly the way the database subcommand does.
    DatabaseOptions databaseOptions;
    databaseOptions.kvector = true;
    std::vector<unsigned char> database = BuildMultiDatabaseBuffer(catalog, databaseOptions);

    // ~25 degree horizontal FOV camera looking at a known attitude.
    Camera camera(DECIMAL(2310.0), 1024, 1024);
    Quaternion expected = SphericalToQuaternion(DegToRad(DECIMAL(30.0)), DegToRad(DECIMAL(20.0)), DECIMAL(0.0));

    // Project every catalog star that lands on the sensor, with perfect centroids.
    Stars stars;
    std::vector<int> catalogIndexOfStar;
    for (int i = 0; i < (int)catalog.size(); i++) {
        Vec3 inCameraFrame = expected.Rotate(catalog[i].spatial);
        if (inCameraFrame.x <= 0) {
            continue;
        }
        Vec2 position = camera.SpatialToCamera(inCameraFrame);
        if (camera.InSensor(position)) {
            stars.push_back(Star(position.x, position.y, DECIMAL(1.0)));
            catalogIndexOfStar.push_back(i);
        }
    }
    REQUIRE(stars.size() >= 10);

    // Same pyramid parameters the tracker's lost-in-space solver uses.
    PyramidStarIdAlgorithm pyramid(DegToRad(DECIMAL(0.03)), 100, DECIMAL(0.01), 1000);
    StarIdentifiers identifiers = pyramid.Go(database.data(), stars, catalog, camera);
    REQUIRE((int)identifiers.size() >= 6);
    for (const StarIdentifier &identifier : identifiers) {
        CHECK(identifier.catalogIndex == catalogIndexOfStar[identifier.starIndex]);
    }

    QuestAlgorithm quest;
    Attitude attitude = quest.Go(camera, stars, catalog, identifiers);
    REQUIRE(attitude.IsKnown());
    Quaternion solved = attitude.GetQuaternion();
    // Angular error between solved and expected attitude, in arcseconds.
    Quaternion error = solved.Conjugate() * expected;
    decimal errorArcsec = RadToDeg(error.Angle()) * DECIMAL(3600.0);
    if (errorArcsec > DECIMAL(648000.0)) {                     // 180 degrees
        errorArcsec = DECIMAL(1296000.0) - errorArcsec;        // q and -q are the same rotation
    }
    // Float mode carries a much higher attitude noise floor through projection + QUEST.
#ifdef LOST_FLOAT_MODE
    CHECK(errorArcsec < DECIMAL(300.0));
#else
    CHECK(errorArcsec < DECIMAL(10.0));
#endif
}
