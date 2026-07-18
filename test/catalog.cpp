#include <sstream>
#include <string>

#include <catch.hpp>

#include "attitude-utils.hpp"
#include "catalog.hpp"
#include "event-types.hpp"
#include "star-utils.hpp"

using namespace lost;  // NOLINT

TEST_CASE("Tycho color catalog parsing", "[catalog]") {
    std::stringstream stream(
        "101.287083|-16.716111|1|T|-1.46\n"
        "95.987917|-52.695833|2|T|0.00\n"
        "213.915417|+19.182500|3|T|0.00\n");
    Catalog catalog = ReadTychoColorCatalog(stream);
    REQUIRE(catalog.size() == 3);

    SECTION("magnitude is stored times 100") {
        CHECK(catalog[0].magnitude == -146);
        CHECK(catalog[1].magnitude == 0);
    }

    SECTION("names are preserved") {
        CHECK(catalog[0].name == 1);
        CHECK(catalog[2].name == 3);
    }

    SECTION("spatial vectors are unit and match spherical coordinates") {
        for (const CatalogStar &star : catalog) {
            CHECK(star.spatial.Magnitude() == Approx(1.0));
        }
        Vec3 expected = SphericalToSpatial(DegToRad(DECIMAL(101.287083)), DegToRad(DECIMAL(-16.716111)));
        CHECK(catalog[0].spatial.x == Approx(expected.x));
        CHECK(catalog[0].spatial.y == Approx(expected.y));
        CHECK(catalog[0].spatial.z == Approx(expected.z));
    }
}

TEST_CASE("Tycho color catalog parsing skips malformed lines", "[catalog]") {
    std::stringstream stream(
        "# comment line\n"
        "101.287083|-16.716111|1|T|-1.46\n"
        "garbage\n"
        "\n"
        "95.987917|-52.695833|2|T|3.21\n");
    Catalog catalog = ReadTychoColorCatalog(stream);
    REQUIRE(catalog.size() == 2);
    CHECK(catalog[0].name == 1);
    CHECK(catalog[1].magnitude == 321);
}

TEST_CASE("Parsed catalog narrows with NarrowCatalog", "[catalog]") {
    std::stringstream stream(
        "10.0|10.0|1|T|1.00\n"
        "20.0|20.0|2|T|2.00\n"
        "30.0|30.0|3|T|6.50\n");
    Catalog catalog = ReadTychoColorCatalog(stream);
    Catalog narrowed = NarrowCatalog(catalog, 300, 10000, DECIMAL(0.0));
    REQUIRE(narrowed.size() == 2);
    CHECK(narrowed[0].name == 1);
    CHECK(narrowed[1].name == 2);
}

TEST_CASE("Missing catalog file yields empty catalog", "[catalog]") {
    Catalog catalog = ReadTychoColorCatalog(std::string("this-file-does-not-exist.tsv"));
    CHECK(catalog.empty());
}

TEST_CASE("Timestamp conversion helpers", "[event-types]") {
    CHECK(TimestampUsToS(1500000) == Approx(1.5));
    CHECK(SToTimestampUs(DECIMAL(1.5)) == 1500000);
    CHECK(SToTimestampUs(DECIMAL(-0.25)) == -250000);
    CHECK(TimestampUsToS(0) == DECIMAL(0.0));
}
