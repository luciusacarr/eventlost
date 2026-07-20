/**
 * EVENT LOST starting point
 *
 * Reads in CLI arguments/flags and starts the appropriate pipelines.
 *
 * CLI structure adapted from UWCubeSat/lost (commit 2d94a69f) src/main.cpp.
 */

#include <getopt.h>

#include <bitset>
#include <chrono>
#include <cstdio>
#include <iostream>
#include <memory>
#include <string>
#include <typeinfo>
#include <utility>
#include <vector>

#include "catalog.hpp"
#include "database-build.hpp"
#include "databases.hpp"
#include "decimal.hpp"
#include "event-centroiders.hpp"
#include "event-io.hpp"
#include "event-pipeline.hpp"
#include "event-types.hpp"
#include "initial-attitude.hpp"
#include "man-database.h"
#include "track-output.hpp"
#include "man-track.h"
#include "output-stream.hpp"
#include "star-utils.hpp"

namespace lost {

/// Create a database and write it to a file based on the command line options in \p values
static void DatabaseBuild(const DatabaseOptions &values) {
    Catalog catalog = ReadTychoColorCatalog(values.catalogPath);
    if (catalog.empty()) {
        exit(1);
    }
    Catalog narrowedCatalog = NarrowCatalog(catalog, (int)(values.minMag * 100), values.maxStars,
                                            DegToRad(values.minSeparation));
    std::cerr << "Narrowed catalog has " << narrowedCatalog.size() << " stars." << std::endl;

    std::vector<unsigned char> buffer = BuildMultiDatabaseBuffer(narrowedCatalog, values);

    uint32_t dbFlags = 0;
    dbFlags |= typeid(decimal) == typeid(float) ? MULTI_DB_FLOAT_FLAG : 0;
    std::cerr << "Generated database with " << buffer.size() << " bytes" << std::endl;
    std::cerr << "Database flagged with " << std::bitset<8 * sizeof(dbFlags)>(dbFlags) << std::endl;

    UserSpecifiedOutputStream pos = UserSpecifiedOutputStream(values.outputPath, true);
    pos.Stream().write((char *)buffer.data(), buffer.size());
}

/**
 * Handle optional CLI arguments
 * https://stackoverflow.com/a/69177115
 */
#define LOST_OPTIONAL_OPTARG()                                   \
    ((optarg == NULL && optind < argc && argv[optind][0] != '-') \
     ? (bool) (optarg = argv[optind++])                          \
     : (optarg != NULL))

/// Print a short human-readable description of an event recording to stdout.
static void PrintEventInputSummary(const EventInput &input) {
    const Camera &camera = input.InputCamera();
    const EventStream &events = input.Events();
    std::cout << "camera_resolution " << camera.XResolution() << "x" << camera.YResolution() << std::endl
              << "camera_focal_length_px " << camera.FocalLength() << std::endl
              << "num_events " << events.size() << std::endl;
    if (!events.empty()) {
        std::cout << "duration_s "
                  << TimestampUsToS(events.back().timestampUs - events.front().timestampUs) << std::endl;
    }
    const std::vector<TimedAttitude> *trajectory = input.ExpectedTrajectory();
    std::cout << "num_expected_trajectory_samples " << (trajectory == NULL ? 0 : trajectory->size()) << std::endl;
}

/**
 * Run the tracking pipeline based on the given (for now, hand-parsed) inputs.
 * This moves behind a TrackOptions X-macro table like DatabaseBuild once the option table lands.
 */
static int TrackRun(const std::string &eventsPath, const std::string &catalogPath) {
    std::unique_ptr<EventInput> input = OpenEventInput(eventsPath);
    if (input == NULL) {
        return 1;
    }
    PrintEventInputSummary(*input);

    Catalog catalog = ReadTychoColorCatalog(catalogPath);
    if (catalog.empty()) {
        return 1;
    }
    Catalog narrowed = NarrowCatalog(catalog, 700, 12000, DegToRad(DECIMAL(0.1)));
    DatabaseOptions databaseOptions;
    databaseOptions.kvector = true;
    std::vector<unsigned char> database = BuildMultiDatabaseBuffer(narrowed, databaseOptions);
    std::cerr << "In-memory database: " << narrowed.size() << " stars, "
              << database.size() << " bytes" << std::endl;

    TrackPipelineOptions options;
    EventPipeline pipeline(options, catalog, narrowed, std::move(database));

    auto wallStart = std::chrono::high_resolution_clock::now();
    EventPipelineOutput output = pipeline.Go(*input);
    auto wallEnd = std::chrono::high_resolution_clock::now();
    double wallSeconds = std::chrono::duration<double>(wallEnd - wallStart).count();

    if (!output.valid) {
        std::cerr << "Lost-in-space initialization failed." << std::endl;
        return 1;
    }
    printf("initial_attitude %.17g %.17g %.17g %.17g\n",
           (double)output.initial.attitude.real, (double)output.initial.attitude.i,
           (double)output.initial.attitude.j, (double)output.initial.attitude.k);
    printf("initial_omega %.17g %.17g %.17g\n",
           (double)output.initial.angularVelocity.x, (double)output.initial.angularVelocity.y,
           (double)output.initial.angularVelocity.z);

    TrackComparison comparison;
    if (input->ExpectedTrajectory() != NULL) {
        comparison = CompareTrackOutput(output, *input->ExpectedTrajectory());
    }
    PrintTrackSummary(output, comparison,
                      output.numEvents > 0 ? wallSeconds / output.numEvents : 0.0, &std::cout);
    return 0;
}

static void PrintUsage() {
    std::cout << "Usage: ./eventlost database or ./eventlost track" << std::endl
              << "Use --help flag on those commands for further help" << std::endl;
}

static int LostMain(int argc, char **argv) {
    if (argc == 1) {
        PrintUsage();
        return 0;
    }

    std::string command(argv[1]);
    optind = 2;

    if (command == "database") {

        enum class DatabaseCliOption {
#define LOST_CLI_OPTION(name, type, prop, defaultVal, converter, defaultArg) prop,
#include "database-options.hpp"
#undef LOST_CLI_OPTION
            help
        };

        static struct option long_options[] = {
#define LOST_CLI_OPTION(name, type, prop, defaultVal, converter, defaultArg) \
            {name,                                                      \
             defaultArg == 0 ? required_argument : optional_argument, \
             0,                                                         \
             (int)DatabaseCliOption::prop},
#include "database-options.hpp" // NOLINT
#undef LOST_CLI_OPTION
                {"help", no_argument, 0, (int) DatabaseCliOption::help},
                {0}
        };

        DatabaseOptions databaseOptions;
        int index;
        int option;

        while ((option = getopt_long(argc, argv, "", long_options, &index)) != -1) {
            switch (option) {
#define LOST_CLI_OPTION(name, type, prop, defaultVal, converter, defaultArg) \
                case (int)DatabaseCliOption::prop :                     \
                    if (defaultArg == 0) {     \
                        databaseOptions.prop = converter;       \
                    } else {                                    \
                        if (LOST_OPTIONAL_OPTARG()) {           \
                            databaseOptions.prop = converter;   \
                        } else {                                \
                            databaseOptions.prop = defaultArg;  \
                        }                                       \
                    }                                           \
            break;
#include "database-options.hpp" // NOLINT
#undef LOST_CLI_OPTION
                case (int) DatabaseCliOption::help :std::cout << documentation_database_txt << std::endl;
                    return 0;
                    break;
                default :std::cout << "Illegal flag" << std::endl;
                    exit(1);
            }
        }

        lost::DatabaseBuild(databaseOptions);

    } else if (command == "track") {
        if (argc > 2 && std::string(argv[2]) == "--help") {
            std::cout << documentation_track_txt << std::endl;
            return 0;
        }
        // Temporary hand-rolled parsing of --events/--catalog only; replaced by the
        // LOST_CLI_OPTION table once the pipeline stages land.
        std::string eventsPath, catalogPath = "tycho2-color-catalog.tsv";
        for (int i = 2; i + 1 < argc; i++) {
            if (std::string(argv[i]) == "--events") eventsPath = argv[i + 1];
            if (std::string(argv[i]) == "--catalog") catalogPath = argv[i + 1];
        }
        if (eventsPath.empty()) {
            std::cerr << "track requires --events <file>" << std::endl;
            return 1;
        }
        return lost::TrackRun(eventsPath, catalogPath);
    } else {
        PrintUsage();
    }
    return 0;
}

}  // namespace lost

int main(int argc, char **argv) {
    return lost::LostMain(argc, argv);
}
