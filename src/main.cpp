/**
 * EVENT LOST starting point
 *
 * Reads in CLI arguments/flags and starts the appropriate pipelines.
 *
 * CLI structure adapted from UWCubeSat/lost (commit 2d94a69f) src/main.cpp.
 */

#include <getopt.h>

#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "event-io.hpp"
#include "event-types.hpp"
#include "man-database.h"
#include "man-track.h"

namespace lost {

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

static void PrintUsage() {
    std::cout << "Usage: ./eventlost database or ./eventlost track" << std::endl
              << "Use --help flag on those commands for further help" << std::endl;
}

// This is separate from `main` just because it's in the `lost` namespace
static int LostMain(int argc, char **argv) {
    if (argc == 1) {
        PrintUsage();
        return 0;
    }

    std::string command(argv[1]);

    if (command == "database") {
        if (argc > 2 && std::string(argv[2]) == "--help") {
            std::cout << documentation_database_txt << std::endl;
            return 0;
        }
        std::cerr << "The database subcommand is not implemented yet." << std::endl;
        return 1;
    } else if (command == "track") {
        if (argc > 2 && std::string(argv[2]) == "--help") {
            std::cout << documentation_track_txt << std::endl;
            return 0;
        }
        // Temporary hand-rolled parsing of --events only; replaced by the LOST_CLI_OPTION table
        // once the pipeline stages land.
        std::string eventsPath;
        for (int i = 2; i + 1 < argc; i++) {
            if (std::string(argv[i]) == "--events") {
                eventsPath = argv[i + 1];
            }
        }
        if (eventsPath.empty()) {
            std::cerr << "track requires --events <file>" << std::endl;
            return 1;
        }
        std::unique_ptr<EventInput> input = OpenEventInput(eventsPath);
        if (input == NULL) {
            return 1;
        }
        PrintEventInputSummary(*input);
        std::cerr << "The rest of the track subcommand is not implemented yet." << std::endl;
        return 0;
    } else {
        PrintUsage();
    }
    return 0;
}

}  // namespace lost

int main(int argc, char **argv) {
    return lost::LostMain(argc, argv);
}
