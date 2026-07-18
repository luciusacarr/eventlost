/**
 * EVENT LOST starting point
 *
 * Reads in CLI arguments/flags and starts the appropriate pipelines.
 *
 * CLI structure adapted from UWCubeSat/lost (commit 2d94a69f) src/main.cpp.
 */

#include <iostream>
#include <string>

#include "man-database.h"
#include "man-track.h"

namespace lost {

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
        std::cerr << "The track subcommand is not implemented yet." << std::endl;
        return 1;
    } else {
        PrintUsage();
    }
    return 0;
}

}  // namespace lost

int main(int argc, char **argv) {
    return lost::LostMain(argc, argv);
}
