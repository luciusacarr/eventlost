// Adapted from UWCubeSat/lost (https://github.com/UWCubeSat/lost), commit 2d94a69f, src/io.cpp:
// UserSpecifiedOutputStream definitions extracted verbatim.

#include "output-stream.hpp"

#include <stdio.h>
#include <unistd.h>

#include <fstream>
#include <iostream>
#include <string>

namespace lost {

/// Create a PromptedOutputStream which will output to the given file.
UserSpecifiedOutputStream::UserSpecifiedOutputStream(std::string filePath, bool isBinary) {
    if (isBinary && isatty(fileno(stdout)) && (filePath == "stdout" || filePath == "-")) {
        std::cerr << "WARNING: output contains binary contents. Not printed to terminal." << std::endl;
        filePath = "/dev/null";
    }

    if (filePath == "stdout" || filePath == "-") {
        stream = &std::cout;
        isFstream = false;
    } else {
        std::fstream *fs = new std::fstream();
        fs->open(filePath, std::fstream::out);
        stream = fs;
        isFstream = true;
    }
}

UserSpecifiedOutputStream::~UserSpecifiedOutputStream() {
    if (isFstream) {
        delete stream;
    }
}

}  // namespace lost
