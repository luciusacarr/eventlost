#include "catalog.hpp"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>

#include "attitude-utils.hpp"
#include "decimal.hpp"

namespace lost {

Catalog ReadTychoColorCatalog(std::istream &stream) {
    Catalog result;
    std::string line;
    while (std::getline(stream, line)) {
        double raDegrees, deDegrees, magnitude;
        int name;
        char type;
        if (sscanf(line.c_str(), "%lf|%lf|%d|%c|%lf", &raDegrees, &deDegrees, &name, &type, &magnitude) != 5) {
            continue;
        }
        result.push_back(CatalogStar(DegToRad((decimal)raDegrees), DegToRad((decimal)deDegrees),
                                     (int)std::round(magnitude * 100), name));
    }
    return result;
}

Catalog ReadTychoColorCatalog(const std::string &path) {
    std::ifstream file(path);
    if (!file.is_open()) {
        std::cerr << "Cannot open catalog file: " << path << std::endl;
        return Catalog();
    }
    return ReadTychoColorCatalog(file);
}

}  // namespace lost
