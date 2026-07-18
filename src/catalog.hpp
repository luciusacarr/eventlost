#ifndef CATALOG_H
#define CATALOG_H

#include <istream>
#include <string>

#include "star-utils.hpp"

namespace lost {

/**
 * Parse a Tycho-2 color catalog from \p stream.
 *
 * The expected format is one star per line, `ra|dec|name|type|mag`, where `ra` and `dec` are in
 * degrees (J2000), `name` is an integer identifier, `type` is a single character (ignored), and
 * `mag` is the visual magnitude. Lines that do not parse are skipped.
 *
 * This is the only catalog parser in the codebase; narrow the result with NarrowCatalog.
 */
Catalog ReadTychoColorCatalog(std::istream &stream);

/**
 * Read a Tycho-2 color catalog from the file at \p path.
 * @return The parsed catalog, or an empty catalog if the file could not be opened (an error is
 * printed to stderr).
 */
Catalog ReadTychoColorCatalog(const std::string &path);

}  // namespace lost

#endif  // CATALOG_H
