// Adapted from UWCubeSat/lost (https://github.com/UWCubeSat/lost), commit 2d94a69f, src/io.{hpp,cpp}:
// DatabaseOptions, serFromDbValues and GenerateDatabases extracted; BuildMultiDatabaseBuffer is new.

#ifndef DATABASE_BUILD_H
#define DATABASE_BUILD_H

#include <string>
#include <vector>

#include "databases.hpp"
#include "decimal.hpp"
#include "output-stream.hpp"
#include "serialize-helpers.hpp"
#include "star-utils.hpp"

namespace lost {

/// Convert string to boolean
bool atobool(const char *cstr);

/// Commannd line options when using the `database` command.
class DatabaseOptions {
public:
#define LOST_CLI_OPTION(name, type, prop, defaultVal, converter, defaultArg) \
    type prop = defaultVal;
#include "./database-options.hpp"  // NOLINT
#undef LOST_CLI_OPTION
};

SerializeContext serFromDbValues(const DatabaseOptions &values);

MultiDatabaseDescriptor GenerateDatabases(const Catalog &, const DatabaseOptions &values);

/**
 * Generate the multi-database (catalog + pair-distance k-vector) as a single serialized buffer.
 * This is what the `database` subcommand writes to disk, and what the track pipeline builds
 * in memory when no database file is supplied.
 */
std::vector<unsigned char> BuildMultiDatabaseBuffer(const Catalog &, const DatabaseOptions &values);

}  // namespace lost

#endif  // DATABASE_BUILD_H
