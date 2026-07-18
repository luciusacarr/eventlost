// Adapted from UWCubeSat/lost (https://github.com/UWCubeSat/lost), commit 2d94a69f, src/io.cpp and
// src/main.cpp: serFromDbValues, GenerateDatabases and atobool copied verbatim;
// BuildMultiDatabaseBuffer is new.

#include "database-build.hpp"

#include <assert.h>
#include <stdlib.h>

#include <iostream>
#include <string>
#include <typeinfo>
#include <vector>

#include "attitude-utils.hpp"

namespace lost {

/// Convert string to boolean
bool atobool(const char *cstr) {
    std::string str(cstr);
    if (str == "1" || str == "true") {
        return true;
    }
    if (str == "0" || str == "false") {
        return false;
    }
    assert(false);
    return false;
}

SerializeContext serFromDbValues(const DatabaseOptions &values) {
    return SerializeContext(values.swapIntegerEndianness, values.swapDecimalEndianness);
}

MultiDatabaseDescriptor GenerateDatabases(const Catalog &catalog, const DatabaseOptions &values) {
    MultiDatabaseDescriptor dbEntries;

    SerializeContext catalogSer = serFromDbValues(values);
    // TODO decide why we have this inclMagnitude and inclName and if we should change that
    SerializeCatalog(&catalogSer, catalog, false, true);
    dbEntries.emplace_back(kCatalogMagicValue, catalogSer.buffer);

    if (values.kvector) {
        decimal minDistance = DegToRad(values.kvectorMinDistance);
        decimal maxDistance = DegToRad(values.kvectorMaxDistance);
        long numBins = values.kvectorNumDistanceBins;
        SerializeContext ser = serFromDbValues(values);
        SerializePairDistanceKVector(&ser, catalog, minDistance, maxDistance, numBins);
        dbEntries.emplace_back(PairDistanceKVectorDatabase::kMagicValue, ser.buffer);
    } else {
        std::cerr << "No database builder selected -- no database generated." << std::endl;
        exit(1);
    }

    return dbEntries;
}

std::vector<unsigned char> BuildMultiDatabaseBuffer(const Catalog &catalog, const DatabaseOptions &values) {
    MultiDatabaseDescriptor dbEntries = GenerateDatabases(catalog, values);
    SerializeContext ser = serFromDbValues(values);

    uint32_t dbFlags = 0;
    dbFlags |= typeid(decimal) == typeid(float) ? MULTI_DB_FLOAT_FLAG : 0;

    SerializeMultiDatabase(&ser, dbEntries, dbFlags);
    return ser.buffer;
}

}  // namespace lost
