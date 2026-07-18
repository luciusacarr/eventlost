// Adapted from UWCubeSat/lost (https://github.com/UWCubeSat/lost), commit 2d94a69f, src/io.{hpp,cpp}:
// UserSpecifiedOutputStream and kNoDefaultArgument extracted verbatim.

#ifndef OUTPUT_STREAM_H
#define OUTPUT_STREAM_H

#include <ostream>
#include <string>

namespace lost {

const char kNoDefaultArgument = 0;

/// An output stream which might be a file or stdout
class UserSpecifiedOutputStream {
public:
    explicit UserSpecifiedOutputStream(std::string filePath, bool isBinary);
    ~UserSpecifiedOutputStream();

    /// return the inner output stream, suitable for use with <<
    std::ostream &Stream() { return *stream; };

private:
    bool isFstream;
    std::ostream *stream;
};

}  // namespace lost

#endif  // OUTPUT_STREAM_H
