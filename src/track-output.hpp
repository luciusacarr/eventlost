#ifndef TRACK_OUTPUT_H
#define TRACK_OUTPUT_H

#include <ostream>
#include <vector>

#include "attitude-utils.hpp"
#include "decimal.hpp"
#include "event-pipeline.hpp"

namespace lost {

/// Accuracy of a tracking run against the recording's expected trajectory.
class TrackComparison {
public:
    /// Whether there were enough usable expected-trajectory intervals to compare at all.
    bool valid = false;
    /// Median per-interval tracking error, arcseconds (the headline metric; lower is better).
    decimal trackerArcsecMedian = DECIMAL(0.0);
    /// Number of consecutive expected-sample intervals compared.
    int numIntervals = 0;
    /// Same metric for the smoothed trajectory (only intervals inside its time span).
    bool smootherValid = false;
    decimal smootherArcsecMedian = DECIMAL(0.0);
    int smootherNumIntervals = 0;
};

/// Angular difference between two attitudes, in arcseconds.
decimal AttitudeDifferenceArcsec(const Quaternion &a, const Quaternion &b);

/**
 * Frame-independent tracking accuracy: for each pair of consecutive expected-trajectory samples,
 * compare the tracker's relative rotation against the expected relative rotation. Comparing
 * deltas (rather than absolute attitudes) makes the metric robust to any fixed frame-convention
 * offset between the tracker and the reference.
 */
TrackComparison CompareTrackOutput(const EventPipelineOutput &output,
                                   const std::vector<TimedAttitude> &expected);

/// Print the machine-readable run summary (LOST-style "key value" lines) to \p stream.
void PrintTrackSummary(const EventPipelineOutput &output, const TrackComparison &comparison,
                       double wallSecondsPerEvent, std::ostream *stream);

}  // namespace lost

#endif  // TRACK_OUTPUT_H
