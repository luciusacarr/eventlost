#include "track-output.hpp"

#include <math.h>

#include <algorithm>
#include <vector>

namespace lost {

decimal AttitudeDifferenceArcsec(const Quaternion &a, const Quaternion &b) {
    Quaternion error = a.Conjugate() * b;
    decimal w = DECIMAL_ABS(error.real);
    if (w > DECIMAL(1.0)) w = DECIMAL(1.0);
    return DECIMAL(2.0) * DECIMAL_ACOS(w) * DECIMAL(180.0) / DECIMAL_M_PI * DECIMAL(3600.0);
}

TrackComparison CompareTrackOutput(const EventPipelineOutput &output,
                                   const std::vector<TimedAttitude> &expected) {
    TrackComparison result;
    std::vector<decimal> errors;
    for (size_t i = 0; i + 1 < expected.size(); i++) {
        if (i >= output.attitudeKnown.size() || !output.attitudeKnown[i] || !output.attitudeKnown[i + 1]) {
            continue;
        }
        Quaternion trackerDelta = output.attitudeAtExpected[i].attitude.Conjugate() *
                                  output.attitudeAtExpected[i + 1].attitude;
        Quaternion expectedDelta = expected[i].attitude.Conjugate() * expected[i + 1].attitude;
        errors.push_back(AttitudeDifferenceArcsec(trackerDelta, expectedDelta));
    }
    result.numIntervals = (int)errors.size();
    if (errors.empty()) return result;
    std::sort(errors.begin(), errors.end());
    result.trackerArcsecMedian = errors[errors.size() / 2];
    result.valid = true;
    return result;
}

void PrintTrackSummary(const EventPipelineOutput &output, const TrackComparison &comparison,
                       double wallSecondsPerEvent, std::ostream *stream) {
    std::ostream &os = *stream;
    os << "initial_attitude_known " << (output.valid ? 1 : 0) << std::endl;
    if (!output.valid) return;
    os << "initial_num_identified " << output.initial.numIdentifiedStars << std::endl;
    os << "num_events_processed " << output.numEvents << std::endl;
    os << "association_rate " << (output.numEvents > 0 ? (double)output.numAssociated / output.numEvents : 0.0)
       << std::endl;
    os << "num_updates " << output.numUpdates << std::endl;
    os << "num_candidate_refreshes " << output.numCandidateRefreshes << std::endl;
    os << "num_reacquisitions " << output.numReacquisitions << std::endl;
    for (int64_t t : output.reacquisitionTimesUs) {
        os << "reacquisition_at_s " << TimestampUsToS(t) << std::endl;
    }
    if (comparison.valid) {
        os << "tracker_num_intervals " << comparison.numIntervals << std::endl;
        os << "tracker_arcsec_median " << comparison.trackerArcsecMedian << std::endl;
    }
    if (wallSecondsPerEvent > 0) {
        os << "microseconds_per_event " << wallSecondsPerEvent * 1e6 << std::endl;
        os << "million_events_per_second " << 1.0 / wallSecondsPerEvent / 1e6 << std::endl;
    }
}

}  // namespace lost
