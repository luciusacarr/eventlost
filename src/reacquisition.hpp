#ifndef REACQUISITION_H
#define REACQUISITION_H

#include <stdint.h>

#include "decimal.hpp"

namespace lost {

/**
 * Detects tracking loss from the association rate: over each window of
 * \p windowEvents events, if fewer than \p rateThreshold of them associated to a candidate star,
 * tracking has collapsed and a re-acquisition (events-only re-plate-solve) should be attempted.
 * Attempts are rate-limited to one per \p minIntervalUs.
 *
 * This is a plain concrete class (not a pipeline stage): only one policy exists, and the
 * pipeline itself owns what "attempt re-acquisition" means.
 */
class ReacquisitionMonitor {
public:
    ReacquisitionMonitor(int windowEvents, decimal rateThreshold, int64_t minIntervalUs)
        : windowEvents(windowEvents), rateThreshold(rateThreshold), minIntervalUs(minIntervalUs) { }

    /**
     * Record one event's association outcome at \p timestampUs.
     * @return true if a re-acquisition attempt should be made now (the caller should attempt it;
     * the rate limiter starts regardless of whether the attempt succeeds, matching the validated
     * tracker).
     */
    bool Update(bool associated, int64_t timestampUs) {
        if (associated) windowAssociated++;
        windowSeen++;
        if (windowSeen < windowEvents) return false;
        bool collapsed = windowAssociated < (int)((double)rateThreshold * windowSeen);
        windowAssociated = 0;
        windowSeen = 0;
        if (!collapsed) return false;
        if (timestampUs - lastAttemptUs <= minIntervalUs) return false;
        lastAttemptUs = timestampUs;
        return true;
    }

private:
    int windowEvents;
    decimal rateThreshold;
    int64_t minIntervalUs;
    int windowAssociated = 0;
    int windowSeen = 0;
    int64_t lastAttemptUs = INT64_MIN / 2;
};

}  // namespace lost

#endif  // REACQUISITION_H
