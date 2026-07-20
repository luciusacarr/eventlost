#include <catch.hpp>

#include "reacquisition.hpp"

using namespace lost;  // NOLINT

TEST_CASE("Reacquisition monitor triggers on association collapse", "[reacquisition]") {
    // Window 100 events, threshold 12%, 0.5 s rate limit.
    ReacquisitionMonitor monitor(100, DECIMAL(0.12), 500000);

    SECTION("healthy association never triggers") {
        for (int k = 0; k < 1000; k++) {
            CHECK_FALSE(monitor.Update(k % 2 == 0, (int64_t)k * 1000));  // 50% associated
        }
    }

    SECTION("collapse triggers exactly at the window boundary") {
        bool triggered = false;
        for (int k = 0; k < 100; k++) {
            triggered = monitor.Update(false, (int64_t)k * 1000);
            if (k < 99) REQUIRE_FALSE(triggered);
        }
        CHECK(triggered);  // 0/100 < 12%
    }

    SECTION("below the rate threshold triggers, above does not") {
        // Note: exactly at the boundary the (int) truncation of rateThreshold * window is
        // decimal-mode-dependent (0.12 is not exactly representable), so test clear of it.
        ReacquisitionMonitor ten(100, DECIMAL(0.12), 500000);
        bool triggered = false;
        for (int k = 0; k < 100; k++) triggered = ten.Update(k < 10, (int64_t)k * 1000);
        CHECK(triggered);

        ReacquisitionMonitor thirteen(100, DECIMAL(0.12), 500000);
        for (int k = 0; k < 100; k++) triggered = thirteen.Update(k < 13, (int64_t)k * 1000);
        CHECK_FALSE(triggered);
    }

    SECTION("rate limiter suppresses back-to-back attempts") {
        int triggers = 0;
        // Continuous collapse for 1000 events over 0.3 s: only the first window may trigger.
        for (int k = 0; k < 1000; k++) {
            if (monitor.Update(false, (int64_t)k * 300)) triggers++;
        }
        CHECK(triggers == 1);
        // After the rate-limit interval passes, the next collapsed window triggers again.
        bool later = false;
        for (int k = 0; k < 100; k++) {
            later = monitor.Update(false, 900000 + (int64_t)k * 1000) || later;
        }
        CHECK(later);
    }
}
