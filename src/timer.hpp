#ifndef DUAL_ASCENT_TIMER_HPP
#define DUAL_ASCENT_TIMER_HPP

#include <chrono>
#include <stdexcept>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#endif

namespace da {

#ifdef _WIN32
// TDM-GCC 9.2's steady_clock was measured at approximately 1 ms resolution.
// Use QPC on Windows while retaining a standard chrono-compatible interface.
struct ComputeClock {
    using rep = long long;
    using period = std::nano;
    using duration = std::chrono::nanoseconds;
    using time_point = std::chrono::time_point<ComputeClock, duration>;
    static constexpr bool is_steady = true;

    static rep frequency() {
        static const rep ticksPerSecond = [] {
            LARGE_INTEGER value;
            if (!QueryPerformanceFrequency(&value) || value.QuadPart <= 0)
                throw std::runtime_error("QueryPerformanceFrequency failed");
            return static_cast<rep>(value.QuadPart);
        }();
        return ticksPerSecond;
    }
    static time_point now() {
        LARGE_INTEGER value;
        if (!QueryPerformanceCounter(&value))
            throw std::runtime_error("QueryPerformanceCounter failed");
        const rep f = frequency(), ticks = value.QuadPart;
        // Split before conversion, avoiding overflow from ticks*1e9.
        const rep ns = (ticks / f) * 1000000000LL + static_cast<rep>(
            static_cast<long double>(ticks % f) * 1000000000.0L / f);
        return time_point(duration(ns));
    }
};
inline const char* timerBackend() { return "Windows QueryPerformanceCounter"; }
inline double timerFrequencyHz() { return static_cast<double>(ComputeClock::frequency()); }
#else
using ComputeClock = std::chrono::steady_clock;
inline const char* timerBackend() { return "C++ steady_clock"; }
inline double timerFrequencyHz() { return 0.0; }
#endif

} // namespace da
#endif
