#include "util/timer.h"

#include <chrono>
#include <cstdio>

static double nowSeconds() {
    using namespace std::chrono;
    return duration<double>(steady_clock::now().time_since_epoch()).count();
}

static void printDuration(double t) {
    const long long s = static_cast<long long>(t);
    printf("%lldd %lldh %lldm %llds", s / 86400, (s / 3600) % 24, (s / 60) % 60, s % 60);
}

Timer::Timer() : start_(nowSeconds()) {}

void Timer::reset() {
    start_ = nowSeconds();
}

double Timer::elapsedSeconds() const {
    return nowSeconds() - start_;
}

void Timer::report(long long step, long long totalSteps) const {
    const double t = elapsedSeconds();
    printf("Computation time: ");
    printDuration(t);
    if (step > 0 && t > 0.0) printf(" (~%.1f steps/sec)", step / t);
    printf("\n");
    if (step > 0 && totalSteps > 0) {
        const double fraction = static_cast<double>(step) / totalSteps;
        printf("Estimated time left: ");
        printDuration(t * (1.0 / fraction - 1.0));
        printf(" (%3.1f%% completed)\n", fraction * 100.0);
    }
}
