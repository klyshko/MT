// timer.h - wall-clock progress reporting.
#pragma once

class Timer {
public:
    Timer();
    void reset();
    double elapsedSeconds() const;
    // Prints elapsed time, throughput since start (steps/s) and the estimated time left.
    void report(long long step, long long totalSteps) const;

private:
    double start_;
};
