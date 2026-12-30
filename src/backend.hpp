#pragma once
#include "da.hpp"
#include "timer.hpp"
namespace da {
struct WarmBackend;
void configureGroupOneTuning(WarmBackend*, unsigned);
struct BackendMetrics { double statePreparationMs=0, updateMs=0; };
WarmBackend* createWarmBackend(const Instance&, int threads=1);
void destroyWarmBackend(WarmBackend*);
DualResult solveWarmBackend(WarmBackend*, Variant, const Options&,
    const std::vector<double>* seed=nullptr,
    const ComputeClock::time_point* budgetStart=nullptr,
    BackendMetrics* metrics=nullptr);
}
