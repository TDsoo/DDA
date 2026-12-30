#pragma once
#include "da.hpp"
#include <memory>
namespace warm {
struct Config { const char* name; int commonEvaluations=0, coordinateEvaluations=0; bool enabled=true; };
struct Metrics {
    double greedyMs=0, priceMs=0, commonPreparationMs=0, commonSearchMs=0;
    double coordinatePreparationMs=0, coordinateSearchMs=0;
    double zeroObjective=0, initialObjective=0, theta=0;
    int evaluations=0, commonTrials=0, coordinateTrials=0, served=0;
    bool greedyFeasible=false; double greedyObjective=0;
};
struct Context;
Context* create(const da::Instance&);
void destroy(Context*);
const std::vector<double>& initialize(Context*, const Config&, Metrics&);
// Compute the unchanged prepared pure greedy without evaluating trial prices.
const da::Allocation& greedyOnly(Context*);
// Reuse a supplied tentative allocation for the same direct price constructions.
const std::vector<double>& initializeFromAllocation(Context*,const Config&,Metrics&,const da::Allocation&);
const da::Allocation& greedyAllocation(const Context*);
// After an enabled initialize, export cached values without any DA updates.
da::DualResult initialDual(const Context*);
}
