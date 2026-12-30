#ifndef DUAL_ASCENT_DA_HPP
#define DUAL_ASCENT_DA_HPP

#include <cstddef>
#include <string>
#include <vector>

namespace da {

// Raw loaded data; prepared caches are stored separately.
struct Instance {
    std::string id;
    int users = 0, channels = 0, rates = 0;
    std::vector<double> rate, weight, demand;
    // User-major, values 0..rates; external rate indices are 1-based.
    std::vector<int> maxRate;
};

Instance readInstance(const std::string& filename, const std::string& id);

enum class Variant { SingleCommon, SingleIndividual, FlowDelta, FlowBudget };
struct Options {
    int maxIterations = 2000;
    double maxMilliseconds = 0.0; // Zero means run to stopping criterion.
    double improvementTolerance = 1e-10;
    double rateSlackTolerance = 1e-6;
    int maxRateVectors = 32;
    double budgetScale = 1.0;
};
struct DualResult {
    std::vector<double> beta, pi, rateValue;
    double objective = 0.0;
    int iterations = 0, flowUpdates = 0;
    bool stalled = false, timeLimit = false;
};
struct Allocation {
    std::vector<int> rateByUser; // 0-based; -1 means unserved.
    std::vector<int> userByChannel; // -1 means unused.
    double objective = 0.0;
    bool feasible = false;
    int testedVectors = 0, feasibleVectors = 0;
};

// These computational routines must not perform file I/O, print, consult
// reference solutions, or run an independent validator.
Allocation allocateFixedRates(const Instance&, const std::vector<int>& rateByUser);

} // namespace da
#endif
