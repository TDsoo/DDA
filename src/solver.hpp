#pragma once
#include "warm.hpp"
#include "backend.hpp"
#include <memory>
#include <tuple>
#include <cmath>
#include <algorithm>
#include <stdexcept>
using Clock=da::ComputeClock;
static double ms(Clock::time_point a,Clock::time_point b){return std::chrono::duration<double,std::milli>(b-a).count();}
constexpr double deadlineMs=1.0,recoveryCutoffMs=0.90,selectionCutoffMs=0.95;
struct SolverCase {
 da::Instance input;
 std::unique_ptr<warm::Context,decltype(&warm::destroy)> initializer{nullptr,warm::destroy};
 std::unique_ptr<da::WarmBackend,decltype(&da::destroyWarmBackend)> backend{nullptr,da::destroyWarmBackend};
 explicit SolverCase(const std::string& filename,const std::string& id):input(da::readInstance(filename,id)){
  for(double d:input.demand)if(d!=0)throw std::runtime_error("Only zero minimum demands are supported");
  initializer.reset(warm::create(input));backend.reset(da::createWarmBackend(input,1));
  da::configureGroupOneTuning(backend.get(),5);
 }
 da::DualResult dual(unsigned,const da::Options& options,const std::vector<double>* seed,const Clock::time_point* start=nullptr){
  return da::solveWarmBackend(backend.get(),da::Variant::SingleIndividual,options,seed,start,nullptr);
 }
};
static da::Allocation oneVector(const da::Instance& in,const da::DualResult& d) {
    std::vector<int> rates(in.users,-1);
    for(int i=0;i<in.users;++i){
        std::tuple<double,double,double,int> best{INFINITY,INFINITY,INFINITY,in.rates};
        for(int r=0;r<in.rates;++r){
            double h=d.rateValue[i*in.rates+r];if(!std::isfinite(h))continue;
            double slack=std::max(0.,d.pi[i]-h), tolerance=1e-6*std::max(1.,std::abs(d.pi[i]));
            auto key=std::make_tuple(slack<=tolerance?0.:slack,-in.weight[i]*in.rate[r],slack,r);
            if(key<best){best=key;rates[i]=r;}
        }
    }
    auto a=da::allocateFixedRates(in,rates);a.testedVectors=1;a.feasibleVectors=a.feasible;return a;
}
enum class Policy { Uncapped, Recover };
const char* policyName(Policy policy) {
    switch (policy) {
        case Policy::Uncapped: return "uncapped";
        case Policy::Recover: return "recover";
    }
    throw std::invalid_argument("Unknown policy");
}

struct Call {
    da::Allocation greedy, candidate;
    da::DualResult dual;
    bool started = false, computed = false, selected = false;
    const char* outcome = "deadline";
    double greedyMs = 0.0, initMs = 0.0, dualMs = 0.0, recoveryMs = 0.0;
    double totalMs = 0.0, nativeTotalMs = 0.0;
    bool nativeSelected = false, lateFallback = false;
    const char* nativeOutcome = "deadline";

    const da::Allocation& returned() const { return selected ? candidate : greedy; }
};

bool applyLateFallback(Call& call, Policy policy) {
    call.nativeSelected = call.selected;
    call.nativeOutcome = call.outcome;
    call.nativeTotalMs = call.totalMs;
    call.lateFallback = policy == Policy::Recover && call.totalMs > deadlineMs;
    if (call.lateFallback) { call.selected = false; call.outcome = "late_fallback"; }
    return call.lateFallback;
}

Call solve(SolverCase& work, unsigned variant, bool warmStart, Policy policy) {
    const bool deadline = policy != Policy::Uncapped;
    const auto start = Clock::now();
    Call call;
    auto run = [&] {
        call.greedy = warm::greedyOnly(work.initializer.get());
        auto phase = Clock::now();
        call.greedyMs = ms(start, phase);
        if (deadline && call.greedyMs >= selectionCutoffMs) return;

        const std::vector<double>* seed = nullptr;
        if (warmStart) {
            warm::Metrics metrics;
            const warm::Config config{"direct", 0, 0, true};
            seed = &warm::initializeFromAllocation(work.initializer.get(), config,
                                                   metrics, call.greedy);
        }
        auto now = Clock::now();
        call.initMs = ms(phase, now);
        if (deadline && ms(start, now) >= selectionCutoffMs) return;

        da::Options options;
        options.maxRateVectors = 1;
        if (deadline) options.maxMilliseconds =
            policy == Policy::Recover ? recoveryCutoffMs : selectionCutoffMs;
        phase = now;
        call.started = true;
        call.dual = work.dual(variant, options, seed, deadline ? &start : nullptr);
        now = Clock::now();
        call.dualMs = ms(phase, now);
        if (deadline && ms(start, now) >= selectionCutoffMs) return;

        phase = now;
        call.candidate = oneVector(work.input, call.dual);
        now = Clock::now();
        call.computed = true;
        call.recoveryMs = ms(phase, now);
        if (deadline && ms(start, now) > selectionCutoffMs) return;

        const double tolerance = 1e-7 + 1e-8 *
            std::max(std::abs(call.greedy.objective), std::abs(call.candidate.objective));
        if (deadline && ms(start, Clock::now()) > selectionCutoffMs) return;
        call.selected = call.candidate.feasible &&
                        call.candidate.objective > call.greedy.objective +
                            (deadline ? tolerance : 0.0);
        call.outcome = call.selected ? "improved" : "quality";
    };
    run();
    call.totalMs = ms(start, Clock::now());
    if (applyLateFallback(call, policy))
        call.totalMs = ms(start, Clock::now());
    return call;
}

