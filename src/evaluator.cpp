// Prepared CPU control derived from the validated persistent direct-flow backend.
// Preparation/scratch/workers persist; each solve resets optimization state.
#include "backend.hpp"
#include <array>
#include "timer.hpp"
#include "profile.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cfenv>
#include <condition_variable>
#include <exception>
#include <limits>
#include <mutex>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <thread>
#include <utility>

namespace da {
namespace {

const double infinity = std::numeric_limits<double>::infinity();
using Clock = ComputeClock;
struct DeadlineExpired {};

struct Prepared {
    const Instance& data;
    std::vector<int> minimum;
    std::vector<unsigned char> eligible;
    std::vector<double> utility;
    double finiteCap;

    explicit Prepared(const Instance& instance)
        : data(instance), minimum(instance.users * instance.rates),
          eligible(instance.users * instance.rates, 0),
          utility(instance.users * instance.rates), finiteCap(1.0) {
        DA_PROFILE_SCOPE(Prepare);
        if (data.users <= 0 || data.channels <= 0 || data.rates <= 0 ||
            data.rate.size() != static_cast<std::size_t>(data.rates) ||
            data.weight.size() != static_cast<std::size_t>(data.users) ||
            data.demand.size() != static_cast<std::size_t>(data.users) ||
            data.maxRate.size() != static_cast<std::size_t>(data.users * data.channels))
            throw std::invalid_argument("Invalid raw instance dimensions");
        double maximumUtility = 0.0;
        for (int i = 0; i < data.users; ++i) {
            bool hasRate = false;
            for (int r = 0; r < data.rates; ++r) {
                const int ir = i * data.rates + r;
                utility[ir] = data.weight[i] * data.rate[r];
                const double count = std::ceil(data.demand[i] / data.rate[r]);
                minimum[ir] = count > data.channels ? data.channels + 1 : static_cast<int>(count);
                int supporting = 0;
                for (int l = 0; l < data.channels; ++l)
                    supporting += data.maxRate[i * data.channels + l] >= r + 1;
                eligible[ir] = supporting > 0 && supporting >= minimum[ir];
                hasRate = hasRate || eligible[ir];
                maximumUtility = std::max(maximumUtility, utility[ir]);
            }
            if (data.demand[i] > 0.0 && !hasRate)
                throw std::invalid_argument("An MRR user has no individually feasible rate");
        }
        finiteCap = std::max(1.0, data.channels * maximumUtility);
        if (!std::isfinite(finiteCap))
            throw std::overflow_error("Utilities exceed supported floating-point range");
    }
};

struct State {
    std::vector<double> beta, pi, h, q;
    double objective = 0.0;
};

// One solve shares these rate-difference arrays across accepted trial states.
// They are refreshed from the initial prices at the start of every solve.
struct OptionalRows {
    std::vector<int> counts, positiveStarts;
    std::vector<long double> sums;

    void resize(int users, int rates, int channels) {
        counts.resize(users * (rates + 1));
        sums.resize(users * (rates + 1));
        positiveStarts.resize(users * channels);
    }
};

// Reused evaluation buffers avoid allocation in the update loop. Sorting beta
// once orders the margins of EVERY user/rate pair; the utility is constant
// across that pair's supporting channels.
struct UserScratch {
    std::vector<int> supported;
    std::vector<int> positiveStart, countDifference;
    std::vector<long double> priceDifference;
    std::vector<double> prefix, suffix, interval, winnerLeft, winnerRight;
    explicit UserScratch(int channels) : positiveStart(channels) {
        supported.reserve(channels);
    }

    // For an optional user, each channel contributes u_r-beta_l to exactly
    // the contiguous rate interval on which it is supported and positive.
    // Range differences give all H_r without a separate channel scan per rate.
    // Prefix/suffix and interval maxima then answer all exclusion queries:
    // unsupported/nonpositive rates contribute H_r; positive supported rates
    // contribute beta_l + (H_r-u_r). This is the same exact reduced objective.
    void optionalUser(const Prepared& p, const std::vector<double>& beta,
                      int i, const std::vector<int>& order, State& out,
                      OptionalRows* cache = nullptr) {
        const Instance& a = p.data;
        const int m = a.channels, nr = a.rates, ir0 = i * nr;
        countDifference.assign(nr + 1, 0);
        priceDifference.assign(nr + 1, 0.0L);
        int firstPositive = 0;
        for (int l : order) {
            while (firstPositive < nr && p.utility[ir0 + firstPositive] <= beta[l])
                ++firstPositive;
            positiveStart[l] = firstPositive;
            const int high = a.maxRate[i * m + l];
            if (firstPositive < high) {
                ++countDifference[firstPositive];
                --countDifference[high];
                priceDifference[firstPositive] += beta[l];
                priceDifference[high] -= beta[l];
            }
        }
        if (cache) {
            std::copy(countDifference.begin(), countDifference.end(), cache->counts.begin() + i * (nr + 1));
            std::copy(priceDifference.begin(), priceDifference.end(), cache->sums.begin() + i * (nr + 1));
            std::copy(positiveStart.begin(), positiveStart.end(), cache->positiveStarts.begin() + i * m);
        }
        finishOptionalUser(p, beta, i, out, positiveStart.data(),
                           countDifference.data(), priceDifference.data());
    }

    void updateOptionalUser(const Prepared& p, const State& previous,
                            const std::vector<double>& beta, int i, int channel,
                            State& out, OptionalRows& cache) {
        const int m = p.data.channels, nr = p.data.rates;
        const int high = p.data.maxRate[i * m + channel];
        auto* const starts = cache.positiveStarts.data() + i * m;
        auto* const counts = cache.counts.data() + i * (nr + 1);
        auto* const sums = cache.sums.data() + i * (nr + 1);
        const int first = starts[channel];
        int newFirst = first;
        while (newFirst < high && p.utility[i * nr + newFirst] <= beta[channel])
            ++newFirst;
        starts[channel] = newFirst;

        // Remove the old interval and insert the shorter one at the new price.
        // Combining the endpoints when they coincide avoids canceling counts
        // and limits roundoff in the long-double price sums.
        const long double oldPrice = previous.beta[channel];
        const long double newPrice = beta[channel];
        if (newFirst == first) {
            sums[first] += newPrice - oldPrice;
            sums[high] -= newPrice - oldPrice;
        } else {
            --counts[first];
            sums[first] -= oldPrice;
            if (newFirst < high) {
                ++counts[newFirst];
                sums[newFirst] += newPrice;
                sums[high] += oldPrice - newPrice;
            } else {
                ++counts[high];
                sums[high] += oldPrice;
            }
        }
        finishOptionalUser(p, beta, i, out, starts, counts, sums);
    }

    void finishOptionalUser(const Prepared& p, const std::vector<double>& beta,
                            int i, State& out, const int* starts,
                            const int* counts, const long double* sums) {
        const auto& a = p.data;
        const int m = a.channels, nr = a.rates, ir0 = i * nr;
        int count = 0;
        long double priceSum = 0.0L;
        int winner = -1;
        prefix.assign(nr + 1, 0.0);
        suffix.assign(nr + 1, 0.0);
        for (int r = 0; r < nr; ++r) {
            count += counts[r];
            priceSum += sums[r];
            if (p.eligible[ir0 + r]) {
                const long double value = count == 0 ? 0.0L
                    : static_cast<long double>(p.utility[ir0 + r]) * count - priceSum;
                out.h[ir0 + r] = std::max(0.0, static_cast<double>(value));
            }
            if (out.h[ir0 + r] > prefix[r]) winner = r;
            prefix[r + 1] = std::max(prefix[r], out.h[ir0 + r]);
        }
        out.pi[i] = prefix[nr];
        if (out.pi[i] == 0.0) {
            std::fill(out.q.begin() + i * m, out.q.begin() + (i + 1) * m, 0.0);
            return;
        }
        for (int r = nr - 1; r >= 0; --r)
            suffix[r] = std::max(suffix[r + 1], out.h[ir0 + r]);
        // Every queried interval contains the same first maximizing rate.
        winnerLeft.resize(nr); winnerRight.resize(nr);
        winnerLeft[winner] = winnerRight[winner] = out.h[ir0 + winner] - p.utility[ir0 + winner];
        for (int r = winner - 1; r >= 0; --r)
            winnerLeft[r] = std::max(out.h[ir0 + r] - p.utility[ir0 + r], winnerLeft[r + 1]);
        for (int r = winner + 1; r < nr; ++r)
            winnerRight[r] = std::max(winnerRight[r - 1], out.h[ir0 + r] - p.utility[ir0 + r]);
        // Outside a maximizing positive set, its value survives exclusion.
        // Inside, keep all rates and the original interval summation order.
        for (int l = 0; l < m; ++l) {
            const int high = a.maxRate[i * m + l], first = starts[l];
            double excluding = out.pi[i];
            if (first <= winner && winner < high) {
                const double best = std::max(winnerLeft[first], winnerRight[high - 1]);
                excluding = std::max(std::max(prefix[first], suffix[high]), beta[l] + best);
            }
            out.q[i * m + l] = excluding;
        }
    }

    void runRange(const Prepared& prepared, const std::vector<double>& beta,
                  const std::vector<int>& order, int first, int last, State& out,
                  const Clock::time_point* cutoff = nullptr,
                  OptionalRows* cache = nullptr) {
        const Instance& a = prepared.data;
        const int m = a.channels, nr = a.rates;
        for (int i = first; i < last; ++i) {
            // Trial output is disposable. Stop before another four-user chunk.
            if (cutoff && ((i-first)&3)==0 && Clock::now() >= *cutoff)
                throw DeadlineExpired{};
            if (a.demand[i] == 0.0) {
                optionalUser(prepared, beta, i, order, out, cache);
                continue;
            }
            for (int r = 0; r < nr; ++r) {
                const int ir = i * nr + r;
                if (!prepared.eligible[ir]) continue;
                const double utility = prepared.utility[ir];
                supported.clear();
                int positive = 0;
                for (int l : order) {
                    if (a.maxRate[i * m + l] >= r + 1) {
                        supported.push_back(l);
                        positive += utility > beta[l];
                    }
                }
                const int required = prepared.minimum[ir];
                const int take = std::max(required, positive);
                long double sum = 0.0L;
                for (int j = 0; j < take; ++j)
                    sum += static_cast<long double>(utility) - beta[supported[j]];
                const double h = static_cast<double>(sum);
                out.h[ir] = h;
                out.pi[i] = std::max(out.pi[i], h);

                // When a selected channel is excluded, either simply remove
                // its positive margin or replace it by the next margin to
                // retain the required cardinality. theta encodes both cases.
                const bool everyChannelRequired = required == static_cast<int>(supported.size());
                double theta = 0.0;
                if (required > 0 && !everyChannelRequired)
                    theta = std::min(0.0, utility - beta[supported[required]]);
                for (int l = 0; l < m; ++l) {
                    double excluding = h;
                    if (a.maxRate[i * m + l] >= r + 1) {
                        excluding = everyChannelRequired
                            ? -infinity
                            : h - std::max(0.0, utility - beta[l] - theta);
                    }
                    double& q = out.q[i * m + l];
                    q = std::max(q, excluding);
                }
            }
        }
    }
};

// A persistent evaluator team reused across solves. Each thread owns one scratch object and writes only
// its contiguous user slices in pi/h/q. The main thread alone sorts beta,
// sizes vectors, publishes tasks, and sums the objective in original order.
// Condition-variable barriers establish happens-before relationships for all
// published pointers, shared ordering, and completed output slices.
class Evaluator {
    int channels_, requestedThreads_, users_ = 0, teamSize_ = 1;
    std::vector<int> order_;
    OptionalRows optionalRows_;
    std::vector<UserScratch> scratch_;
    std::vector<std::thread> workers_;
    std::mutex mutex_;
    std::condition_variable start_, finished_;
    std::size_t generation_ = 0;
    int pending_ = 0;
    bool stop_ = false;
    const Prepared* prepared_ = nullptr;
    const std::vector<double>* beta_ = nullptr;
    State* output_ = nullptr;
    std::exception_ptr failure_;
    std::fenv_t floatingEnvironment_;

    void work(int id) {
        std::size_t seen = 0;
        for (;;) {
            std::unique_lock<std::mutex> lock(mutex_);
            start_.wait(lock, [&] { return stop_ || generation_ != seen; });
            if (stop_) return;
            seen = generation_;
            const Prepared* prepared = prepared_;
            const std::vector<double>* beta = beta_;
            State* output = output_;
            const int first = users_ * id / teamSize_;
            const int last = users_ * (id + 1) / teamSize_;
            lock.unlock();
            std::exception_ptr error;
            try {
                // MinGW/Windows worker threads may start with a different
                // x87 precision-control setting from the calling thread.
                // Preserve the caller's floating-point environment rather
                // than silently changing long-double arithmetic by worker.
                if (std::fesetenv(&floatingEnvironment_) != 0)
                    throw std::runtime_error("Cannot restore caller floating-point environment");
                scratch_[id].runRange(*prepared, *beta, order_, first, last, *output);
            } catch (...) { error = std::current_exception(); }
            lock.lock();
            if (error && !failure_) failure_ = error;
            if (--pending_ == 0) finished_.notify_one();
        }
    }

    void startTeam(int users) {
        users_ = users;
        teamSize_ = std::min(users, requestedThreads_);
        if (std::fegetenv(&floatingEnvironment_) != 0)
            throw std::runtime_error("Cannot capture caller floating-point environment");
        scratch_.reserve(teamSize_);
        for (int id = 0; id < teamSize_; ++id) scratch_.emplace_back(channels_);
        workers_.reserve(teamSize_ - 1);
        try {
            for (int id = 1; id < teamSize_; ++id)
                workers_.emplace_back([this, id] { work(id); });
        } catch (...) {
            {
                std::lock_guard<std::mutex> lock(mutex_);
                stop_ = true;
            }
            start_.notify_all();
            for (std::thread& worker : workers_) if (worker.joinable()) worker.join();
            throw;
        }
    }

public:
    Evaluator(int channels, int threads) : channels_(channels), requestedThreads_(threads), order_(channels) {}
    void initialize(int users) {
        if (scratch_.empty()) startTeam(users);
        else if (users != users_) throw std::runtime_error("Pool user count mismatch");
    }
    Evaluator(const Evaluator&) = delete;
    Evaluator& operator=(const Evaluator&) = delete;
    ~Evaluator() {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            stop_ = true;
        }
        start_.notify_all();
        for (std::thread& worker : workers_) if (worker.joinable()) worker.join();
    }

    void run(const Prepared& prepared, const std::vector<double>& beta, State& out,
             const Clock::time_point* cutoff = nullptr, bool cacheOptional = false) {
        DA_PROFILE_SCOPE(Evaluate);
        const Instance& a = prepared.data;
        if (scratch_.empty()) startTeam(a.users);
        out.beta = beta;
        out.pi.assign(a.users, -infinity);
        out.h.assign(a.users * a.rates, -infinity);
        out.q.assign(a.users * a.channels, -infinity);
        std::iota(order_.begin(), order_.end(), 0);
        std::sort(order_.begin(), order_.end(), [&beta](int x, int y) {
            return beta[x] < beta[y] || (beta[x] == beta[y] && x < y);
        });
        if (cutoff && teamSize_ != 1)
            throw std::runtime_error("Deadline-aware evaluation requires one thread");
        if (teamSize_ == 1) {
            if (cacheOptional) optionalRows_.resize(a.users, a.rates, a.channels);
            scratch_[0].runRange(prepared, beta, order_, 0, a.users, out, cutoff,
                                 cacheOptional ? &optionalRows_ : nullptr);
        } else {
            {
                std::lock_guard<std::mutex> lock(mutex_);
                prepared_ = &prepared;
                beta_ = &beta;
                output_ = &out;
                failure_ = nullptr;
                pending_ = teamSize_ - 1;
                ++generation_;
            }
            start_.notify_all();
            std::exception_ptr mainFailure;
            try {
                scratch_[0].runRange(prepared, beta, order_, 0, a.users / teamSize_, out);
            } catch (...) { mainFailure = std::current_exception(); }
            std::unique_lock<std::mutex> lock(mutex_);
            finished_.wait(lock, [&] { return pending_ == 0; });
            const std::exception_ptr error = mainFailure ? mainFailure : failure_;
            if (error) std::rethrow_exception(error);
        }
        finishObjective(beta, out);
    }

    void runOptionalUpdate(const Prepared& prepared, const State& previous,
                           const std::vector<double>& beta, int channel,
                           State& out, const Clock::time_point* cutoff,
                           bool incremental) {
        DA_PROFILE_SCOPE(Evaluate);
        const auto& a = prepared.data;
        const int m = a.channels, nr = a.rates;
        out.beta = beta;

        // Only the chosen price can move in the sorted order, and it can
        // only move to the right. Ties still use the channel index.
        if (!incremental) {
            auto old = std::find(order_.begin(), order_.end(), channel);
            auto less = [&beta](int x, int y) {
                return beta[x] < beta[y] || (beta[x] == beta[y] && x < y);
            };
            auto next = std::upper_bound(old + 1, order_.end(), channel, less);
            std::rotate(old, old + 1, next);
        }

        for (int i = 0; i < a.users; ++i) {
            if (cutoff && (i & 3) == 0 && Clock::now() >= *cutoff)
                throw DeadlineExpired{};
            const int highest = a.maxRate[i * m + channel];
            const bool unaffected = highest == 0 ||
                prepared.utility[i * nr + highest - 1] <= previous.beta[channel];
            if (unaffected) {
                out.pi[i] = previous.pi[i];
                std::copy_n(previous.h.data() + i * nr, nr, out.h.data() + i * nr);
                std::copy_n(previous.q.data() + i * m, m, out.q.data() + i * m);
            } else if (incremental) {
                scratch_[0].updateOptionalUser(prepared, previous, beta, i, channel,
                                               out, optionalRows_);
            } else {
                scratch_[0].optionalUser(prepared, beta, i, order_, out);
            }
        }
        finishObjective(beta, out);
    }

private:
    static void finishObjective(const std::vector<double>& beta, State& out) {
        long double total = 0.0L;
        for (double price : beta) total += price;
        for (double price : out.pi) {
            if (!std::isfinite(price))
                throw std::runtime_error("No finite user-price completion exists");
            total += price;
        }
        out.objective = static_cast<double>(total);
    }
};

double bound(const State& state, int user, int channel, int channels) {
    const double excluding = state.q[user * channels + channel];
    return excluding == -infinity ? infinity : std::max(0.0, state.pi[user] - excluding);
}

struct SingleChoice {
    int channel = -1;
    double step = 0.0, gain = 0.0;
};

SingleChoice chooseSingle(const Prepared& prepared, const State& state,
                          bool commonStep, double tolerance,
                          const Clock::time_point* cutoff = nullptr, bool* interrupted = nullptr) {
    DA_PROFILE_SCOPE(Single);
    const int n = prepared.data.users, m = prepared.data.channels;
    SingleChoice best;
    for (int l = 0; l < m; ++l) {
        // Discard a partial channel search; never take a different update.
        if (cutoff && (l&3)==0 && Clock::now() >= *cutoff) {
            if (interrupted) *interrupted=true;
            return SingleChoice{};
        }
        int count = 0, infiniteCount = 0;
        double smallest = infinity, largest = 0.0, second = 0.0;
        long double finiteSum = 0.0L;
        for (int i = 0; i < n; ++i) {
            const double e = bound(state, i, l, m);
            if (e <= tolerance) continue;
            ++count;
            smallest = std::min(smallest, e);
            if (!std::isfinite(e)) { ++infiniteCount; continue; }
            finiteSum += e;
            if (e >= largest) { second = largest; largest = e; }
            else if (e > second) second = e;
        }
        if (infiniteCount >= 2)
            throw std::runtime_error("Two users require the same channel in every feasible subset; primal LP infeasible");
        if (count < 2) continue;
        const double step = commonStep ? smallest : (infiniteCount ? largest : second);
        const double gain = commonStep ? step * (count - 1)
            : static_cast<double>(finiteSum - (infiniteCount ? 0.0L : largest));
        if (std::isfinite(step) && step > tolerance && gain > tolerance && gain > best.gain) {
            best.channel = l;
            best.step = step;
            best.gain = gain;
        }
    }
    return best;
}

// This path is only enabled for Group 1, so all bounds are finite.
SingleChoice chooseSingleTiled(const Prepared& prepared, const State& state,
                               double tolerance, const Clock::time_point* cutoff,
                               bool& interrupted) {
    DA_PROFILE_SCOPE(Single);
    struct Score {
        long double sum = 0.0L;
        double largest = 0.0;
        double second = 0.0;
    };
    constexpr int width = 4;
    const int m = prepared.data.channels, n = prepared.data.users;
    SingleChoice best;
    for (int base = 0; base < m; base += width) {
        if (cutoff && Clock::now() >= *cutoff) {
            interrupted = true;
            return {};
        }
        std::array<Score, width> scores{};
        const int count = std::min(width, m - base);
        for (int i = 0; i < n; ++i) {
            const double pi = state.pi[i];
            const double* q = state.q.data() + i * m + base;
            for (int offset = 0; offset < count; ++offset) {
                const double amount = pi - q[offset];
                if (amount <= tolerance) continue;
                auto& score = scores[offset];
                score.sum += amount;
                if (amount >= score.largest) {
                    score.second = score.largest;
                    score.largest = amount;
                } else if (amount > score.second) {
                    score.second = amount;
                }
            }
        }
        for (int offset = 0; offset < count; ++offset) {
            const auto& score = scores[offset];
            const double gain = static_cast<double>(score.sum - score.largest);
            if (score.second > tolerance && gain > tolerance && gain > best.gain)
                best = {base + offset, score.second, gain};
        }
    }
    return best;
}

bool flowStep(const Prepared& prepared, const State& state, bool budgets,
              const Options& options, double tolerance, std::vector<double>& step, std::vector<double>& capacity, std::vector<double>& remaining) {
    DA_PROFILE_SCOPE(Flow);
    const Instance& a = prepared.data;
    const int n = a.users, m = a.channels, nr = a.rates;
    capacity.assign(n, 0.0);
    const double large = prepared.finiteCap * options.budgetScale;
    for (int i = 0; i < n; ++i) {
        if (budgets) {
            double largest = 0.0;
            for (int l = 0; l < m; ++l)
                largest = std::max(largest, std::min(prepared.finiteCap, bound(state, i, l, m)));
            // This is an explicit default policy, not a uniquely prescribed
            // budget rule: the largest exact bound, capped at finiteCap.
            capacity[i] = largest * options.budgetScale;
        } else {
            double inactive = -infinity;
            for (int r = 0; r < nr; ++r) {
                const double h = state.h[i * nr + r];
                if (h != -infinity && state.pi[i] - h > tolerance)
                    inactive = std::max(inactive, h);
            }
            if (inactive != -infinity) capacity[i] = state.pi[i] - inactive;
            else capacity[i] = a.demand[i] == 0.0 ? std::max(0.0, state.pi[i]) : large;
        }
    }
    const double supply = std::accumulate(capacity.begin(), capacity.end(), 0.0);
    if (!(supply > tolerance) || !std::isfinite(supply)) return false;
    const double flowTolerance = std::max(1e-14, std::min(1e-10, tolerance * 0.01));
    // Experimental direct blocking flow. Source-channel arcs all have
    // capacity supply=sum_i capacity[i] and therefore do not couple users
    // in exact arithmetic. The existing head-insertion Dinic traversal visits
    // channels and users in descending index order. Fill in that same order.
    //
    // Retain the actual per-channel source capacity and epsilon tests rather
    // than assuming an infinite source in floating-point arithmetic.
    remaining = capacity;
    step.assign(m, 0.0);
    double totalFlow = 0.0;
    for (int l = m - 1; l >= 0; --l) {
        double sourceRemaining = supply;
        for (int i = n - 1; i >= 0; --i) {
            if (sourceRemaining <= flowTolerance) break;
            if (capacity[i] <= tolerance || remaining[i] <= flowTolerance)
                continue;
            const double e = bound(state, i, l, m);
            if (e <= tolerance || (budgets && e < capacity[i])) continue;
            const double arcCapacity = budgets ? capacity[i] : std::min(e, capacity[i]);
            if (arcCapacity <= flowTolerance) continue;
            const double sent = std::min(sourceRemaining,
                std::min(arcCapacity, remaining[i]));
            if (sent <= flowTolerance) continue;
            remaining[i] = std::max(0.0, remaining[i] - sent);
            sourceRemaining = std::max(0.0, sourceRemaining - sent);
            step[l] = std::max(step[l], sent);
            totalFlow += sent;
        }
    }
    if (totalFlow <= flowTolerance) return false;
    return std::any_of(step.begin(), step.end(), [flowTolerance](double x) { return x > flowTolerance; });
}

} // namespace

// Owned immutable input and input-derived tables. Scratch persists but every
// solve creates a fresh optimization state by overwriting all prices/values.
struct WarmBackend {
    Instance instance;
    Prepared prepared;
    State current, trial;
    std::vector<double> prices, steps, capacity, remaining;
    Evaluator evaluator;
    unsigned tuning = 0;
    const int threads;
    WarmBackend(const Instance& in, int threads)
        : instance(in), prepared(instance), evaluator(instance.channels, threads), threads(threads) {
        evaluator.initialize(instance.users);
        prices.reserve(instance.channels);
        steps.reserve(instance.channels);
        capacity.reserve(instance.users); remaining.reserve(instance.users);
        prices.assign(instance.channels,0.0);
        evaluator.run(prepared,prices,current); evaluator.run(prepared,prices,trial);
    }
};
WarmBackend* createWarmBackend(const Instance& in, int threads) {
    if (threads < 1) throw std::invalid_argument("Invalid prepared CPU thread count");
    return new WarmBackend(in, threads);
}
void destroyWarmBackend(WarmBackend* context) { delete context; }

void configureGroupOneTuning(WarmBackend* context, unsigned tuning) {
    if (tuning > 7 || !context || context->threads != 1 ||
        std::any_of(context->instance.demand.begin(), context->instance.demand.end(),
                    [](double demand) { return demand != 0.0; }))
        throw std::invalid_argument("Group 1 tuning requires a single-thread zero-demand context");
    context->tuning = tuning;
}

DualResult solveWarmBackend(WarmBackend* context, Variant variant, const Options& options, const std::vector<double>* seed, const ComputeClock::time_point* budgetStart, BackendMetrics* metrics) {
    if (!context) throw std::invalid_argument("Null prepared CPU dual context");
    const Instance& instance = context->instance;
    const Clock::time_point entered = Clock::now();
    const Clock::time_point started = budgetStart ? *budgetStart : entered;
    if (options.maxIterations < 0 || options.maxMilliseconds < 0.0 ||
        !std::isfinite(options.maxMilliseconds) ||
        options.improvementTolerance < 0.0 || !std::isfinite(options.improvementTolerance) ||
        options.budgetScale <= 0.0 || !std::isfinite(options.budgetScale))
        throw std::invalid_argument("Invalid dual-solver options");

    const Prepared& prepared = context->prepared;
    Evaluator& evaluator = context->evaluator;
    State& current = context->current;
    State& trial = context->trial;
    std::vector<double>& prices = context->prices;
    std::vector<double>& steps = context->steps;
    if (seed) { if (seed->size()!=std::size_t(instance.channels)) throw std::invalid_argument("Seed dimensions"); prices=*seed; } else prices.assign(instance.channels, 0.0);
    steps.clear();
    const auto tuning = variant == Variant::SingleIndividual ? context->tuning : 0;
    const bool tiled = (tuning & 1) != 0;
    const bool incremental = (tuning & 4) != 0;
    const bool reuse = incremental || (tuning & 2) != 0;
    evaluator.run(prepared, prices, current, nullptr, incremental);
    const auto stateReady=Clock::now();
    if(metrics) metrics->statePreparationMs=std::chrono::duration<double,std::milli>(stateReady-entered).count();
    DualResult result;
    const bool useFlow = variant == Variant::FlowDelta || variant == Variant::FlowBudget;
    const Clock::time_point absoluteCutoff = started + std::chrono::duration_cast<Clock::duration>(
        std::chrono::duration<double,std::milli>(options.maxMilliseconds));
    const Clock::time_point* cutoff = options.maxMilliseconds>0 ? &absoluteCutoff : nullptr;
    for (int iteration = 0; iteration < options.maxIterations; ++iteration) {
        if (options.maxMilliseconds > 0.0 &&
            std::chrono::duration<double, std::milli>(Clock::now() - started).count() >= options.maxMilliseconds) {
            result.timeLimit = true;
            break;
        }
        const double tolerance = std::max(options.improvementTolerance,
            16.0 * std::numeric_limits<double>::epsilon() * std::max(1.0, std::abs(current.objective)));
        bool accepted = false, acceptedFlow = false;
        if (useFlow && flowStep(prepared, current, variant == Variant::FlowBudget, options, tolerance, steps, context->capacity, context->remaining)) {
            prices = current.beta;
            for (int l = 0; l < instance.channels; ++l) prices[l] += steps[l];
            evaluator.run(prepared, prices, trial);
            if (current.objective - trial.objective > tolerance) {
                accepted = true;
                acceptedFlow = true;
            }
        }
        if (!accepted) {
            // Flow variants use a documented exact-single-channel fallback.
            // A maximum flow may have zero net improvement; no claim of
            // global stationarity follows when these updates all stall.
            bool interrupted=false;
            const SingleChoice choice = tiled
                ? chooseSingleTiled(prepared, current, tolerance, cutoff, interrupted)
                : chooseSingle(prepared, current, variant == Variant::SingleCommon,
                               tolerance, cutoff, &interrupted);
            if (interrupted) { result.timeLimit=true; break; }
            if (choice.channel >= 0) {
                prices = current.beta;
                prices[choice.channel] += choice.step;
                try {
                    if (reuse)
                        evaluator.runOptionalUpdate(prepared, current, prices, choice.channel,
                                                    trial, cutoff, incremental);
                    else
                        evaluator.run(prepared, prices, trial, cutoff);
                }
                catch (const DeadlineExpired&) { result.timeLimit=true; break; }
                accepted = current.objective - trial.objective > tolerance;
            }
        }
        if (!accepted) {
            result.stalled = true;
            break;
        }
        std::swap(current, trial);
        ++result.iterations;
        result.flowUpdates += acceptedFlow;
    }
    if(metrics) metrics->updateMs=std::chrono::duration<double,std::milli>(Clock::now()-stateReady).count();
    result.beta = current.beta;
    result.pi = current.pi;
    result.rateValue = current.h;
    result.objective = current.objective;
    return result;
}

} // namespace da
