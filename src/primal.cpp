#include "da.hpp"
#include "timer.hpp"
#include "profile.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>
#include <queue>
#include <set>
#include <stdexcept>
#include <utility>

namespace da {
namespace {

int requiredChannels(const Instance& in, int user, int rate) {
    if (in.demand[user] == 0.0) return 0;
    const double n = std::ceil(in.demand[user] / in.rate[rate]);
    return n > in.channels ? in.channels + 1 : static_cast<int>(n);
}

Allocation emptyAllocation(const Instance& in) {
    Allocation out;
    out.rateByUser.assign(in.users, -1);
    out.userByChannel.assign(in.channels, -1);
    return out;
}

// Integral successive shortest augmenting paths. Initial forward costs are
// nonnegative. Potentials maintain nonnegative reduced costs on reachable
// residual arcs, including reverse arcs after a reservation is reassigned.
class ReservationFlow {
public:
    struct Edge { int to, reverse, capacity; double cost; };
    explicit ReservationFlow(int n) : edges_(n) {}

    void reserve(int node, int count) { edges_[node].reserve(count); }

    void add(int from, int to, int capacity, double cost) {
        const int f = static_cast<int>(edges_[from].size());
        const int r = static_cast<int>(edges_[to].size());
        edges_[from].push_back(Edge{to, r, capacity, cost});
        edges_[to].push_back(Edge{from, f, 0, -cost});
    }

    int send(int source, int sink, int requested) {
        DA_PROFILE_SCOPE(MinCost);
        const int n = static_cast<int>(edges_.size());
        const double inf = std::numeric_limits<double>::infinity();
        std::vector<double> potential(n, 0.0), distance(n);
        std::vector<int> parentNode(n), parentEdge(n);
        std::vector<unsigned char> used(n);
        int flow = 0;
        while (flow < requested) {
            std::fill(distance.begin(), distance.end(), inf);
            std::fill(parentNode.begin(), parentNode.end(), -1);
            std::fill(used.begin(), used.end(), 0);
            distance[source] = 0.0;
            // These networks have at most users+channels+2 nodes. A dense
            // Dijkstra selection avoids a heap and repeated heap allocation.
            for (int scan = 0; scan < n; ++scan) {
                int u = -1;
                for (int v = 0; v < n; ++v)
                    if (!used[v] && (u < 0 || distance[v] < distance[u] ||
                        (v == sink && distance[v] == distance[u]))) u = v;
                if (u < 0 || !std::isfinite(distance[u])) break;
                used[u] = 1;
                // Once the sink is finalized, its shortest augmenting path
                // is known. Prefer it among equal keys and avoid settling
                // nodes which cannot improve this augmentation.
                if (u == sink) break;
                for (int e = 0; e < static_cast<int>(edges_[u].size()); ++e) {
                    const Edge& arc = edges_[u][e];
                    if (arc.capacity == 0 || used[arc.to]) continue;
                    // Roundoff can make a mathematically zero reduced cost
                    // slightly negative. Projection preserves Dijkstra's
                    // nonnegative-cost invariant at machine precision.
                    const double reduced = std::max(0.0,
                        arc.cost + potential[u] - potential[arc.to]);
                    const double candidate = distance[u] + reduced;
                    if (candidate < distance[arc.to]) {
                        distance[arc.to] = candidate;
                        parentNode[arc.to] = u;
                        parentEdge[arc.to] = e;
                    }
                }
            }
            if (parentNode[sink] < 0) break;
            const double sinkDistance = distance[sink];
            // A truncated Dijkstra does not finalize distances above the
            // sink key. Capping every potential increment at that key,
            // including unreachable nodes, preserves nonnegative reduced
            // costs on ALL residual arcs. For a settled tail u, relaxation
            // gives h(v)<=h(u)+c'(u,v); an unsettled tail has h(u)=sinkDistance
            // and every h(v)<=sinkDistance. Reverse path arcs become zero.
            for (int v = 0; v < n; ++v)
                potential[v] += std::min(distance[v], sinkDistance);
            int amount = requested - flow;
            for (int v = sink; v != source; v = parentNode[v])
                amount = std::min(amount,
                    edges_[parentNode[v]][parentEdge[v]].capacity);
            for (int v = sink; v != source; v = parentNode[v]) {
                Edge& arc = edges_[parentNode[v]][parentEdge[v]];
                arc.capacity -= amount;
                edges_[v][arc.reverse].capacity += amount;
            }
            flow += amount;
        }
        return flow;
    }

    const std::vector<Edge>& outgoing(int node) const { return edges_[node]; }

private:
    std::vector<std::vector<Edge> > edges_;
};

struct CandidateRate {
    int rate;
    double prioritySlack, rawSlack, utility;
};

struct CandidateVector {
    double cost = 0.0;
    int rankSum = 0;
    std::vector<int> positions;
};

struct LaterCandidate {
    bool operator()(const CandidateVector& a, const CandidateVector& b) const {
        if (a.cost != b.cost) return a.cost > b.cost;
        if (a.rankSum != b.rankSum) return a.rankSum > b.rankSum;
        return a.positions > b.positions;
    }
};

} // namespace

Allocation allocateFixedRates(const Instance& in,
                              const std::vector<int>& rateByUser) {
    DA_PROFILE_SCOPE(FixedRate);
    Allocation out = emptyAllocation(in);
    if (rateByUser.size() != static_cast<std::size_t>(in.users))
        throw std::invalid_argument("fixed-rate vector has wrong length");
    out.rateByUser = rateByUser;
    const int I = in.users, L = in.channels;
    std::vector<double> utility(I, 0.0), bestUtility(L, 0.0);
    std::vector<int> bestUser(L, -1), mandatoryUsers, required;
    int totalRequired = 0;
    for (int i = 0; i < I; ++i) {
        const int r = rateByUser[i];
        if (r < -1 || r >= in.rates)
            throw std::invalid_argument("fixed-rate vector contains invalid rate");
        if (r < 0) {
            if (in.demand[i] > 0.0) return emptyAllocation(in);
            continue;
        }
        utility[i] = in.weight[i] * in.rate[r];
        int count = 0;
        for (int l = 0; l < L; ++l) {
            if (in.maxRate[i * L + l] < r + 1) continue;
            ++count;
            if (utility[i] > bestUtility[l]) {
                bestUtility[l] = utility[i]; bestUser[l] = i;
            }
        }
        // Such a zero-demand selection is absent from the SEP model's PAIRS.
        // It is equivalent to leaving the user unserved, so normalize it.
        if (count == 0 && in.demand[i] == 0.0) out.rateByUser[i] = -1;
        if (in.demand[i] > 0.0) {
            const int need = requiredChannels(in, i, r);
            if (count < need || need > L - totalRequired) return emptyAllocation(in);
            mandatoryUsers.push_back(i); required.push_back(need);
            totalRequired += need;
        }
    }

    if (totalRequired > 0) {
        const int M = static_cast<int>(mandatoryUsers.size());
        const int source = 0, channelStart = 1 + M, sink = channelStart + L;
        ReservationFlow flow(sink + 1);
        flow.reserve(source, M);
        flow.reserve(sink, L);
        for (int l = 0; l < L; ++l) {
            flow.reserve(channelStart + l, M + 1);
            flow.add(channelStart + l, sink, 1, 0.0);
        }
        for (int j = 0; j < M; ++j) {
            const int i = mandatoryUsers[j], node = j + 1;
            flow.reserve(node, L + 1);
            flow.add(source, node, required[j], 0.0);
            for (int l = 0; l < L; ++l)
                if (in.maxRate[i * L + l] >= rateByUser[i] + 1)
                    flow.add(node, channelStart + l, 1,
                             std::max(0.0, bestUtility[l] - utility[i]));
        }
        if (flow.send(source, sink, totalRequired) != totalRequired)
            return emptyAllocation(in);
        for (int j = 0; j < M; ++j)
            for (const ReservationFlow::Edge& edge : flow.outgoing(j + 1))
                if (edge.to >= channelStart && edge.to < channelStart + L &&
                    edge.capacity == 0)
                    out.userByChannel[edge.to - channelStart] = mandatoryUsers[j];
    }

    for (int l = 0; l < L; ++l) {
        if (out.userByChannel[l] < 0) out.userByChannel[l] = bestUser[l];
        if (out.userByChannel[l] >= 0)
            out.objective += utility[out.userByChannel[l]];
    }
    out.feasible = true;
    return out;
}

} // namespace da
