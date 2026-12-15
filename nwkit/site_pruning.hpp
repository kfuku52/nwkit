// Subtree pattern classes and scaled likelihoods adapted from aioi 26e6209a,
// src/sequence/{fixed_model_pattern_classes.hpp,likelihood.cpp}.
// Copyright (c) 2026 aioi contributors. MIT license, see LICENSE.aioi.
#pragma once
#include "sequence_workers.hpp"
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

namespace nwkit {
using Index = std::ptrdiff_t;

using Gemm = void (*)(int, int, int, const double*, const double*, double*);

struct Workspace {
    // Each inside lane initializes its own rows, avoiding a serial zero-fill.
    std::unique_ptr<double[]> partial, message, scale, norm, adj;
    std::size_t capacity = 0;
    int states = 0;
    void swap(Workspace& other) noexcept { std::swap(*this, other); }
    void resize(std::size_t rows, int n) {
        if (states == n && rows <= capacity) return;
        // Invalidate the old capacity even if a later allocation throws.
        capacity = 0;
        adj.reset();
        partial.reset(new double[rows*n]);
        message.reset(new double[rows*n]);
        scale.reset(new double[rows]);
        norm.reset(new double[rows]);
        capacity = rows;
        states = n;
    }
};

// Each class represents all sites with identical observations below this
// node. Child rows are global within one block. The topology and classes
// remain immutable across all rate categories and all optimizer calls.
class SiteBlock {
    struct Row {
        // Keep the deduplication key itself. A tip stores a state mask,
        // an internal node stores two checked 32-bit child row indices.
        std::uint64_t key;
        std::size_t left() const { return key >> 32; }
        std::size_t right() const { return std::uint32_t(key); }
    };
    struct Node {
        Index edge;
        std::size_t begin, end, first;
        bool tip;
    };
    std::vector<Node> nodes;
    std::vector<Row> rows;
    std::vector<std::size_t> root;
    Index states;

    Gemm gemm;

    // Split postorder into disjoint subtrees and the nodes connecting them.
    // Each subtree owns complete rows, messages and edge scores. Only the
    // connecting nodes need to run after (or, in reverse, before) the team.
    struct Range { std::size_t first, end; };
    std::vector<Range> forest, trunk;
    std::vector<std::size_t> batches;

    void partition(std::size_t lanes) {
        if (lanes <= 1) return;
        // Leave several independent jobs per lane on large trees. Limit
        // the connecting work (up to one row per site per connecting node).
        const auto average = (rows.size()+lanes-1)/lanes;
        const auto target = std::min(average + average/8,
                                     std::max(average/8, root.size()*8));
        auto end = nodes.size();
        while (end > 0) {
            const auto& node = nodes[end-1];
            const auto size = node.end - nodes[node.first].begin;
            if (node.tip || size <= target) {
                forest.push_back({node.first, end});
                end = node.first;
            } else {
                if (!trunk.empty() && trunk.back().first == end)
                    --trunk.back().first;
                else
                    trunk.push_back({end-1, end});
                --end;
            }
        }
        // Batch tiny side branches on highly asymmetric trees.
        std::size_t load = 0;
        batches.push_back(0);
        for (std::size_t j = 0; j < forest.size(); ++j) {
            const auto& range = forest[j];
            load += nodes[range.end-1].end - nodes[range.first].begin;
            if (load >= target/2 || j+1 == forest.size()) {
                batches.push_back(j+1);
                load = 0;
            }
        }
    }

    template<class Function>
    void traverse(SequenceWorkers* team, bool reverse, Function visit) const {
        if (!team || forest.size() < 2) {
            visit(Range{0, nodes.size()});
            return;
        }
        if (reverse)
            for (const auto& range : trunk) visit(range);
        std::atomic<std::size_t> next{0};
        team->run([&](std::size_t) {
            for (;;) {
                const auto batch = next.fetch_add(1, std::memory_order_relaxed);
                if (batch+1 >= batches.size()) break;
                for (auto j = batches[batch]; j < batches[batch+1]; ++j)
                    visit(forest[j]);
            }
        });
        if (!reverse)
            for (auto it = trunk.rbegin(); it != trunk.rend(); ++it) visit(*it);
    }

    // A contiguous row of a transposed table is a parent-state vector.
    // DNA and sparse tip masks benefit from a simple vectorized loop.
    // Batch dense amino-acid and codon projections via SciPy's BLAS.
    template<int N>
    void project(const Node& node, const double* matrix, const double* input,
                 double* output, bool transpose = false) const {
        const auto count = node.end - node.begin;
        input += node.begin*N;
        output += node.begin*N;
        if (N > 4 && !node.tip && count >= 4) {
            gemm(N, int(count), transpose, matrix, input, output);
            return;
        }
        if (N == 4 && !node.tip) {
            // Dense DNA partials. Keep all four accumulators in registers
            // and retain the original summation order for each state.
            for (std::size_t p = 0; p < count; ++p, input += N, output += N) {
                double sum[4] = {};
                for (int j = 0; j < 4; ++j)
                    for (int i = 0; i < 4; ++i)
                        sum[i] += input[j] * matrix[transpose ? i*4+j : j*4+i];
                std::copy_n(sum, 4, output);
            }
            return;
        }
        for (std::size_t p = 0; p < count; ++p, input += N, output += N) {
            if (node.tip) {
                // Tip partials are binary. Sum the selected columns in
                // state order without materializing a dense indicator row.
                auto mask = rows[node.begin+p].key;
                int state = 0;
                while (!(mask & 1U)) { mask >>= 1; ++state; }
                std::copy_n(matrix+state*N, N, output);
                while (mask >>= 1) {
                    ++state;
                    if (mask & 1U)
                        for (int i = 0; i < N; ++i)
                            output[i] += matrix[state*N+i];
                }
                continue;
            }
            std::fill_n(output, N, 0.);
            for (int j = 0; j < N; ++j) {
                if (input[j] == 0.) continue;
                for (int i = 0; i < N; ++i)
                    output[i] += input[j] * matrix[transpose ? i*N+j : j*N+i];
            }
        }
    }

    template<int N>
    void inside(const double* matrices, const Index* slots,
                Workspace& w, Range range) const {
        for (auto index = range.first; index < range.end; ++index) {
            const auto& node = nodes[index];
            if (node.tip) {
                std::fill(w.scale.get()+node.begin, w.scale.get()+node.end, 0.);
            } else {
                for (auto id = node.begin; id < node.end; ++id) {
                    double* v = w.partial.get()+id*N;
                    const auto& row = rows[id];
                    const double* a = w.message.get()+row.left()*N;
                    const double* b = w.message.get()+row.right()*N;
                    double peak = 0.;
                    for (int i = 0; i < N; ++i) {
                        v[i] = a[i] * b[i];
                        peak = std::max(peak, v[i]);
                    }
                    if (!(peak > 0.))
                        throw std::domain_error("Sequence likelihood underflow in a subtree.");
                    w.norm[id] = peak;
                    for (int i = 0; i < N; ++i) v[i] /= peak;
                    w.scale[id] = w.scale[row.left()] + w.scale[row.right()] + std::log(peak);
                }
            }
            if (node.edge >= 0)
                project<N>(node, matrices + slots[node.edge]*N*N,
                           w.partial.get(), w.message.get());
        }
    }

    template<int N>
    void outside(const double* matrices, const double* derivatives, const Index* slots,
                 Workspace& w, double* adj, double* gradient, Range range) const {
        // Reverse differentiation of the class DAG. Accumulate all parent
        // contributions before visiting a child.
        for (auto index = range.end; index > range.first; --index) {
            const auto& node = nodes[index-1];
            if (node.edge >= 0) {
                const auto offset = slots[node.edge]*N*N;
                // The parent has consumed both child messages. Reuse the
                // message for dP/dt times the partial, then the partial for
                // the incoming adjoint after applying the transposed matrix.
                project<N>(node, derivatives+offset, w.partial.get(), w.message.get());
                double score = 0.;
                for (auto j = node.begin*N; j < node.end*N; ++j)
                    score += adj[j] * w.message[j];
                gradient[node.edge] += score;
                if (node.tip) continue;
                project<N>(node, matrices+offset, adj, w.partial.get(), true);
            }
            // Each child has a single parent. Clear child adjoints here,
            // in parallel, before adding that parent's contributions.
            const auto& right = nodes[index-2];
            const auto& left = nodes[right.first-1];
            std::fill(adj+left.begin*N, adj+left.end*N, 0.);
            std::fill(adj+right.begin*N, adj+right.end*N, 0.);
            for (auto id = node.begin; id < node.end; ++id) {
                const auto& row = rows[id];
                const auto* incoming = (node.edge < 0 ? adj : w.partial.get())+id*N;
                for (int i = 0; i < N; ++i) {
                    const double scaled = incoming[i] / w.norm[id];
                    adj[row.left()*N+i] += scaled * w.message[row.right()*N+i];
                    adj[row.right()*N+i] += scaled * w.message[row.left()*N+i];
                }
            }
        }
    }

    template<int N>
    void run(const double* matrices, const double* derivatives, const Index* slots,
             const double* pi, double* logp, const double* mass, double* gradient,
             Workspace& w, bool reuse, SequenceWorkers* team) const {
        if (!reuse) {
            w.resize(rows.size(), N);
            traverse(team, false, [&](Range range) {
                inside<N>(matrices, slots, w, range);
            });
        }
        auto& adj = w.adj;
        if (mass) {
            if (!adj) adj.reset(new double[w.capacity*N]);
            std::fill(adj.get()+nodes.back().begin*N, adj.get()+rows.size()*N, 0.);
        }
        for (std::size_t p = 0; p < root.size(); ++p) {
            const auto id = root[p];
            double total = 0.;
            for (int i = 0; i < N; ++i) total += pi[i] * w.partial[id*N+i];
            if (!reuse) logp[p] = std::log(total) + w.scale[id];
            if (mass)
                for (int i = 0; i < N; ++i) adj[id*N+i] += mass[p] * pi[i] / total;
        }
        if (mass)
            traverse(team, true, [&](Range range) {
                outside<N>(matrices, derivatives, slots, w, adj.get(), gradient, range);
            });
    }

public:
    SiteBlock(const Index* order, Index count, const std::uint64_t* masks,
              Index tips, Index sites, Index alphabet, Gemm blas, std::size_t lanes) : states(alphabet), gemm(blas) {
        if (states != 4 && states != 20 && states != 61)
            throw std::invalid_argument("Invalid sequence alphabet.");
        // Postorder triples: (edge, left, right), or (edge, -1, taxon).
        std::vector<std::vector<std::size_t>> classes(count);
        std::vector<bool> seen(count);
        std::vector<std::size_t> stack;
        std::unordered_map<std::uint64_t, std::size_t> lookup;
        lookup.reserve(sites);
        for (Index j = 0; j < count; ++j) {
            const Index edge = order[3*j], left = order[3*j+1], right = order[3*j+2];
            if (edge < 0 || edge >= count || seen[edge] ||
                (j == count-1) != (edge == count-1))
                throw std::invalid_argument("Invalid sequence node.");
            seen[edge] = true;
            const bool tip = left == -1;
            if (right < 0 || (tip ? right >= tips :
                left < 0 || left >= count || right >= count || left == right ||
                classes[left].empty() || classes[right].empty()))
                throw std::invalid_argument("Invalid sequence child.");
            const auto begin = rows.size();
            auto& dest = classes[edge];
            dest.resize(sites);
            lookup.clear();
            for (Index p = 0; p < sites; ++p) {
                const auto a = tip ? 0 : classes[left][p];
                const auto b = tip ? 0 : classes[right][p];
                const auto mask = tip ? masks[right*sites+p] : 0;
                if (tip && (mask == 0 || (mask >> states) != 0))
                    throw std::invalid_argument("Invalid sequence state mask.");
                const auto key = tip ? mask : (std::uint64_t(a) << 32) | b;
                if (rows.size() >= UINT32_MAX)
                    throw std::length_error("Too many subtree pattern classes.");
                const auto placed = lookup.emplace(key, rows.size());
                if (placed.second) rows.push_back({key});
                dest[p] = placed.first->second;
            }
            // Contiguous subtrees require strict depth-first postorder.
            auto first = nodes.size();
            if (!tip) {
                if (stack.size() < 2 || nodes[stack.back()].edge != right ||
                    nodes[stack[stack.size()-2]].edge != left)
                    throw std::invalid_argument("Invalid sequence postorder.");
                stack.pop_back();
                first = nodes[stack.back()].first;
                stack.pop_back();
            }
            stack.push_back(nodes.size());
            nodes.push_back({edge == count-1 ? -1 : edge, begin, rows.size(), first, tip});
            if (!tip) {
                std::vector<std::size_t>().swap(classes[left]);
                std::vector<std::size_t>().swap(classes[right]);
            }
        }
        if (stack.size() != 1)
            throw std::invalid_argument("Disconnected sequence tree.");
        root.swap(classes.back());
        partition(lanes);
    }

    std::size_t size() const { return rows.size(); }
    void evaluate(const double* matrices, const double* derivatives, const Index* slots,
                  Index unique, const double* pi, double* logp, const double* mass,
                  double* gradient, Workspace& w, bool reuse, SequenceWorkers* team) const {
        for (std::size_t i = 0; i+1 < nodes.size(); ++i)
            if (slots[i] < 0 || slots[i] >= unique)
                throw std::invalid_argument("Invalid sequence matrix slot.");
        if (states == 4)
            run<4>(matrices, derivatives, slots, pi, logp, mass, gradient, w, reuse, team);
        else if (states == 20)
            run<20>(matrices, derivatives, slots, pi, logp, mass, gradient, w, reuse, team);
        else
            run<61>(matrices, derivatives, slots, pi, logp, mass, gradient, w, reuse, team);
    }
};
}
