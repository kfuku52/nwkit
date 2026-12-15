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

// The last (usually longest) edges can require many more doublings.
// Pull edges dynamically and reuse one stack per lane. Matrices are in
// column-major order, as in the pruning kernel.
inline void double_edges(SequenceWorkers* team, Gemm gemm, int n, Index count,
                         const Index* steps, const double* base, const double* adj,
                         double* output) {
    std::atomic<Index> next{count};
    const int size = n*n;
    auto work = [&](std::size_t) {
        std::vector<double> scratch;
        for (;;) {
            const auto i = next.fetch_sub(1, std::memory_order_relaxed) - 1;
            if (i < 0) return;
            const auto depth = steps[i];
            const auto* p = base + i*size;
            auto* dest = output + i*size;
            if (!depth) {
                std::copy_n(adj ? adj+i*size : p, size, dest);
                continue;
            }
            const auto needed = std::size_t(adj ? depth : 1)*size;
            if (scratch.size() < needed) scratch.resize(needed);
            if (!adj) {
                for (auto k = depth; k; --k) {
                    auto* target = k%2 ? dest : scratch.data();
                    gemm(n, n, 0, p, p, target);
                    p = target;
                }
                continue;
            }
            // Reverse through P -> P P using G -> P.T G + G P.T.
            for (Index j = 1; j < depth; ++j) {
                auto* target = scratch.data() + (j-1)*size;
                gemm(n, n, 0, p, p, target);
                p = target;
            }
            const auto* g = adj + i*size;
            for (auto k = depth; k; --k) {
                auto* target = k%2 ? dest : scratch.data() + (depth-1)*size;
                p = k == 1 ? base + i*size : scratch.data() + (k-2)*size;
                gemm(n, n, 1, p, g, target);
                gemm(n, n, 2, g, p, target);
                g = target;
            }
        }
    };
    if (team && count >= 8) team->run(work);
    else work(0);
}

struct Workspace {
    // Each inside lane initializes its own rows, avoiding a serial zero-fill.
    std::unique_ptr<double[]> partial, message, scale, norm, adj;
    std::size_t capacity = 0, slots = 0;
    int states = 0;
    void swap(Workspace& other) noexcept { std::swap(*this, other); }
    void resize(std::size_t rows, std::size_t live, int n) {
        if (states != n) {
            slots = capacity = 0;
            states = n;
        }
        if (slots < live) {
            // A DNA row's partial is cheap to reconstruct from the two
            // child messages and stored norm during the reverse pass.
            scale.reset(new double[live]);
            if (n == 4) partial.reset(new double[live*n]);
            adj.reset();
            slots = live;
        }
        if (rows <= capacity) return;
        // Invalidate the old capacity even if a later allocation throws.
        capacity = 0;
        if (n != 4) partial.reset(new double[rows*n]);
        message.reset(new double[rows*n]);
        norm.reset(new double[rows]);
        capacity = rows;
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
        std::size_t slot = 0;
        std::size_t width() const { return end - begin; }
        std::size_t local(std::size_t row) const { return slot + (row - begin); }
        template<int N>
        std::size_t partial(std::size_t row) const { return N == 4 ? local(row) : row; }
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

    std::size_t live = 0;

    // A serial postorder only needs the left child's own rows while
    // processing the right subtree. Its descendants' slots are free.
    // Reverse postorder has the same lifetimes in reverse. Give each
    // independently scheduled subtree a disjoint region for both passes.
    void layout(std::size_t first, std::size_t end) {
        nodes[end-1].slot = live;
        for (auto j = end; j > first; --j) {
            const auto& node = nodes[j-1];
            const auto next = node.slot + node.width();
            live = std::max(live, next);
            if (node.tip) continue;
            auto& right = nodes[j-2];
            auto& left = nodes[right.first-1];
            left.slot = next;
            right.slot = next + left.width();
        }
    }

    void partition(std::size_t lanes) {
        if (lanes <= 1) {
            layout(0, nodes.size());
            return;
        }
        // Leave several independent jobs per lane on large trees. Limit
        // the connecting work (up to one row per site per connecting node).
        const auto average = (rows.size()+lanes-1)/lanes;
        const auto target = std::min(average + average/8,
                                     std::max(average/8, root.size()*8));
        auto end = nodes.size();
        while (end > 0) {
            auto& node = nodes[end-1];
            const auto size = node.end - nodes[node.first].begin;
            if (node.tip || size <= target) {
                layout(node.first, end);
                forest.push_back({node.first, end});
                end = node.first;
            } else {
                node.slot = live;
                live += node.width();
                if (!trunk.empty() && trunk.back().first == end)
                    --trunk.back().first;
                else
                    trunk.push_back({end-1, end});
                --end;
            }
        }
        if (states >= 60) {
            // Schedule costly codon subtrees first. A long terminal job
            // otherwise stalls the other lanes before the connecting nodes.
            auto cost = [&](Range r) {
                return nodes[r.end-1].end - nodes[r.first].begin;
            };
            std::sort(forest.begin(), forest.end(), [&](Range a, Range b) {
                return cost(a) > cost(b);
            });
        }
        // Batch tiny side branches on highly asymmetric trees.
        std::size_t load = 0;
        batches.push_back(0);
        for (std::size_t j = 0; j < forest.size(); ++j) {
            const auto& range = forest[j];
            load += nodes[range.end-1].end - nodes[range.first].begin;
            if (load >= target/(states >= 60 ? 8 : 2) || j+1 == forest.size()) {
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
        input += (transpose ? node.slot : node.partial<N>(node.begin))*N;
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
                std::fill_n(w.scale.get()+node.slot, node.width(), 0.);
            } else {
                const auto& right = nodes[index-1];
                const auto& left = nodes[right.first-1];
                for (auto id = node.begin; id < node.end; ++id) {
                    double* v = w.partial.get()+node.partial<N>(id)*N;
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
                    w.scale[node.local(id)] = w.scale[left.local(row.left())]
                        + w.scale[right.local(row.right())] + std::log(peak);
                }
            }
            if (node.edge >= 0)
                project<N>(node, matrices + slots[node.edge]*N*N,
                           w.partial.get(), w.message.get());
        }
    }

    // A transition-matrix adjoint is shared by all substitution parameters,
    // or by all four mapping integrals. Each edge belongs to exactly one lane.
    template<int N>
    void matrix_gradient(const Node& node, Workspace& w, const double* adj,
                         double* gradient) const {
        auto* target = gradient + node.edge*N*N;
        const auto* incoming = adj + node.slot*N;
        if (!node.tip) {
            gemm(N, int(node.width()), 2, incoming, w.partial.get()+node.begin*N, target);
            return;
        }
        for (auto j = node.begin; j < node.end; ++j, incoming += N) {
            auto mask = rows[j].key;
            for (int k = 0; mask; ++k, mask >>= 1)
                if (mask & 1U)
                    for (int i = 0; i < N; ++i)
                        target[k*N+i] += incoming[i];
        }
    }

    template<int N>
    void outside(const double* matrices, const double* derivatives, const Index* slots,
                 Workspace& w, double* adj, double* gradient, Range range) const {
        // Reverse differentiation of the class DAG. Accumulate all parent
        // contributions before visiting a child.
        for (auto index = range.end; index > range.first; --index) {
            const auto& node = nodes[index-1];
            if (node.edge >= 0 && (node.tip || N != 4)) {
                const auto offset = slots[node.edge]*N*N;
                // The parent has consumed both child messages. Reuse the
                // message for dP/dt times the partial, then the partial for
                // the incoming adjoint after applying the transposed matrix.
                if (derivatives) {
                    project<N>(node, derivatives+offset, w.partial.get(), w.message.get());
                    double score = 0.;
                    for (std::size_t j = 0; j < node.width()*N; ++j)
                        score += adj[node.slot*N+j] * w.message[node.begin*N+j];
                    gradient[node.edge] += score;
                } else {
                    matrix_gradient<N>(node, w, adj, gradient);
                }
                if (node.tip) continue;
                project<N>(node, matrices+offset, adj, w.partial.get(), true);
            }
            // Each child has a single parent. Clear child adjoints here,
            // in parallel, before adding that parent's contributions.
            const auto& right = nodes[index-2];
            const auto& left = nodes[right.first-1];
            std::fill_n(adj+left.slot*N, left.width()*N, 0.);
            std::fill_n(adj+right.slot*N, right.width()*N, 0.);
            // DNA: contract the derivative and transpose directly into the
            // row's edge score and child adjoints, without materializing
            // either projection for the whole node.
            double score = 0.;
            for (auto id = node.begin; id < node.end; ++id) {
                const auto& row = rows[id];
                const auto* a = w.message.get()+row.left()*N;
                const auto* b = w.message.get()+row.right()*N;
                const auto* g = adj+node.local(id)*N;
                double incoming_dna[4] = {};
                const auto* incoming = g;
                if (node.edge >= 0) {
                    if constexpr (N == 4) {
                        const auto offset = slots[node.edge]*16;
                        double slope[4] = {};
                        for (int j = 0; j < 4; ++j) {
                            const auto partial = a[j]*b[j] / w.norm[id];
                            for (int i = 0; i < 4; ++i) {
                                slope[i] += partial * derivatives[offset+j*4+i];
                                incoming_dna[i] += g[j] * matrices[offset+i*4+j];
                            }
                        }
                        for (int i = 0; i < 4; ++i) score += g[i]*slope[i];
                        incoming = incoming_dna;
                    } else {
                        incoming = w.partial.get()+id*N;
                    }
                }
                for (int i = 0; i < N; ++i) {
                    const double scaled = incoming[i] / w.norm[id];
                    adj[left.local(row.left())*N+i] += scaled * b[i];
                    adj[right.local(row.right())*N+i] += scaled * a[i];
                }
            }
            if (N == 4 && node.edge >= 0) gradient[node.edge] += score;
        }
    }

    template<int N>
    void run(const double* matrices, const double* derivatives, const Index* slots,
             const double* pi, double* logp, const double* mass, double* gradient,
             Workspace& w, bool reuse, SequenceWorkers* team) const {
        if (!reuse) {
            w.resize(rows.size(), live, N);
            traverse(team, false, [&](Range range) {
                inside<N>(matrices, slots, w, range);
            });
        }
        auto& adj = w.adj;
        if (mass) {
            if (!adj) adj.reset(new double[w.slots*N]);
            std::fill_n(adj.get()+nodes.back().slot*N, nodes.back().width()*N, 0.);
        }
        for (std::size_t p = 0; p < root.size(); ++p) {
            const auto id = root[p];
            const auto slot = nodes.back().local(id);
            double total = 0.;
            const auto* partial = w.partial.get() + nodes.back().partial<N>(id)*N;
            for (int i = 0; i < N; ++i) total += pi[i] * partial[i];
            if (!reuse) logp[p] = std::log(total) + w.scale[slot];
            if (mass)
                for (int i = 0; i < N; ++i) adj[slot*N+i] += mass[p] * pi[i] / total;
        }
        if (mass)
            traverse(team, true, [&](Range range) {
                outside<N>(matrices, derivatives, slots, w, adj.get(), gradient, range);
            });
    }

public:
    SiteBlock(const Index* order, Index count, const std::uint64_t* masks,
              Index tips, Index sites, Index alphabet, Gemm blas, std::size_t lanes) : states(alphabet), gemm(blas) {
        if (states != 4 && states != 20 && (states < 60 || states > 63))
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
    std::size_t live_rows() const { return live; }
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
        else if (states == 60)
            run<60>(matrices, derivatives, slots, pi, logp, mass, gradient, w, reuse, team);
        else if (states == 61)
            run<61>(matrices, derivatives, slots, pi, logp, mass, gradient, w, reuse, team);
        else if (states == 62)
            run<62>(matrices, derivatives, slots, pi, logp, mass, gradient, w, reuse, team);
        else
            run<63>(matrices, derivatives, slots, pi, logp, mass, gradient, w, reuse, team);
    }
};
}
