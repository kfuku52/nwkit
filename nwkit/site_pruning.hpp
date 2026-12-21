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
    std::vector<Workspace> lanes;
    std::vector<double> matrices, gradient, weights, base, projections;
    std::vector<Index> depths;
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

// One lane owns a tile's transitions and adjoints. Only the three ML
// scores or four expectations on each edge survive a reverse traversal.
using Product = void (*)(int, int, int, int, const double*, const double*, double*);

struct CodonTask {
    Tables build = nullptr;
    Scores score = nullptr;
    Product product = nullptr;
    const double *left = nullptr, *right = nullptr, *lengths = nullptr, *eigen = nullptr;
    const double *directions = nullptr, *factors = nullptr, *powers = nullptr;
    const Index* steps = nullptr;
    double rate = 0.;
    double* result = nullptr;

    void prepare(int n, const std::vector<Index>& edges, Workspace& w, Gemm gemm) const {
        const auto count = edges.size(), size = count*n*n;
        if (w.matrices.size() < size) w.matrices.resize(size);
        if (result) {
            if (w.gradient.size() < size) w.gradient.resize(size);
            std::fill_n(w.gradient.data(), size, 0.);
        }
        if (!steps) {
            for (std::size_t j = 0; j < count; ++j)
                build(n, 1, left, right, factors+edges[j]*n, w.matrices.data()+j*n*n, 0);
            return;
        }
        // Gather the short-interval Poisson weights in local edge order.
        if (w.depths.size() < count) {
            w.depths.resize(count);
            w.weights.resize(count*19);
            w.projections.resize(count*76);
        }
        if (w.base.size() < size) w.base.resize(size);
        for (std::size_t j = 0; j < count; ++j) {
            w.depths[j] = steps[edges[j]];
            std::copy_n(factors+edges[j]*19, 19, w.weights.data()+j*19);
        }
        product(count, n*n, 19, 0, w.weights.data(), powers, w.base.data());
        double_edges(nullptr, gemm, n, count, w.depths.data(), w.base.data(), nullptr, w.matrices.data());
    }

    void finish(int n, const std::vector<Index>& edges, Workspace& w, Gemm gemm) const {
        const auto count = edges.size();
        if (!steps) {
            for (std::size_t j = 0; j < count; ++j) {
                const auto edge = edges[j];
                double values[3];
                score(n, 1, rate, lengths+edge, w.gradient.data()+j*n*n,
                      left, right, eigen, directions, values);
                for (int k = 0; k < 3; ++k) result[edge*3+k] += values[k];
            }
            return;
        }
        // Transition storage is dead. Reuse it for the short-interval
        // adjoints, then project all directions with a single product.
        double_edges(nullptr, gemm, n, count, w.depths.data(), w.base.data(),
                     w.gradient.data(), w.matrices.data());
        product(count, 76, n*n, 1, w.matrices.data(), directions, w.projections.data());
        for (std::size_t j = 0; j < count; ++j)
            for (int k = 0; k < 4; ++k) {
                double sum = 0.;
                for (int i = 0; i < 19; ++i)
                    sum += w.weights[j*19+i] * w.projections[j*76+i*4+k];
                result[edges[j]*4+k] += sum;
            }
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
            if (node.edge == input_edge) continue;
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
            if (node.edge == input_edge) continue;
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

    // A tile is a local postorder. Its input edges refer to messages from
    // other tiles, kept in a compact checkpoint array between sweeps.
    static constexpr Index input_edge = -2;
    struct Input { std::size_t row, offset, width; };
    std::vector<Input> inputs;
    std::vector<Index> edges, local_slots;
    std::size_t boundary = 0, level = 0, retained = 0;
    std::vector<std::unique_ptr<SiteBlock>> tiles;
    std::vector<std::vector<SiteBlock*>> levels;

    SiteBlock(Index alphabet, Gemm blas) : states(alphabet), gemm(blas) {}

    void split(std::size_t budget) {
        // Cut by compressed row count, independent of tree depth and CPU
        // count. A cut subtree becomes a single input in its parent's tile.
        const auto count = nodes.size();
        std::vector<std::size_t> parent(count), weights(count), active(count, 1);
        std::vector<SiteBlock*> owner(count);
        for (std::size_t j = 0; j < count; ++j) {
            const auto& node = nodes[j];
            weights[j] = node.width();
            if (!node.tip) {
                const auto a = nodes[j-1].first-1, b = j-1;
                parent[a] = parent[b] = j;
                active[j] += active[a] + active[b];
                weights[j] += weights[a] + weights[b];
            }
            // Also cap dense transition storage on low-diversity subtrees.
            if (weights[j] >= budget || active[j] >= 96 || j+1 == count) {
                tiles.emplace_back(new SiteBlock(states, gemm));
                owner[j] = tiles.back().get();
                active[j] = 0;
                weights[j] = node.width();
            }
        }
        for (auto j = count; j-- > 0;)
            if (!owner[j]) owner[j] = owner[parent[j]];

        for (std::size_t j = 0; j < count; ++j) {
            auto& tile = *owner[j];
            const auto& node = nodes[j];
            const auto begin = tile.rows.size();
            auto first = tile.nodes.size();
            if (node.tip) {
                tile.rows.insert(tile.rows.end(), rows.begin()+node.begin, rows.begin()+node.end);
            } else {
                const auto& right = tile.nodes.back();
                const auto& left = tile.nodes[right.first-1];
                first = left.first;
                const auto a = nodes[nodes[j-1].first-1].begin - left.begin;
                const auto b = nodes[j-1].begin - right.begin;
                for (auto id = node.begin; id < node.end; ++id)
                    tile.rows.push_back({(std::uint64_t(rows[id].left()-a) << 32) | (rows[id].right()-b)});
            }
            auto local = node.edge;
            if (local >= 0) {
                local = Index(tile.edges.size());
                tile.local_slots.push_back(local);
                tile.edges.push_back(node.edge);
            }
            tile.nodes.push_back({local, begin, tile.rows.size(), first, node.tip, begin});
            if (j+1 != count && owner[j] != owner[parent[j]]) {
                auto& next = *owner[parent[j]];
                next.level = std::max(next.level, tile.level+1);
                tile.boundary = retained;
                retained += node.width();
                const auto row = next.rows.size();
                next.inputs.push_back({row, tile.boundary, node.width()});
                next.rows.resize(row+node.width());
                next.nodes.push_back({input_edge, row, next.rows.size(), next.nodes.size(), true, row});
            }
        }
        auto& top = *tiles.back();
        for (auto id : root)
            top.root.push_back(id - nodes.back().begin + top.nodes.back().begin);
        levels.resize(top.level+1);
        for (auto& tile : tiles) {
            tile->live = tile->rows.size();
            levels[tile->level].push_back(tile.get());
        }
        for (auto& tasks : levels)
            std::sort(tasks.begin(), tasks.end(), [](auto* a, auto* b) {
                return a->live > b->live;
            });
        std::vector<Row>().swap(rows);
    }

    template<int N>
    void tile_sweep(const CodonTask& task, const double* pi,
                    double* logp, const double* mass, Workspace& scratch,
                    SequenceWorkers* team, double* checkpoints) const {
        const auto lanes = team ? team->size() : 1;
        if (scratch.lanes.size() < lanes) scratch.lanes.resize(lanes);
        auto* scales = checkpoints + retained*N;
        auto visit = [&](const SiteBlock& tile, Workspace& w) {
            w.resize(tile.live, tile.live, N);
            if (!tile.edges.empty()) task.prepare(N, tile.edges, w, gemm);
            auto* matrices = w.matrices.data();
            auto* gradient = w.gradient.data();
            auto* slots = tile.local_slots.data();
            for (const auto& input : tile.inputs) {
                std::copy_n(checkpoints+input.offset*N, input.width*N, w.message.get()+input.row*N);
                std::copy_n(scales+input.offset, input.width, w.scale.get()+input.row);
            }
            const auto& node = tile.nodes.back();
            const Range range{0, tile.nodes.size()};
            if (node.edge < 0) {
                tile.run<N>(matrices, nullptr, slots, pi, logp, mass, gradient, w, false, nullptr);
            } else {
                // Only local partials are rematerialized on the return
                // sweep. The entire tile fits in a single lane's workspace.
                tile.inside<N>(matrices, slots, w, range);
                if (!mass) {
                    std::copy_n(w.message.get()+node.begin*N, node.width()*N, checkpoints+tile.boundary*N);
                    std::copy_n(w.scale.get()+node.begin, node.width(), scales+tile.boundary);
                    return;
                }
                if (!w.adj) w.adj.reset(new double[w.slots*N]);
                std::copy_n(checkpoints+tile.boundary*N, node.width()*N, w.adj.get()+node.slot*N);
                tile.outside<N>(matrices, nullptr, slots, w, w.adj.get(), gradient, range);
            }
            if (mass && !tile.edges.empty()) task.finish(N, tile.edges, w, gemm);
            // Each input has one parent. Once consumed, replace its
            // forward message with the adjoint for the child tile.
            if (mass)
                for (const auto& input : tile.inputs)
                    std::copy_n(w.adj.get()+input.row*N, input.width*N, checkpoints+input.offset*N);
        };
        for (std::size_t i = 0; i < levels.size(); ++i) {
            const auto& tasks = levels[mass ? levels.size()-1-i : i];
            if (!team || tasks.size() <= 1) {
                for (auto* task : tasks) visit(*task, scratch.lanes[0]);
                continue;
            }
            std::atomic<std::size_t> next{0};
            team->run([&](std::size_t lane) {
                for (;;) {
                    const auto j = next.fetch_add(1, std::memory_order_relaxed);
                    if (j >= tasks.size()) break;
                    visit(*tasks[j], scratch.lanes[lane]);
                }
            });
        }
    }

public:
    SiteBlock(const Index* order, Index count, const std::uint64_t* masks,
              Index tips, Index sites, Index alphabet, Gemm blas, std::size_t lanes, std::size_t tile_rows) : states(alphabet), gemm(blas) {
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
        if (tile_rows) {
            if (states < 60) throw std::invalid_argument("Only codon blocks support tiling.");
            split(tile_rows);
        } else partition(lanes);
    }

    std::size_t size() const { return nodes.back().end; }
    std::size_t checkpoint_size() const { return retained*(states+1); }
    std::size_t live_rows() const { return live; }
    void codon_sweep(const CodonTask& task, const double* pi, double* logp,
                     const double* mass, Workspace& w, SequenceWorkers* team,
                     double* checkpoints) const {
        if (tiles.empty()) throw std::invalid_argument("Missing codon tiles.");
        if (states == 60) tile_sweep<60>(task, pi, logp, mass, w, team, checkpoints);
        else if (states == 61) tile_sweep<61>(task, pi, logp, mass, w, team, checkpoints);
        else if (states == 62) tile_sweep<62>(task, pi, logp, mass, w, team, checkpoints);
        else tile_sweep<63>(task, pi, logp, mass, w, team, checkpoints);
    }

    void evaluate(const double* matrices, const double* derivatives, const Index* slots,
                  Index unique, const double* pi, double* logp, const double* mass,
                  double* gradient, Workspace& w, bool reuse, SequenceWorkers* team) const {
        if (!tiles.empty()) throw std::invalid_argument("Tiled blocks require a codon sweep.");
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
