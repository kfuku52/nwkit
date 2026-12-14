// Subtree pattern classes and scaled likelihoods adapted from aioi 26e6209a,
// src/sequence/{fixed_model_pattern_classes.hpp,likelihood.cpp}.
// Copyright (c) 2026 aioi contributors. MIT license, see LICENSE.aioi.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace nwkit {
using Index = std::ptrdiff_t;

using Gemm = void (*)(int, int, int, const double*, const double*, double*);

struct Workspace {
    std::vector<double> partial, message, scale, norm;
    void resize(std::size_t rows, int n) {
        partial.resize(rows*n);
        message.resize(rows*n);
        scale.resize(rows);
        norm.resize(rows);
    }
};

// Each class represents all sites with identical observations below this
// node. Child rows are global within one block. The topology and classes
// remain immutable across all rate categories and all optimizer calls.
class SiteBlock {
    struct Row {
        std::size_t left, right;
        std::uint64_t mask;
    };
    struct Node {
        Index edge;
        std::size_t begin, end;
        bool tip;
    };
    std::vector<Node> nodes;
    std::vector<Row> rows;
    std::vector<std::size_t> root;
    Index states;

    Gemm gemm;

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
        for (std::size_t p = 0; p < count; ++p, input += N, output += N) {
            if (node.tip) {
                const auto mask = rows[node.begin+p].mask;
                if (!(mask & (mask-1))) {
                    int state = 0;
                    while (!((mask >> state) & 1U)) ++state;
                    std::copy_n(matrix+state*N, N, output);
                    continue;
                }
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
    void inside(const double* matrices, const Index* slots, const double* pi,
                double* logp, Workspace& w) const {
        w.resize(rows.size(), N);
        for (const auto& node : nodes) {
            for (auto id = node.begin; id < node.end; ++id) {
                double* v = w.partial.data()+id*N;
                const auto& row = rows[id];
                if (node.tip) {
                    for (int i = 0; i < N; ++i)
                        v[i] = (row.mask >> i) & 1U;
                } else {
                    const double* a = w.message.data()+row.left*N;
                    const double* b = w.message.data()+row.right*N;
                    double peak = 0.;
                    for (int i = 0; i < N; ++i) {
                        v[i] = a[i] * b[i];
                        peak = std::max(peak, v[i]);
                    }
                    if (!(peak > 0.))
                        throw std::domain_error("Sequence likelihood underflow in a subtree.");
                    w.norm[id] = peak;
                    for (int i = 0; i < N; ++i) v[i] /= peak;
                    w.scale[id] = w.scale[row.left] + w.scale[row.right] + std::log(peak);
                }
            }
            if (node.edge >= 0)
                project<N>(node, matrices + slots[node.edge]*N*N,
                           w.partial.data(), w.message.data());
        }
        for (std::size_t p = 0; p < root.size(); ++p) {
            const auto* v = w.partial.data()+root[p]*N;
            double total = 0.;
            for (int i = 0; i < N; ++i) total += v[i] * pi[i];
            logp[p] = std::log(total) + w.scale[root[p]];
        }
    }

    template<int N>
    void outside(const double* matrices, const double* derivatives, const Index* slots,
                 const double* pi, const double* mass, Workspace& w, double* gradient) const {
        // Reverse differentiation of the class DAG. The scale cancels in
        // log P. Accumulate all parent contributions before visiting a child.
        std::vector<double> adj(rows.size()*N);
        for (std::size_t p = 0; p < root.size(); ++p) {
            const auto id = root[p];
            double total = 0.;
            for (int i = 0; i < N; ++i) total += pi[i] * w.partial[id*N+i];
            for (int i = 0; i < N; ++i) adj[id*N+i] += mass[p] * pi[i] / total;
        }
        for (auto it = nodes.rbegin(); it != nodes.rend(); ++it) {
            const auto& node = *it;
            if (node.edge >= 0) {
                const auto offset = slots[node.edge]*N*N;
                // The parent has consumed both child messages. Reuse the
                // message for dP/dt times the partial, then the partial for
                // the incoming adjoint after applying the transposed matrix.
                project<N>(node, derivatives+offset, w.partial.data(), w.message.data());
                double score = 0.;
                for (auto j = node.begin*N; j < node.end*N; ++j)
                    score += adj[j] * w.message[j];
                gradient[node.edge] += score;
                if (node.tip) continue;
                project<N>(node, matrices+offset, adj.data(), w.partial.data(), true);
            }
            for (auto id = node.begin; id < node.end; ++id) {
                const auto& row = rows[id];
                const auto* incoming = (node.edge < 0 ? adj.data() : w.partial.data())+id*N;
                for (int i = 0; i < N; ++i) {
                    const double scaled = incoming[i] / w.norm[id];
                    adj[row.left*N+i] += scaled * w.message[row.right*N+i];
                    adj[row.right*N+i] += scaled * w.message[row.left*N+i];
                }
            }
        }
    }

public:
    SiteBlock(const Index* order, Index count, const std::uint64_t* masks,
              Index tips, Index sites, Index alphabet, Gemm blas) : states(alphabet), gemm(blas) {
        if (states != 4 && states != 20 && states != 61)
            throw std::invalid_argument("Invalid sequence alphabet.");
        // Postorder triples: (edge, left, right), or (edge, -1, taxon).
        std::vector<std::vector<std::size_t>> classes(count);
        std::vector<bool> seen(count);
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
                if (placed.second) rows.push_back({a,b,mask});
                dest[p] = placed.first->second;
            }
            nodes.push_back({edge == count-1 ? -1 : edge, begin, rows.size(), tip});
            if (!tip) {
                std::vector<std::size_t>().swap(classes[left]);
                std::vector<std::size_t>().swap(classes[right]);
            }
        }
        root.swap(classes.back());
    }

    std::size_t size() const { return rows.size(); }
    void evaluate(const double* matrices, const double* derivatives, const Index* slots,
                  Index unique, const double* pi, double* logp, const double* mass,
                  double* gradient, Workspace& w, bool reuse) const {
        for (std::size_t i = 0; i+1 < nodes.size(); ++i)
            if (slots[i] < 0 || slots[i] >= unique)
                throw std::invalid_argument("Invalid sequence matrix slot.");
        if (!reuse) {
            if (states == 4) inside<4>(matrices, slots, pi, logp, w);
            else if (states == 20) inside<20>(matrices, slots, pi, logp, w);
            else inside<61>(matrices, slots, pi, logp, w);
        }
        if (!mass) return;
        if (states == 4) outside<4>(matrices, derivatives, slots, pi, mass, w, gradient);
        else if (states == 20) outside<20>(matrices, derivatives, slots, pi, mass, w, gradient);
        else outside<61>(matrices, derivatives, slots, pi, mass, w, gradient);
    }
};
}
