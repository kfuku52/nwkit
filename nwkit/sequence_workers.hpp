// A synchronous team for native tree traversals. The calling thread is lane 0.
// No worker accesses Python objects or outlives its owning category worker.
#pragma once
#include <cmath>
#include <condition_variable>
#include <cstddef>
#include <exception>
#include <functional>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <vector>

namespace nwkit {
class SequenceWorkers {
    std::mutex mutex;
    std::condition_variable ready, finished;
    std::vector<std::thread> threads;
    std::size_t generation = 0, active = 0;
    bool stopping = false;
    std::function<void(std::size_t)> work;
    std::exception_ptr failure;

    void loop(std::size_t lane) {
        std::size_t previous = 0;
        std::unique_lock<std::mutex> lock(mutex);
        for (;;) {
            ready.wait(lock, [&]{ return stopping || generation != previous; });
            if (stopping) return;
            previous = generation;
            lock.unlock();
            execute(lane);
            lock.lock();
            if (--active == 0) finished.notify_one();
        }
    }

    void execute(std::size_t lane) {
        try {
            work(lane);
        } catch (...) {
            std::lock_guard<std::mutex> lock(mutex);
            if (!failure) failure = std::current_exception();
        }
    }

    void stop() {
        {
            std::lock_guard<std::mutex> lock(mutex);
            stopping = true;
        }
        ready.notify_all();
        for (auto& thread : threads) thread.join();
    }

public:
    explicit SequenceWorkers(std::size_t count) {
        try {
            for (std::size_t i = 1; i < count; ++i)
                threads.emplace_back([this, i]{ loop(i); });
        } catch (...) {
            stop();
            throw;
        }
    }

    ~SequenceWorkers() { stop(); }
    std::size_t size() const { return threads.size() + 1; }

    template<class Function>
    void run(Function function) {
        // All references captured by the operation remain live until every
        // lane returns, including when a subtree reports an exception.
        std::unique_lock<std::mutex> lock(mutex);
        if (work) throw std::logic_error("Concurrent use of a sequence team.");
        work = function;
        failure = nullptr;
        active = threads.size();
        ++generation;
        ready.notify_all();
        lock.unlock();
        execute(0);
        lock.lock();
        finished.wait(lock, [&]{ return active == 0; });
        work = nullptr;
        if (failure) std::rethrow_exception(failure);
    }
};

// Each lane has a private matrix scratch space in the Cython BLAS callback.
using Tables = void (*)(int, std::size_t, const double*, const double*,
                        const double*, double*, int);

// For DNA, one call to a general matrix product per edge costs more than
// the product itself. Accumulate four parent states together, in eigenvalue
// order, with the same transposed output layout as the BLAS path.
inline void dna_tables(int, std::size_t count, const double* left, const double* right,
                       const double* factors, double* output, int derivative) {
    for (std::size_t edge = 0; edge < count; ++edge, factors += 4, output += 16) {
        double result[16] = {};
        for (int k = 0; k < 4; ++k) {
            for (int parent = 0; parent < 4; ++parent) {
                const auto value = left[parent*4+k] * factors[k];
                for (int child = 0; child < 4; ++child) {
                    auto& element = result[child*4+parent];
#if defined(FP_FAST_FMA) || defined(__ARM_FEATURE_FMA) || defined(__FMA__)
                    element = std::fma(value, right[k*4+child], element);
#else
                    element += value * right[k*4+child];
#endif
                }
            }
        }
        if (!derivative) {
            for (int i = 0; i < 4; ++i) result[i*5] += 1.;
            for (auto& element : result) if (element < 0.) element = 0.;
        }
        for (int i = 0; i < 16; ++i) output[i] = result[i];
    }
}

inline void transition_batch(SequenceWorkers* team, Tables build, int n,
                             std::size_t count, const double* left, const double* right,
                             const double* factors, double* output, int derivative) {
    if (n == 4) build = dna_tables;
    if (!team || count*n*n < 16384) {
        build(n, count, left, right, factors, output, derivative);
        return;
    }
    team->run([&](std::size_t lane) {
        const auto first = count*lane/team->size();
        const auto end = count*(lane+1)/team->size();
        build(n, end-first, left, right, factors+first*n,
              output+first*n*n, derivative);
    });
}

// The spectral contraction is independent on each edge. The same team
// finishes the category without nesting a second thread pool.
using Scores = void (*)(int, std::ptrdiff_t, double, const double*, const double*,
                        const double*, const double*, const double*, const double*, double*);

inline void score_batch(SequenceWorkers* team, Scores score, int n, std::size_t count,
                        double rate, const double* lengths, const double* adjoint,
                        const double* left, const double* right, const double* eigen,
                        const double* directions, double* output) {
    if (!team || count < 8) {
        score(n, count, rate, lengths, adjoint, left, right, eigen, directions, output);
        return;
    }
    team->run([&](std::size_t lane) {
        const auto first = count*lane/team->size();
        const auto end = count*(lane+1)/team->size();
        score(n, end-first, rate, lengths+first, adjoint+first*n*n,
              left, right, eigen, directions, output+first*3);
    });
}
}
