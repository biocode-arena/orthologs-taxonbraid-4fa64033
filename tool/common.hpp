#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <tuple>
#include <utility>
#include <vector>

using u32 = uint32_t;
using u64 = uint64_t;
using Clock = std::chrono::steady_clock;

inline void log_stage(const char* name, Clock::time_point& previous) {
    if (!std::getenv("TAXONBRAID_STATS")) return;
    const auto now = Clock::now();
    std::cerr << "TaxonBraid " << name << ' '
              << std::chrono::duration<double>(now - previous).count() << " s\n";
    previous = now;
}

template<class Action>
void parallel_for(size_t size, unsigned threads, size_t batch, Action action) {
    if (!size) return;
    threads = std::min<size_t>(threads, (size + batch - 1) / batch);
    if (threads == 1) {
        for (size_t i = 0; i < size; ++i) action(0, i);
        return;
    }
    std::atomic<size_t> next{0};
    std::vector<std::thread> workers;
    std::vector<std::exception_ptr> errors(threads);
    auto work = [&](unsigned worker) {
        try {
            while (true) {
                size_t start = next.fetch_add(batch, std::memory_order_relaxed);
                if (start >= size) break;
                size_t end = std::min(size, start + batch);
                for (size_t i = start; i < end; ++i) action(worker, i);
            }
        } catch (...) {
            errors[worker] = std::current_exception();
            next.store(size, std::memory_order_relaxed);
        }
    };
    try {
        for (unsigned t = 1; t < threads; ++t) workers.emplace_back(work, t);
    } catch (...) {
        next.store(size, std::memory_order_relaxed);
        for (auto& thread : workers) thread.join();
        throw;
    }
    work(0);
    for (auto& thread : workers) thread.join();
    for (auto error : errors) if (error) std::rethrow_exception(error);
}

static constexpr char amino_acids[] = "ARNDCQEGHILKMFPSTWYV";
static constexpr int8_t blosum[21][21] = {
    { 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0,-1},
    {-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3,-1},
    {-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3,-1},
    {-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3,-1},
    { 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1,-1},
    {-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2,-1},
    {-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2,-1},
    { 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3,-1},
    {-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3,-1},
    {-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3,-1},
    {-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1,-1},
    {-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2,-1},
    {-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1,-1},
    {-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1,-1},
    {-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2,-1},
    { 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2,-1},
    { 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0,-1},
    {-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3,-1},
    {-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1,-1},
    { 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4,-1},
    {-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1}
};

struct Protein {
    std::string id;
    std::string seq;
    u32 genome;
    int self = 0;
};

struct Proteomes {
    std::vector<Protein> proteins;
    u32 genomes = 0;
};

inline float alignment_scale(int self_a, int self_b) {
    return 0.85f * std::sqrt(float(self_a) * float(self_b)) + 0.15f * std::max(self_a, self_b);
}

inline uint16_t quantize_ratio(float ratio) {
    return std::clamp<int>(std::lround(65535.0f * ratio), 0, 65535);
}

struct Edge {
    u32 a, b;
    float score;
    uint16_t relative_a = 65535, relative_b = 65535;
    float preference_a() const { return relative_a * (1.0f / 65535.0f); }
    float preference_b() const { return relative_b * (1.0f / 65535.0f); }
    float reciprocal() const { return std::min(relative_a, relative_b) * (1.0f / 65535.0f); }
    float one_way() const { return std::max(relative_a, relative_b) * (1.0f / 65535.0f); }
};

std::vector<Edge> homology(const Proteomes& data, unsigned threads);
std::vector<u32> infer_groups(const Proteomes& data, std::vector<Edge>& edges, unsigned threads);
