// SPDX-License-Identifier: MIT

#pragma once

#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <functional>
#include <mutex>
#include <thread>
#include <vector>

namespace delaunay32::detail {

// A deduplicated input point. `lift` caches the squared distance from the
// bounds' minimum corner when it fits the narrow predicates.
struct Site {
    std::int32_t x = 0;
    std::int32_t y = 0;
    std::uint32_t original = 0;
    std::uint32_t lift = 0;
};

// Twice the signed area of abc: positive when counterclockwise.
inline std::int64_t orient(const Site& a, const Site& b, const Site& c) {
    return (std::int64_t{b.x} - a.x) * (std::int64_t{c.y} - a.y) -
           (std::int64_t{b.y} - a.y) * (std::int64_t{c.x} - a.x);
}

inline bool opposite_signs(std::int64_t a, std::int64_t b) {
    return (a > 0 && b < 0) || (a < 0 && b > 0);
}

// Lexicographic order by x, then y.
inline bool xy_less(const Site& a, const Site& b) {
    return a.x != b.x ? a.x < b.x : a.y < b.y;
}

// Internal control-flow signal used to retry a valid triangulation through the
// growable serial allocator. Keeping this distinct from allocation failures and
// other runtime errors ensures that only fixed-arena exhaustion is recovered.
class ParallelEdgeArenaExhausted final : public std::exception {
public:
    const char* what() const noexcept override {
        return "parallel edge arena exhausted";
    }
};

class ThreadBarrier {
public:
    explicit ThreadBarrier(std::size_t participants)
        : participants_(participants) {}

    bool wait() {
        std::unique_lock<std::mutex> lock(mutex_);
        if (aborted_) {
            return false;
        }
        const std::size_t generation = generation_;
        if (++arrived_ == participants_) {
            arrived_ = 0;
            ++generation_;
            condition_.notify_all();
            return true;
        }
        condition_.wait(lock, [&] {
            return aborted_ || generation_ != generation;
        });
        return !aborted_;
    }

    void abort() {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            aborted_ = true;
        }
        condition_.notify_all();
    }

private:
    const std::size_t participants_;
    std::size_t arrived_ = 0;
    std::size_t generation_ = 0;
    bool aborted_ = false;
    std::mutex mutex_;
    std::condition_variable condition_;
};

// A triangulation uses the same workers for radix sorting, topology, and
// export. Each run publishes one operation and wakes only the requested
// prefix of worker indices; index zero always runs on the calling thread.
class WorkerTeam {
public:
    explicit WorkerTeam(std::size_t thread_count);
    ~WorkerTeam();

    WorkerTeam(const WorkerTeam&) = delete;
    WorkerTeam& operator=(const WorkerTeam&) = delete;

    void run(
        std::size_t active_threads,
        const std::function<void(std::size_t)>& operation);

private:
    void stop();
    void worker_loop(std::size_t index);

    const std::size_t thread_count_;
    std::vector<std::thread> workers_;
    std::function<void(std::size_t)> operation_;
    std::size_t active_threads_ = 1;
    std::size_t completed_workers_ = 0;
    std::size_t generation_ = 0;
    bool stopping_ = false;
    std::exception_ptr first_exception_;
    std::mutex mutex_;
    std::condition_variable start_;
    std::condition_variable complete_;
};

}  // namespace delaunay32::detail
