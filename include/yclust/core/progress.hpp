#pragma once

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <mutex>
#include <string>

#if defined(__unix__) || defined(__APPLE__)
#include <unistd.h>
#endif

namespace yclust {

// Lightweight, lock-free-fast-path runtime progress bar for stderr.
// - Interactive TTY (`isatty(STDERR_FILENO)`): renders an in-place `\r\033[K` visual bar at <= 5 Hz.
// - Redirected log file (`!isatty`): emits clean, non-corrupting 20%/40%/60%/80%/100% milestone lines
//   (suppressed automatically for sub-second stages so unit tests & fast passes stay crisp).
class ProgressBar {
public:
    ProgressBar(std::string label, uint64_t total, bool enabled = true)
        : label_(std::move(label)),
          total_(std::max<uint64_t>(1, total)),
          raw_total_(total),
          enabled_(enabled && total > 0),
          start_tp_(std::chrono::steady_clock::now()) {
#if defined(__unix__) || defined(__APPLE__)
        is_tty_ = enabled_ && (::isatty(STDERR_FILENO) != 0);
#else
        is_tty_ = false;
#endif
        if (is_tty_) {
            render_locked(0, /*final_line=*/false);
        }
    }

    ~ProgressBar() {
        if (enabled_ && !finished_.load(std::memory_order_relaxed) && line_active_) {
            clear_line();
        }
    }

    ProgressBar(const ProgressBar&) = delete;
    ProgressBar& operator=(const ProgressBar&) = delete;

    bool enabled() const noexcept { return enabled_; }
    bool is_tty() const noexcept { return is_tty_; }

    void add(uint64_t delta) noexcept {
        if (!enabled_ || delta == 0) return;
        const uint64_t cur = completed_.fetch_add(delta, std::memory_order_relaxed) + delta;
        maybe_render(cur);
    }

    void set(uint64_t current) noexcept {
        if (!enabled_) return;
        completed_.store(current, std::memory_order_relaxed);
        maybe_render(current);
    }

    // Clear active TTY progress line before printing an interleaved log message (e.g. `[Round ...]`).
    void clear_line() noexcept {
        if (!enabled_ || !is_tty_) return;
        std::lock_guard<std::mutex> lk(mu_);
        if (line_active_) {
            std::fputs("\r\033[K", stderr);
            std::fflush(stderr);
            line_active_ = false;
        }
    }

    // Force immediate redraw of the current bar in TTY mode (useful right after `[Round ...]` log line).
    void redraw() noexcept {
        if (!enabled_ || !is_tty_) return;
        std::lock_guard<std::mutex> lk(mu_);
        if (!finished_.load(std::memory_order_relaxed)) {
            render_locked(completed_.load(std::memory_order_relaxed), /*final_line=*/false);
        }
    }

    void finish() noexcept {
        if (!enabled_) return;
        bool expected = false;
        if (!finished_.compare_exchange_strong(expected, true)) return;

        std::lock_guard<std::mutex> lk(mu_);
        completed_.store(raw_total_, std::memory_order_relaxed);
        const double elapsed_s = elapsed_seconds();
        if (is_tty_) {
            render_locked(raw_total_, /*final_line=*/true);
        } else if (last_milestone_ > 0 || elapsed_s >= 2.0) {
            render_non_tty_milestone_locked(raw_total_, 5, elapsed_s);
        }
    }

private:
    double elapsed_seconds() const noexcept {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - start_tp_).count();
    }

    static void format_count(uint64_t v, char* buf, size_t cap) noexcept {
        if (v >= 1000000000ULL) {
            std::snprintf(buf, cap, "%.2fB", static_cast<double>(v) / 1e9);
        } else if (v >= 1000000ULL) {
            std::snprintf(buf, cap, "%.2fM", static_cast<double>(v) / 1e6);
        } else if (v >= 10000ULL) {
            std::snprintf(buf, cap, "%.1fk", static_cast<double>(v) / 1e3);
        } else {
            std::snprintf(buf, cap, "%llu", static_cast<unsigned long long>(v));
        }
    }

    static void format_duration(double sec, char* buf, size_t cap) noexcept {
        if (sec < 0.0) sec = 0.0;
        if (sec < 60.0) {
            std::snprintf(buf, cap, "%.1fs", sec);
        } else if (sec < 3600.0) {
            const int m = static_cast<int>(sec / 60.0);
            const double s = sec - m * 60.0;
            std::snprintf(buf, cap, "%dm%02.0fs", m, s);
        } else {
            const int h = static_cast<int>(sec / 3600.0);
            const int m = static_cast<int>((sec - h * 3600.0) / 60.0);
            std::snprintf(buf, cap, "%dh%02dm", h, m);
        }
    }

    void maybe_render(uint64_t cur) noexcept {
        if (finished_.load(std::memory_order_relaxed)) return;

        if (is_tty_) {
            const uint64_t now_ns = static_cast<uint64_t>(
                std::chrono::duration_cast<std::chrono::nanoseconds>(
                    std::chrono::steady_clock::now() - start_tp_).count());
            const uint64_t prev_ns = last_render_ns_.load(std::memory_order_relaxed);
            if (cur < total_ && now_ns < prev_ns + 200000000ULL) {
                return;
            }
            if (!mu_.try_lock()) return;
            if (!finished_.load(std::memory_order_relaxed)) {
                last_render_ns_.store(now_ns, std::memory_order_relaxed);
                render_locked(std::min(cur, total_), /*final_line=*/false);
            }
            mu_.unlock();
        } else {
            const uint32_t ms = static_cast<uint32_t>(std::min<uint64_t>(5, (cur * 5ULL) / total_));
            if (ms == 0 || ms <= last_milestone_.load(std::memory_order_relaxed) || ms >= 5) {
                return;
            }
            const double elapsed_s = elapsed_seconds();
            if (elapsed_s < 1.5) return;  // Keep fast <1.5s stages silent in log files
            if (!mu_.try_lock()) return;
            const uint32_t cur_ms = last_milestone_.load(std::memory_order_relaxed);
            if (ms > cur_ms && ms < 5 && !finished_.load(std::memory_order_relaxed)) {
                last_milestone_.store(ms, std::memory_order_relaxed);
                render_non_tty_milestone_locked(std::min(cur, total_), ms, elapsed_s);
            }
            mu_.unlock();
        }
    }

    void build_bar_ascii(double frac, char* bar_out, size_t width) const noexcept {
        const size_t filled = static_cast<size_t>(std::clamp(frac, 0.0, 1.0) * static_cast<double>(width) + 0.5);
        for (size_t i = 0; i < width; ++i) {
            bar_out[i] = (i < filled) ? '#' : '-';
        }
        bar_out[width] = '\0';
    }

    void render_locked(uint64_t cur, bool final_line) noexcept {
        const double frac = std::clamp(static_cast<double>(cur) / static_cast<double>(total_), 0.0, 1.0);
        const double elapsed_s = elapsed_seconds();
        const double rate = (elapsed_s > 1e-6) ? (static_cast<double>(cur) / elapsed_s) : 0.0;
        const double eta_s = (!final_line && cur > 0 && cur < total_ && rate > 1e-9)
                                 ? (static_cast<double>(total_ - cur) / rate)
                                 : 0.0;

        char bar[25];
        build_bar_ascii(frac, bar, 24);
        char cur_s[32], tot_s[32], rate_s[32], el_s[32], eta_buf[32];
        format_count(cur, cur_s, sizeof(cur_s));
        format_count(raw_total_, tot_s, sizeof(tot_s));
        format_count(static_cast<uint64_t>(rate), rate_s, sizeof(rate_s));
        format_duration(elapsed_s, el_s, sizeof(el_s));
        format_duration(eta_s, eta_buf, sizeof(eta_buf));

        if (final_line) {
            std::fprintf(stderr, "\r\033[K  [%s] [%s] 100.0%% (%s/%s) | %s/s | %s\n",
                         label_.c_str(), bar, tot_s, tot_s, rate_s, el_s);
            line_active_ = false;
        } else {
            std::fprintf(stderr, "\r\033[K  [%s] [%s] %5.1f%% (%s/%s) | %s/s | %s < %s",
                         label_.c_str(), bar, frac * 100.0, cur_s, tot_s, rate_s, el_s, eta_buf);
            line_active_ = true;
        }
        std::fflush(stderr);
    }

    void render_non_tty_milestone_locked(uint64_t cur, uint32_t ms_idx, double elapsed_s) noexcept {
        (void)ms_idx;
        const double frac = std::clamp(static_cast<double>(cur) / static_cast<double>(total_), 0.0, 1.0);
        const double rate = (elapsed_s > 1e-6) ? (static_cast<double>(cur) / elapsed_s) : 0.0;
        const double eta_s = (cur > 0 && cur < total_ && rate > 1e-9)
                                 ? (static_cast<double>(total_ - cur) / rate)
                                 : 0.0;

        char bar[21];
        build_bar_ascii(frac, bar, 20);
        char cur_s[32], tot_s[32], rate_s[32], el_s[32], eta_buf[32];
        format_count(cur, cur_s, sizeof(cur_s));
        format_count(raw_total_, tot_s, sizeof(tot_s));
        format_count(static_cast<uint64_t>(rate), rate_s, sizeof(rate_s));
        format_duration(elapsed_s, el_s, sizeof(el_s));
        format_duration(eta_s, eta_buf, sizeof(eta_buf));

        if (cur >= total_) {
            std::fprintf(stderr, "  [Progress | %s] [%s] 100.0%% (%s/%s) | %s/s | elapsed %s\n",
                         label_.c_str(), bar, tot_s, tot_s, rate_s, el_s);
        } else {
            std::fprintf(stderr, "  [Progress | %s] [%s] %5.1f%% (%s/%s) | %s/s | elapsed %s | ETA %s\n",
                         label_.c_str(), bar, frac * 100.0, cur_s, tot_s, rate_s, el_s, eta_buf);
        }
        std::fflush(stderr);
    }

    std::string label_;
    uint64_t total_ = 1;
    uint64_t raw_total_ = 0;
    bool enabled_ = false;
    bool is_tty_ = false;
    bool line_active_ = false;
    std::chrono::steady_clock::time_point start_tp_;

    std::atomic<uint64_t> completed_{0};
    std::atomic<uint64_t> last_render_ns_{0};
    std::atomic<uint32_t> last_milestone_{0};
    std::atomic<bool> finished_{false};
    std::mutex mu_;
};

}  // namespace yclust
