// Square records: the delta progression along n = m^2, scanned over m.
//
// For n = m^2 the problem collapses. Since m^2 - k^2 = (m-k)(m+k), that product
// is a semiprime exactly when both factors are prime (m-k = 1 leaves a single
// prime factor, and any composite factor leaves three or more). So the minimal
// delta for a square n is the least k >= 0 with m-k and m+k both prime, which
// is a Goldbach partition of 2m with maximal spread, and is OEIS A047160(m).
//
// Scanning over m instead of n costs a square root: m up to 10^9 covers n up to
// 10^18, six orders of magnitude past anything the exhaustive scan can reach.
//
// Build:  cmake -S cpp -B cpp/build -DCMAKE_BUILD_TYPE=Release && cmake --build cpp/build
// Run:    cpp/build/square_records --lo-m 2 --hi-m 1000000 --out squares.json

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <map>
#include <string>
#include <thread>
#include <vector>

#include "sha256.h"

namespace {

uint64_t isqrt_u64(uint64_t n) {
    if (n == 0) return 0;
    uint64_t r = uint64_t(std::sqrt(double(n)));
    while (r > 0 && r * r > n) r--;
    while ((r + 1) * (r + 1) <= n) r++;
    return r;
}

std::vector<uint32_t> base_primes(uint32_t limit) {
    std::vector<bool> composite(size_t(limit) + 1, false);
    std::vector<uint32_t> primes;
    for (uint64_t i = 2; i * i <= limit; i++)
        if (!composite[i])
            for (uint64_t j = i * i; j <= limit; j += i) composite[j] = true;
    for (uint32_t i = 2; i <= limit; i++)
        if (!composite[i]) primes.push_back(i);
    return primes;
}

// Primality for odd numbers in [a, b), one bit per odd number.
struct OddPrimes {
    uint64_t a = 0;
    std::vector<uint64_t> words;

    void build(uint64_t lo, uint64_t hi, const std::vector<uint32_t>& primes) {
        a = lo | 1ull;              // first odd at or above lo
        if (lo <= 1) a = 1;
        uint64_t count = (hi > a) ? (hi - a + 1) / 2 : 0;
        words.assign(count / 64 + 2, ~0ull);
        for (uint32_t p : primes) {
            if (p == 2) continue;
            if (uint64_t(p) * p >= hi) break;
            uint64_t start = ((a + p - 1) / p) * p;
            if (start < uint64_t(p) * p) start = uint64_t(p) * p;
            if (start % 2 == 0) start += p;  // odd multiples only
            for (uint64_t v = start; v < hi; v += 2ull * p) {
                uint64_t i = (v - a) / 2;
                words[i >> 6] &= ~(1ull << (i & 63));
            }
        }
        if (a == 1) words[0] &= ~1ull;  // 1 is not prime
    }

    inline bool odd_prime(uint64_t v) const {
        uint64_t i = (v - a) / 2;
        return (words[i >> 6] >> (i & 63)) & 1ull;
    }
    inline bool is_prime(uint64_t v) const {
        if (v == 2) return true;
        if (v < 2 || (v % 2) == 0) return false;
        return odd_prime(v);
    }
};

struct WindowResult {
    uint64_t lo = 0, hi = 0;
    std::vector<std::pair<uint64_t, uint64_t>> records;  // (m, k), local prefix records
    std::map<uint64_t, uint64_t> khist;
    uint64_t max_k = 0;
    uint64_t unresolved = 0;  // m where no k <= max allowed was found
    std::vector<uint64_t> unresolved_m;
};

void run_threads(int threads, uint64_t jobs, const std::function<void(uint64_t)>& body) {
    std::atomic<uint64_t> next{0};
    std::vector<std::thread> pool;
    int n = std::max(1, threads);
    for (int t = 0; t < n; t++)
        pool.emplace_back([&]() {
            for (;;) {
                uint64_t job = next.fetch_add(1);
                if (job >= jobs) return;
                body(job);
            }
        });
    for (auto& th : pool) th.join();
}

}  // namespace

static WindowResult scan_m_window(uint64_t a, uint64_t b, uint64_t max_k,
                                  const std::vector<uint32_t>& primes) {
    WindowResult res;
    res.lo = a;
    res.hi = b;
    uint64_t sieve_lo = (a > max_k + 2) ? a - max_k - 2 : 0;
    OddPrimes sieve;
    sieve.build(sieve_lo, b + max_k + 2, primes);

    int64_t run = -1;
    for (uint64_t m = a; m < b; m++) {
        uint64_t k;
        bool found = false;
        if (m < 4) {
            // 4 = 2*2 and 9 = 3*3 are semiprimes, so k = 0 for m = 2 and 3.
            k = 0;
            found = (m == 2 || m == 3);
        } else {
            // Only one parity of k can work: m-k and m+k must both be odd
            // primes, since m-k = 2 forces m+k = 2m-2, which is even. The same
            // argument at 3 fixes k mod 3 as well, as long as m-k cannot be 3
            // itself: if m is not a multiple of 3 then k must be, and if m is a
            // multiple of 3 then k must not be. Two residues out of three are
            // dead, so stepping over them is an exact threefold saving.
            uint64_t step = 2;
            k = (m % 2 == 0) ? 1 : 0;
            bool use_mod3 = m > max_k + 3;
            if (use_mod3 && m % 3 != 0) {
                step = 6;                      // k must be 0 mod 3 and right parity
                while (k % 3) k += 2;          // first such k
            }
            for (; k <= max_k && k + 2 <= m; k += step) {
                if (use_mod3 && m % 3 == 0 && k % 3 == 0) continue;
                if (sieve.odd_prime(m - k) && sieve.odd_prime(m + k)) {
                    found = true;
                    break;
                }
            }
        }
        if (!found) {
            res.unresolved++;
            if (res.unresolved_m.size() < 64) res.unresolved_m.push_back(m);
            continue;
        }
        res.khist[k]++;
        if (k > res.max_k) res.max_k = k;
        if (int64_t(k) > run) {
            res.records.push_back({m, k});
            run = int64_t(k);
        }
    }
    return res;
}

int main(int argc, char** argv) {
    uint64_t lo_m = 2, hi_m = 0, max_k = 8192, window = 1ull << 22;
    int threads = int(std::thread::hardware_concurrency());
    std::string out;
    for (int i = 1; i < argc; i++) {
        std::string arg = argv[i];
        auto next = [&]() -> std::string { return (i + 1 < argc) ? argv[++i] : ""; };
        if (arg == "--lo-m") lo_m = strtoull(next().c_str(), nullptr, 10);
        else if (arg == "--hi-m") hi_m = strtoull(next().c_str(), nullptr, 10);
        else if (arg == "--max-k") max_k = strtoull(next().c_str(), nullptr, 10);
        else if (arg == "--window") window = strtoull(next().c_str(), nullptr, 10);
        else if (arg == "--threads") threads = atoi(next().c_str());
        else if (arg == "--out") out = next();
        else { fprintf(stderr, "unknown argument %s\n", arg.c_str()); return 2; }
    }
    if (lo_m < 2) lo_m = 2;
    if (!hi_m || hi_m <= lo_m) { fprintf(stderr, "need --hi-m greater than --lo-m\n"); return 2; }
    if (threads < 1) threads = 1;

    // This program never forms n = m^2. It works in m and k, and reports those,
    // so nothing here wraps when m passes 2^32. Whoever turns an m into an n
    // does need more than 64 bits above M_FITS_64, which is why the result says
    // whether its range is inside that limit.
    //
    // Two things here would genuinely overflow, so they refuse rather than wrap.
    if (hi_m + max_k + 2 < hi_m) {
        fprintf(stderr, "--hi-m plus --max-k overflows a 64-bit integer\n");
        return 2;
    }
    if (isqrt_u64(hi_m + max_k + 2) > 0xffffffffull) {
        fprintf(stderr, "--hi-m is too large: the base primes would not fit in 32 bits\n");
        return 2;
    }
    const uint64_t M_FITS_64 = 4294967295ull;  // m^2 <= 2^64-1 up to here
    if (hi_m > M_FITS_64) {
        fprintf(stderr, "note: m passes %llu in this range, so n = m^2 needs "
                        "more than 64 bits\n", (unsigned long long)M_FITS_64);
    }

    auto t0 = std::chrono::steady_clock::now();
    std::vector<uint32_t> primes = base_primes(uint32_t(isqrt_u64(hi_m + max_k + 2)) + 1);
    uint64_t jobs = (hi_m - lo_m + window - 1) / window;
    std::vector<WindowResult> parts(jobs);
    run_threads(threads, jobs, [&](uint64_t j) {
        uint64_t a = lo_m + j * window;
        uint64_t b = std::min(a + window, hi_m);
        parts[j] = scan_m_window(a, b, max_k, primes);
    });
    auto t1 = std::chrono::steady_clock::now();

    std::vector<std::pair<uint64_t, uint64_t>> records;
    std::map<uint64_t, uint64_t> khist;
    std::vector<uint64_t> unresolved_m;
    uint64_t unresolved = 0, scanned = 0;
    int64_t run = -1;
    for (const auto& part : parts) {
        for (const auto& rec : part.records)
            if (int64_t(rec.second) > run) {
                records.push_back(rec);
                run = int64_t(rec.second);
            }
        for (const auto& kv : part.khist) khist[kv.first] += kv.second;
        unresolved += part.unresolved;
        for (uint64_t m : part.unresolved_m)
            if (unresolved_m.size() < 64) unresolved_m.push_back(m);
        scanned += part.hi - part.lo;
    }
    uint64_t accounted = unresolved;
    for (const auto& kv : khist) accounted += kv.second;
    if (accounted != hi_m - lo_m) {
        fprintf(stderr, "invariant failed: %llu m accounted for, window is %llu\n",
                (unsigned long long)accounted, (unsigned long long)(hi_m - lo_m));
        return 3;
    }

    Sha256 sha;
    char line[256];
    sha.update("semiprime-squares-v1\n");
    snprintf(line, sizeof line, "lo_m %llu\n", (unsigned long long)lo_m);
    sha.update(line);
    snprintf(line, sizeof line, "hi_m %llu\n", (unsigned long long)hi_m);
    sha.update(line);
    for (const auto& rec : records) {
        snprintf(line, sizeof line, "record %llu %llu\n", (unsigned long long)rec.first,
                 (unsigned long long)rec.second);
        sha.update(line);
    }
    for (const auto& kv : khist) {
        snprintf(line, sizeof line, "k %llu %llu\n", (unsigned long long)kv.first,
                 (unsigned long long)kv.second);
        sha.update(line);
    }
    snprintf(line, sizeof line, "unresolved %llu\n", (unsigned long long)unresolved);
    sha.update(line);
    std::string digest = sha.hex();

    double secs = std::chrono::duration<double>(t1 - t0).count();
    std::string json = "{\"lo_m\": " + std::to_string(lo_m) + ", \"hi_m\": " +
                       std::to_string(hi_m) + ", \"max_k\": " + std::to_string(max_k) +
                       ", \"engine\": \"cpp\", \"threads\": " + std::to_string(threads) +
                       ", \"n_fits_64_bit\": " +
                       std::string(hi_m <= M_FITS_64 ? "true" : "false") +
                       ", \"scanned\": " + std::to_string(scanned) + ", \"records\": [";
    for (size_t i = 0; i < records.size(); i++) {
        if (i) json += ", ";
        json += "[" + std::to_string(records[i].first) + ", " +
                std::to_string(records[i].second) + "]";
    }
    json += "], \"k_histogram\": {";
    bool first = true;
    for (const auto& kv : khist) {
        if (!first) json += ", ";
        first = false;
        json += "\"" + std::to_string(kv.first) + "\": " + std::to_string(kv.second);
    }
    json += "}, \"unresolved\": " + std::to_string(unresolved) + ", \"unresolved_m\": [";
    for (size_t i = 0; i < unresolved_m.size(); i++) {
        if (i) json += ", ";
        json += std::to_string(unresolved_m[i]);
    }
    char secbuf[64];
    snprintf(secbuf, sizeof secbuf, "%.3f", secs);
    json += "], \"seconds\": " + std::string(secbuf) + ", \"digest\": \"" + digest + "\"}\n";

    if (out.empty()) {
        fputs(json.c_str(), stdout);
    } else {
        std::string tmp = out + ".tmp";
        FILE* fh = fopen(tmp.c_str(), "w");
        if (!fh) { perror("fopen"); return 4; }
        fputs(json.c_str(), fh);
        fclose(fh);
        if (rename(tmp.c_str(), out.c_str())) { perror("rename"); return 4; }
    }
    uint64_t biggest = records.empty() ? 0 : records.back().second;
    fprintf(stderr, "m in [%llu, %llu) %.2fs %.2f M m/s largest k %llu records %zu digest %s\n",
            (unsigned long long)lo_m, (unsigned long long)hi_m, secs,
            double(hi_m - lo_m) / secs / 1e6, (unsigned long long)biggest,
            records.size(), digest.substr(0, 16).c_str());
    if (unresolved)
        fprintf(stderr, "WARNING: %llu values of m found no k up to %llu\n",
                (unsigned long long)unresolved, (unsigned long long)max_k);
    return 0;
}
