// One segment of the semiprime distance search, in C++.
//
// Same algorithm as the Python engine, same output, same canonical digest:
//   * a packed semiprime bit sieve over [lo - lookback, hi), built in
//     sub-windows by dividing out every prime up to sqrt of the window top;
//   * a delta scan over [lo, hi) with delta on the outside and n running
//     sequentially inside a chunk.
//
// The digest is the acceptance test. Run the same [lo, hi) here and in Python
// and the two digests must be identical, whatever the thread count, the
// sub-window size or the chunk size.
//
// Build:  cmake -S cpp -B cpp/build -DCMAKE_BUILD_TYPE=Release && cmake --build cpp/build
// Run:    cpp/build/semiprime_segment --lo 5 --hi 268435456 --lookback 4000000 \
//                                     --threads 8 --out seg.json

#include <algorithm>
#include <atomic>
#include <cmath>
#include <functional>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <chrono>
#include <map>
#include <string>
#include <thread>
#include <vector>

#include "sha256.h"

namespace {

// ----------------------------------------------------------------- helpers

uint64_t isqrt_u64(uint64_t n) {
    if (n == 0) return 0;
    uint64_t r = uint64_t(std::sqrt(double(n)));
    while (r > 0 && r * r > n) r--;
    while ((r + 1) * (r + 1) <= n) r++;
    return r;
}

// Modular inverse of an odd p mod 2^64. Lets a divisibility test and the
// quotient both become a single multiply: n is divisible by p exactly when
// n * inv <= UINT64_MAX / p, and then n / p == n * inv.
uint64_t inverse_mod_2_64(uint64_t p) {
    uint64_t x = p;  // p is odd, so p is its own inverse mod 8
    for (int i = 0; i < 6; i++) x *= 2 - p * x;
    return x;
}

std::vector<uint64_t> primes_upto(uint64_t limit) {
    std::vector<uint64_t> primes;
    if (limit < 2) return primes;
    std::vector<bool> composite(limit + 1, false);
    for (uint64_t i = 2; i * i <= limit; i++)
        if (!composite[i])
            for (uint64_t j = i * i; j <= limit; j += i) composite[j] = true;
    for (uint64_t i = 2; i <= limit; i++)
        if (!composite[i]) primes.push_back(i);
    return primes;
}

struct Bitset {
    std::vector<uint64_t> words;
    uint64_t base = 0;  // value of bit 0

    void init(uint64_t lo, uint64_t hi) {
        base = lo;
        words.assign((hi - lo + 63) / 64 + 1, 0);
    }
    inline bool test(uint64_t v) const {
        uint64_t i = v - base;
        return (words[i >> 6] >> (i & 63)) & 1ull;
    }
    inline void set(uint64_t v) {
        uint64_t i = v - base;
        words[i >> 6] |= 1ull << (i & 63);
    }
};

struct ChunkResult {
    uint64_t lo = 0, hi = 0;
    std::vector<uint64_t> hist;                 // indexed by delta
    std::vector<std::vector<uint64_t>> members; // first 15 per delta
    std::vector<uint64_t> exceptions;
    std::vector<uint64_t> deep;
    // n whose delta beats every smaller n in this chunk, with that delta.
    std::vector<std::pair<uint64_t, int64_t>> records;
    uint64_t semiprimes = 0;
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

// --------------------------------------------------------------- the sieve

// Mark semiprimes for [a, b) into the shared bitset. Sub-windows are 64-bit
// aligned, so two threads never touch the same word.
static void sieve_window(uint64_t a, uint64_t b, const std::vector<uint64_t>& primes,
                         Bitset& out) {
    const uint64_t width = b - a;
    std::vector<uint64_t> rem(width);
    std::vector<uint8_t> cnt(width, 0);
    for (uint64_t i = 0; i < width; i++) rem[i] = a + i;

    const uint64_t plimit = isqrt_u64(b - 1);
    for (uint64_t p : primes) {
        if (p > plimit) break;
        uint64_t start = ((a + p - 1) / p) * p;
        if (start < p) start = p;  // never touch 0 or 1
        if (p == 2) {
            for (uint64_t i = start - a; i < width; i += 2) {
                int tz = __builtin_ctzll(rem[i]);
                rem[i] >>= tz;
                cnt[i] = uint8_t(cnt[i] + tz);
            }
            continue;
        }
        const uint64_t inv = inverse_mod_2_64(p);
        const uint64_t lim = ~0ull / p;
        for (uint64_t i = start - a; i < width; i += p) {
            uint64_t q = rem[i] * inv;
            while (q <= lim) {
                rem[i] = q;
                cnt[i]++;
                q = rem[i] * inv;
            }
        }
    }
    for (uint64_t i = 0; i < width; i++) {
        uint64_t n = a + i;
        if (n < 4) continue;
        int omega = cnt[i] + (rem[i] > 1 ? 1 : 0);
        if (omega == 2) out.set(n);
    }
}

// ---------------------------------------------------------------- the scan

static ChunkResult scan_chunk(uint64_t c0, uint64_t c1, uint64_t lookback,
                              const Bitset& semis, uint64_t max_delta) {
    ChunkResult res;
    res.lo = c0;
    res.hi = c1;
    const uint64_t width = c1 - c0;
    const size_t nwords = (width + 63) / 64;
    std::vector<uint64_t> unresolved(nwords, ~0ull);
    if (width % 64) unresolved[nwords - 1] = (1ull << (width % 64)) - 1;
    uint64_t left = width;
    // Delta per n, so the chunk's record progression can be read off in n
    // order afterwards. 0xffff marks an n with no delta at all.
    std::vector<uint16_t> delta_of(width, 0xffff);

    for (uint64_t delta = 0; left > 0; delta++) {
        uint64_t d2 = delta * delta;
        if (delta > max_delta) break;
        uint64_t found = 0;
        for (size_t w = 0; w < nwords && left > 0; w++) {
            uint64_t word = unresolved[w];
            while (word) {
                int bit = __builtin_ctzll(word);
                word &= word - 1;
                uint64_t n = c0 + (w << 6) + bit;
                if (n < d2 + 4) {  // no larger delta can help either
                    res.exceptions.push_back(n);
                    unresolved[w] &= ~(1ull << bit);
                    left--;
                    continue;
                }
                if (semis.test(n - d2)) {
                    unresolved[w] &= ~(1ull << bit);
                    left--;
                    found++;
                    if (res.hist.size() <= delta) {
                        res.hist.resize(delta + 1, 0);
                        res.members.resize(delta + 1);
                    }
                    if (res.members[delta].size() < 15) res.members[delta].push_back(n);
                    delta_of[n - c0] = uint16_t(delta);
                }
            }
        }
        if (found) res.hist[delta] += found;
    }
    if (left) {
        // Same order as the Python reference: an n that no larger delta could
        // reach is an exception, whatever the lookback; the rest need a deeper
        // window.
        const uint64_t d2 = (max_delta + 1) * (max_delta + 1);
        for (size_t w = 0; w < nwords; w++) {
            uint64_t word = unresolved[w];
            while (word) {
                int bit = __builtin_ctzll(word);
                word &= word - 1;
                uint64_t n = c0 + (w << 6) + bit;
                if (n < d2 + 4) res.exceptions.push_back(n);
                else res.deep.push_back(n);
            }
        }
    }
    std::sort(res.exceptions.begin(), res.exceptions.end());
    std::sort(res.deep.begin(), res.deep.end());
    int64_t run = -1;
    for (uint64_t i = 0; i < width; i++) {
        int64_t d = delta_of[i] == 0xffff ? -1 : int64_t(delta_of[i]);
        if (d > run) {
            res.records.push_back({c0 + i, d});
            run = d;
        }
    }
    return res;
}

// --------------------------------------------------------------------- main

int main(int argc, char** argv) {
    uint64_t lo = 5, hi = 0, lookback = 4000000;
    uint64_t sub_window = 1ull << 18, chunk = 1ull << 22;
    int threads = int(std::thread::hardware_concurrency());
    std::string out;
    for (int i = 1; i < argc; i++) {
        std::string a = argv[i];
        auto next = [&]() -> std::string { return (i + 1 < argc) ? argv[++i] : ""; };
        if (a == "--lo") lo = strtoull(next().c_str(), nullptr, 10);
        else if (a == "--hi") hi = strtoull(next().c_str(), nullptr, 10);
        else if (a == "--lookback") lookback = strtoull(next().c_str(), nullptr, 10);
        else if (a == "--threads") threads = atoi(next().c_str());
        else if (a == "--sub-window") sub_window = strtoull(next().c_str(), nullptr, 10);
        else if (a == "--chunk") chunk = strtoull(next().c_str(), nullptr, 10);
        else if (a == "--out") out = next();
        else { fprintf(stderr, "unknown argument %s\n", a.c_str()); return 2; }
    }
    if (!hi || hi <= lo) { fprintf(stderr, "need --hi greater than --lo\n"); return 2; }
    if (threads < 1) threads = 1;

    auto t0 = std::chrono::steady_clock::now();
    uint64_t bits_lo = lo > lookback ? ((lo - lookback) & ~63ull) : 0;
    Bitset semis;
    semis.init(bits_lo, hi);

    std::vector<uint64_t> primes = primes_upto(isqrt_u64(hi - 1) + 1);
    sub_window = std::max<uint64_t>(64, (sub_window / 64) * 64);
    uint64_t windows = (hi - bits_lo + sub_window - 1) / sub_window;
    run_threads(threads, windows, [&](uint64_t j) {
        uint64_t a = bits_lo + j * sub_window;
        uint64_t b = std::min(a + sub_window, hi);
        sieve_window(a, b, primes, semis);
    });
    auto t1 = std::chrono::steady_clock::now();

    uint64_t max_delta_allowed = isqrt_u64(lookback);
    chunk = std::max<uint64_t>(64, (chunk / 64) * 64);
    uint64_t nchunks = (hi - lo + chunk - 1) / chunk;
    std::vector<ChunkResult> parts(nchunks);
    run_threads(threads, nchunks, [&](uint64_t j) {
        uint64_t c0 = lo + j * chunk;
        uint64_t c1 = std::min(c0 + chunk, hi);
        parts[j] = scan_chunk(c0, c1, lookback, semis, max_delta_allowed);
    });
    auto t2 = std::chrono::steady_clock::now();

    // Merge in chunk order, so the first members of each bucket are the
    // smallest n and the result does not depend on the thread count.
    std::map<uint64_t, uint64_t> hist;
    std::map<uint64_t, std::vector<uint64_t>> members;
    std::vector<uint64_t> exceptions, deep;
    std::vector<std::pair<uint64_t, int64_t>> records;
    int64_t record_run = -1;
    uint64_t counted = 0;
    for (const auto& part : parts) {
        for (size_t d = 0; d < part.hist.size(); d++) {
            if (!part.hist[d]) continue;
            hist[d] += part.hist[d];
            auto& keep = members[d];
            for (uint64_t n : part.members[d])
                if (keep.size() < 15) keep.push_back(n);
        }
        exceptions.insert(exceptions.end(), part.exceptions.begin(), part.exceptions.end());
        deep.insert(deep.end(), part.deep.begin(), part.deep.end());
        for (const auto& rec : part.records)
            if (rec.second > record_run) {
                records.push_back(rec);
                record_run = rec.second;
            }
        counted += part.hi - part.lo;
    }
    std::sort(exceptions.begin(), exceptions.end());
    std::sort(deep.begin(), deep.end());

    uint64_t accounted = exceptions.size() + deep.size();
    for (auto& kv : hist) accounted += kv.second;
    if (accounted != hi - lo) {
        fprintf(stderr, "invariant failed: buckets account for %llu numbers, width is %llu\n",
                (unsigned long long)accounted, (unsigned long long)(hi - lo));
        return 3;
    }
    uint64_t semiprimes = 0;
    for (uint64_t n = lo; n < hi; n++) semiprimes += semis.test(n) ? 1 : 0;
    uint64_t zero_bucket = hist.count(0) ? hist[0] : 0;
    if (semiprimes != zero_bucket) {
        fprintf(stderr, "invariant failed: zero bucket %llu, sieve holds %llu semiprimes\n",
                (unsigned long long)zero_bucket, (unsigned long long)semiprimes);
        return 3;
    }

    // Canonical digest, identical by construction to the Python one.
    Sha256 sha;
    char line[256];
    sha.update("semiprime-segment-v2\n");
    snprintf(line, sizeof line, "lo %llu\n", (unsigned long long)lo);
    sha.update(line);
    snprintf(line, sizeof line, "hi %llu\n", (unsigned long long)hi);
    sha.update(line);
    for (auto& kv : hist) {
        snprintf(line, sizeof line, "delta %llu %llu ", (unsigned long long)kv.first,
                 (unsigned long long)kv.second);
        std::string s(line);
        const auto& keep = members[kv.first];
        for (size_t i = 0; i < keep.size() && i < 15; i++) {
            if (i) s += ",";
            s += std::to_string(keep[i]);
        }
        s += "\n";
        sha.update(s);
    }
    for (uint64_t n : exceptions) {
        snprintf(line, sizeof line, "exception %llu\n", (unsigned long long)n);
        sha.update(line);
    }
    snprintf(line, sizeof line, "deep %zu\n", deep.size());
    sha.update(line);
    for (uint64_t n : deep) {
        snprintf(line, sizeof line, "deep-n %llu\n", (unsigned long long)n);
        sha.update(line);
    }
    for (const auto& rec : records) {
        snprintf(line, sizeof line, "record %llu %lld\n", (unsigned long long)rec.first,
                 (long long)rec.second);
        sha.update(line);
    }
    std::string digest = sha.hex();

    double sieve_s = std::chrono::duration<double>(t1 - t0).count();
    double scan_s = std::chrono::duration<double>(t2 - t1).count();
    uint64_t max_delta = hist.empty() ? 0 : hist.rbegin()->first;

    std::string json = "{";
    auto add = [&](const std::string& s) { json += s; };
    add("\"lo\": " + std::to_string(lo) + ", ");
    add("\"hi\": " + std::to_string(hi) + ", ");
    add("\"lookback\": " + std::to_string(lookback) + ", ");
    add("\"engine\": \"cpp\", ");
    add("\"threads\": " + std::to_string(threads) + ", ");
    add("\"histogram\": {");
    bool first = true;
    for (auto& kv : hist) {
        if (!first) add(", ");
        first = false;
        add("\"" + std::to_string(kv.first) + "\": " + std::to_string(kv.second));
    }
    add("}, \"members\": {");
    first = true;
    for (auto& kv : hist) {
        if (!first) add(", ");
        first = false;
        add("\"" + std::to_string(kv.first) + "\": [");
        const auto& keep = members[kv.first];
        for (size_t i = 0; i < keep.size() && i < 15; i++) {
            if (i) add(", ");
            add(std::to_string(keep[i]));
        }
        add("]");
    }
    add("}, \"exceptions\": [");
    for (size_t i = 0; i < exceptions.size(); i++) {
        if (i) add(", ");
        add(std::to_string(exceptions[i]));
    }
    add("], \"deep\": [");
    for (size_t i = 0; i < deep.size(); i++) {
        if (i) add(", ");
        add(std::to_string(deep[i]));
    }
    add("], \"records\": [");
    for (size_t i = 0; i < records.size(); i++) {
        if (i) add(", ");
        add("[" + std::to_string(records[i].first) + ", " +
            std::to_string(records[i].second) + "]");
    }
    add("], \"max_delta\": " + std::to_string(max_delta) + ", ");
    add("\"semiprimes\": " + std::to_string(semiprimes) + ", ");
    char secs[64];
    snprintf(secs, sizeof secs, "%.3f", sieve_s + scan_s);
    add("\"seconds\": " + std::string(secs) + ", ");
    snprintf(secs, sizeof secs, "%.3f", sieve_s);
    add("\"sieve_seconds\": " + std::string(secs) + ", ");
    snprintf(secs, sizeof secs, "%.3f", scan_s);
    add("\"scan_seconds\": " + std::string(secs) + ", ");
    add("\"digest\": \"" + digest + "\"}");
    json += "\n";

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
    fprintf(stderr, "[%llu, %llu) sieve %.2fs scan %.2fs %.2f M n/s digest %s\n",
            (unsigned long long)lo, (unsigned long long)hi, sieve_s, scan_s,
            double(hi - lo) / (sieve_s + scan_s) / 1e6, digest.substr(0, 16).c_str());
    return 0;
}
