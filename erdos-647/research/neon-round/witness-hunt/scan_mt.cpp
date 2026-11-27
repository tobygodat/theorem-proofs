// 12-threaded exact divisor-pair contiguous scan of (10^22 + offset, 10^22 + offset + width].
// Strictly independent of prime-cofactor scans: zero-false-negative integer arithmetic,
// mathematically identical exclusion logic to research/frontier/scan.cpp, accelerated via:
//   1. Exact 64-bit repeating word-mask sieving for primes 31 <= p <= 997 (all 13 shifts combined).
//   2. Exact 64-bit modular pre-check before u128 division in failing_shift.
//   3. 12 std::thread workers partitioned dynamically over the 8,448 allowed 17*19*23*29 wheel classes.
//
// Usage: scan_mt OFFSET WIDTH [THREADS=12] [LOG_FILE]
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using u64 = std::uint64_t;
using u32 = std::uint32_t;
using u8 = std::uint8_t;
using u128 = unsigned __int128;

constexpr u64 base = 360360;
constexpr u64 wheel = 17ULL * 19 * 23 * 29; // 215441
constexpr unsigned cutoff = 997;
constexpr std::array<unsigned, 13> shifts{1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 18, 20, 24};

static std::string decimal(u128 n) {
  if (!n) return "0";
  std::string s;
  while (n) {
    s.push_back(char('0' + n % 10));
    n /= 10;
  }
  std::reverse(s.begin(), s.end());
  return s;
}

static u128 parse_u128(const std::string& s) {
  u128 v = 0;
  for (char c : s) {
    assert(c >= '0' && c <= '9');
    v = v * 10 + unsigned(c - '0');
  }
  return v;
}

static std::vector<unsigned> primes_through(unsigned top) {
  std::vector<bool> composite(top + 1, false);
  std::vector<unsigned> primes;
  for (unsigned p = 2; p <= top; ++p) {
    if (composite[p]) continue;
    primes.push_back(p);
    for (unsigned i = p * p; i <= top; i += p) composite[i] = true;
  }
  return primes;
}

static unsigned divisor_count(unsigned n) {
  unsigned count = 0;
  for (unsigned d = 1; d <= n; ++d) count += (n % d == 0);
  return count;
}

static u32 mod_inv(u32 a, u32 p) {
  u32 r = 1, e = p - 2;
  a %= p;
  while (e) {
    if (e & 1) r = static_cast<u32>((u64(r) * a) % p);
    a = static_cast<u32>((u64(a) * a) % p);
    e >>= 1;
  }
  return r;
}

// Precomputed prime metadata for fast exact failing_shift on n = base * idx.
struct CheckPrime {
  u32 p;
  u32 base_mod_p;
};

// Mathematically identical to research/frontier/scan.cpp::failing_shift:
// returns the FIRST shift k in 1..96 that violates under bound 43, else 251, else 4093, else 0.
// Uses exact 64-bit modular pre-check (n % p == k % p) so u128 division runs only on true hits!
static unsigned failing_shift_fast(u64 idx, u128 n, const std::vector<CheckPrime>& cprimes) {
  // Small primes <= 43: index 0..13 (2,3,5,7,11,13,17,19,23,29,31,37,41,43)
  // Precompute n % p once for each prime in a given tier!
  std::array<u32, 600> n_mod_p;
  auto run_tier = [&](size_t start_pi, size_t end_pi, unsigned bound) -> unsigned {
    for (size_t pi = start_pi; pi < end_pi; ++pi) {
      const u32 p = cprimes[pi].p;
      if (p <= 13) n_mod_p[pi] = 0;
      else n_mod_p[pi] = static_cast<u32>(((idx % p) * cprimes[pi].base_mod_p) % p);
    }
    for (unsigned k = 1; k <= 96; ++k) {
      u128 remaining = n - k;
      unsigned tau = 1;
      for (size_t pi = 0; pi < end_pi; ++pi) {
        const u32 p = cprimes[pi].p;
        if (p > bound) break;
        // Exact equivalence: p | (n - k) iff (n % p) == (k % p).
        const u32 kp = (k < p) ? k : (k % p);
        if (n_mod_p[pi] != kp) continue;
        unsigned valuation = 0;
        do {
          remaining /= p;
          ++valuation;
        } while (remaining % p == 0);
        tau *= valuation + 1;
        if (tau * (remaining > 1 ? 2u : 1u) > k + 2) return k;
      }
    }
    return 0;
  };

  size_t end43 = 0, end251 = 0, end4093 = cprimes.size();
  while (end43 < end4093 && cprimes[end43].p <= 43) ++end43;
  end251 = end43;
  while (end251 < end4093 && cprimes[end251].p <= 251) ++end251;

  if (unsigned k = run_tier(0, end43, 43u)) return k;
  if (unsigned k = run_tier(end43, end251, 251u)) return k;
  if (unsigned k = run_tier(end251, end4093, 4093u)) return k;
  return 0;
}

struct WordMask {
  u32 p;
  u32 base_mod_p;
  u32 inv_bw;     // (base * wheel)^(-1) mod p
  u32 inv_64;     // 64^(-1) mod p
  std::vector<u64> words; // length p: word j holds bits for offsets 64*j + bit (mod p)
};

int main(int argc, char** argv) {
  if (argc < 3 || argc > 5) {
    std::cerr << "usage: scan_mt OFFSET WIDTH [THREADS=12] [LOG_FILE]\n";
    return 2;
  }
  const u128 origin = u128(100000000000ULL) * 100000000000ULL;
  const u128 offset = parse_u128(argv[1]);
  const u128 width = parse_u128(argv[2]);
  const unsigned num_threads = (argc >= 4) ? std::stoul(argv[3]) : 12u;
  const std::string log_path = (argc >= 5) ? argv[4] : "";

  const u128 low = origin + offset;
  const u128 high = low + width;
  const u64 first = static_cast<u64>(low / base) + 1;
  const u64 last = static_cast<u64>(high / base);
  const auto primes = primes_through(4093);

  // Verify exact hypotheses of the divisor-pair exclusion lemma
  for (unsigned k : shifts) {
    unsigned g = std::gcd(k, static_cast<unsigned>(base));
    assert(4 * divisor_count(g) > k + 2);
    assert(u128(g * cutoff) * (g * cutoff) < low - k);
  }

  std::vector<CheckPrime> cprimes;
  cprimes.reserve(primes.size());
  for (unsigned p : primes) cprimes.push_back({p, static_cast<u32>(base % p)});

  // Build exact 64-bit repeating word masks for every prime 31 <= p <= 997.
  // For index i within a residue progression t = t0 + i * wheel,
  // n = base * (t0 + i * wheel) hits shift k mod p iff
  //   (base * wheel) * i + base * t0 == k (mod p)
  // iff i + initial == root_k (mod p),
  // where initial = (t0 * base * inv_bw) mod p and root_k = (k * inv_bw) mod p.
  // Put u = (i + initial) mod p. Then i is allowed iff u is NOT in {root_k}.
  // If we shift the start of word 0 by phase = (initial * inv_64) mod p,
  // Wait: word w has bits for i = 64*w + bit, so u = (64*w + initial + bit) mod p.
  // Since 64 is invertible mod p (p >= 31), write initial == 64 * phase (mod p),
  // so u == 64*(w + phase) + bit (mod p)!
  // Therefore word w uses mask.words[(w + phase) % p] EXACTLY!
  std::vector<WordMask> masks;
  for (unsigned p : primes) {
    if (p <= 29 || p > cutoff) continue;
    const u32 bw_mod_p = static_cast<u32>((u64(base % p) * (wheel % p)) % p);
    const u32 inv_bw = mod_inv(bw_mod_p, p);
    const u32 inv_64 = mod_inv(64 % p, p);
    std::vector<u8> ok(p, 1);
    for (unsigned k : shifts) {
      u32 root = static_cast<u32>((u64(k % p) * inv_bw) % p);
      ok[root] = 0;
    }
    WordMask wm{p, static_cast<u32>(base % p), inv_bw, inv_64, std::vector<u64>(p, 0)};
    u32 u = 0;
    for (u32 j = 0; j < p; ++j) {
      u64 w = 0;
      for (int bit = 0; bit < 64; ++bit) {
        if (ok[u]) w |= (1ULL << bit);
        if (++u == p) u = 0;
      }
      wm.words[j] = w;
    }
    masks.push_back(std::move(wm));
  }

  // Enumerate all 8,448 allowed residues modulo wheel = 17*19*23*29 = 215441.
  std::vector<u64> allowed_r;
  allowed_r.reserve(9000);
  for (u64 r = 0; r < wheel; ++r) {
    bool allowed = true;
    for (unsigned p : {17u, 19u, 23u, 29u}) {
      for (unsigned k : shifts) {
        if ((r * base) % p == k % p) {
          allowed = false;
          break;
        }
      }
      if (!allowed) break;
    }
    if (allowed) allowed_r.push_back(r);
  }

  const auto t_begin = std::chrono::steady_clock::now();

  std::atomic<size_t> next_idx{0};
  std::mutex io_mtx;
  std::vector<u128> unresolved_list;

  struct WorkerStats {
    u64 wheel_count = 0;
    u64 after_sieve = 0;
    u64 killed = 0;
    unsigned max_shift = 0;
  };
  std::vector<WorkerStats> stats(num_threads);

  auto worker = [&](unsigned tid) {
    WorkerStats st;
    constexpr u32 block_words = 4096; // 262,144 candidates per L1-friendly block (32 KB!)
    std::array<u64, block_words> words;
    const size_t n_masks = masks.size();
    std::vector<u32> phase(n_masks);

    while (true) {
      size_t idx = next_idx.fetch_add(1, std::memory_order_relaxed);
      if (idx >= allowed_r.size()) break;
      const u64 r = allowed_r[idx];
      const u64 t0 = first + (r + wheel - first % wheel) % wheel;
      if (t0 > last) continue;
      const u64 length = 1 + (last - t0) / wheel;
      st.wheel_count += length;

      for (size_t mi = 0; mi < n_masks; ++mi) {
        const auto& wm = masks[mi];
        const u32 p = wm.p;
        const u32 initial = static_cast<u32>((((t0 % p) * wm.base_mod_p) % p) * wm.inv_bw % p);
        phase[mi] = static_cast<u32>((u64(initial) * wm.inv_64) % p);
      }

      const u64 nw = (length + 63) / 64;
      for (u64 j = 0; j < nw; j += block_words) {
        const u32 len = static_cast<u32>(std::min<u64>(block_words, nw - j));
        std::fill_n(words.data(), len, ~u64(0));

        for (size_t mi = 0; mi < n_masks; ++mi) {
          const auto& wm = masks[mi];
          const u32 p = wm.p;
          u32 at = phase[mi];
          u32 used = 0;
          const u64* mw = wm.words.data();
          while (used < len) {
            const u32 step = std::min(p - at, len - used);
            u64* dst = words.data() + used;
            const u64* src = mw + at;
            for (u32 i = 0; i < step; ++i) dst[i] &= src[i];
            used += step;
            at += step;
            if (at == p) at = 0;
          }
          phase[mi] = at;
        }

        if (j + len == nw && (length & 63)) {
          words[len - 1] &= (1ULL << (length & 63)) - 1;
        }

        for (u32 w = 0; w < len; ++w) {
          u64 alive = words[w];
          while (alive) {
            const unsigned bit = static_cast<unsigned>(__builtin_ctzll(alive));
            alive &= alive - 1;
            const u64 i = 64ULL * (j + w) + bit;
            ++st.after_sieve;
            const u64 mul_idx = t0 + i * wheel;
            const u128 n = u128(base) * mul_idx;
            const unsigned k = failing_shift_fast(mul_idx, n, cprimes);
            if (!k) {
              std::lock_guard<std::mutex> lk(io_mtx);
              unresolved_list.push_back(n);
              std::cout << "UNRESOLVED " << decimal(n) << '\n' << std::flush;
            } else {
              ++st.killed;
              if (k > st.max_shift) st.max_shift = k;
            }
          }
        }
      }
    }
    stats[tid] = st;
  };

  std::vector<std::thread> threads;
  threads.reserve(num_threads);
  for (unsigned tid = 0; tid < num_threads; ++tid) threads.emplace_back(worker, tid);
  for (auto& th : threads) th.join();

  const double elapsed =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t_begin).count();

  u64 wheel_count = 0, after_sieve = 0, killed = 0;
  unsigned max_shift = 0;
  for (const auto& st : stats) {
    wheel_count += st.wheel_count;
    after_sieve += st.after_sieve;
    killed += st.killed;
    max_shift = std::max(max_shift, st.max_shift);
  }

  std::ostringstream oss;
  oss << "interval (" << decimal(low) << ", " << decimal(high) << "]\n"
      << "multiples of 360360 " << (last >= first ? last - first + 1 : 0) << "\n"
      << "after 17,19,23,29 " << wheel_count << "\n"
      << "after all 13-shift filters " << after_sieve << "\n"
      << "excluded by factorization " << killed << "\n"
      << "largest shift in factorization stage " << max_shift << "\n"
      << "unresolved " << after_sieve - killed << "\n"
      << "threads " << num_threads << " wall_seconds " << std::fixed << std::setprecision(2)
      << elapsed << "\n";

  std::cout << oss.str();
  if (!log_path.empty()) {
    std::ofstream fout(log_path);
    fout << oss.str();
  }
  return after_sieve == killed ? 0 : 1;
}
