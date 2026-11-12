// hac_fast() against hac_legacy() on synthetic intervals.
// Build: make test_hac (in the build directory); run: ./test_hac [seed] [rounds]
// Equality is strict: same clusters, same cluster order, same member order.

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

#include "../hac.hpp"

using namespace std;

static mt19937_64 rng;

static int uni(int lo, int hi) { // inclusive
  return uniform_int_distribution<int>(lo, hi)(rng);
}

static void shuffle_hulls(vector<Hull> &h) { shuffle(h.begin(), h.end(), rng); }

// Generators. All hulls have e > s, as placed SFSs do.
static vector<Hull> gen_random(int n, int span, int maxlen) {
  vector<Hull> h(n);
  for (auto &x : h) {
    x.s = uni(0, span);
    x.e = x.s + uni(1, maxlen);
  }
  return h;
}

static vector<Hull> gen_ties(int n, int span) {
  // few lengths, starts on a grid: many equal distances
  static const int lens[] = {10, 20, 40, 80};
  vector<Hull> h(n);
  for (auto &x : h) {
    x.s = 5 * uni(0, span / 5);
    x.e = x.s + lens[uni(0, 3)];
  }
  return h;
}

static vector<Hull> gen_duplicates(int n, int distinct, int span, int maxlen) {
  vector<Hull> base = gen_random(distinct, span, maxlen);
  vector<Hull> h(n);
  for (auto &x : h)
    x = base[uni(0, distinct - 1)];
  return h;
}

static vector<Hull> gen_chain(int n, int step, int len) {
  vector<Hull> h(n);
  for (int i = 0; i < n; ++i)
    h[i] = {i * step, i * step + len};
  return h;
}

static vector<Hull> gen_disjoint(int n, int len, int gap) {
  vector<Hull> h(n);
  for (int i = 0; i < n; ++i)
    h[i] = {i * (len + gap), i * (len + gap) + len};
  return h;
}

static vector<Hull> gen_nested(int n, int center) {
  vector<Hull> h(n);
  for (auto &x : h) {
    int r = uni(1, 300);
    int off = uni(-20, 20);
    x = {center - r + off, center + r + off};
  }
  return h;
}

// Two groups far apart, each internally tight: exercises the pooled cut over
// components with different height profiles.
static vector<Hull> gen_two_groups(int n) {
  vector<Hull> h = gen_random(n / 2, 50, 200);
  vector<Hull> g = gen_ties(n - n / 2, 100);
  for (auto &x : g) {
    x.s += 100000;
    x.e += 100000;
  }
  h.insert(h.end(), g.begin(), g.end());
  return h;
}

static string dump(const vector<vector<int>> &c) {
  string s;
  for (const auto &cl : c) {
    s += "[";
    for (size_t i = 0; i < cl.size(); ++i)
      s += (i ? "," : "") + to_string(cl[i]);
    s += "]";
  }
  return s;
}

int main(int argc, char **argv) {
  const unsigned long long seed = argc > 1 ? strtoull(argv[1], nullptr, 10) : 1;
  const int rounds = argc > 2 ? atoi(argv[2]) : 3000;
  rng.seed(seed);

  size_t tests = 0, failures = 0;
  auto check = [&](const vector<Hull> &h, const char *what) {
    const auto ref = hac_legacy(h);
    for (int mask = 0; mask < 8; ++mask) {
      HacOptions o;
      o.components = mask & 1;
      o.collapse = mask & 2;
      o.nn_cache = mask & 4;
      const auto got = hac_fast(h, o);
      ++tests;
      if (got != ref) {
        ++failures;
        if (failures <= 5) {
          printf("MISMATCH %s n=%zu components=%d collapse=%d nn_cache=%d\n",
                 what, h.size(), o.components, o.collapse, o.nn_cache);
          printf("  hulls:");
          for (const auto &x : h)
            printf(" [%d,%d)", x.s, x.e);
          printf("\n  legacy: %s\n  fast:   %s\n", dump(ref).c_str(),
                 dump(got).c_str());
        }
      }
    }
  };

  // Hand-written edge cases of the cut.
  check({{0, 10}}, "single");
  check({{0, 10}, {0, 10}}, "two identical");
  check({{0, 10}, {20, 30}}, "two disjoint");
  check({{0, 10}, {0, 10}, {0, 10}}, "all identical");
  check({{0, 100}, {50, 150}}, "one merge at 0.5");      // s* = 0 case
  check({{0, 100}, {0, 100}, {50, 150}}, "zeros then 0.5");
  check({{0, 100}, {90, 190}, {0, 100}}, "zeros then 0.9");
  check({{0, 100}, {10, 110}, {20, 120}}, "merges below 0.4 only");
  check({{0, 100}, {99, 199}}, "overlap 1 of 100 (d = 0.99)");
  check({{0, 1000}, {998, 1998}}, "d above 0.99");

  for (int r = 0; r < rounds; ++r) {
    const int n = uni(2, 120);
    vector<Hull> h;
    switch (r % 8) {
    case 0: h = gen_random(n, uni(10, 3000), uni(1, 500)); break;
    case 1: h = gen_ties(n, uni(10, 400)); break;
    case 2: h = gen_duplicates(n, uni(1, max(1, n / 3)), uni(10, 1000), uni(1, 300)); break;
    case 3: h = gen_chain(n, uni(1, 60), uni(1, 120)); break;
    case 4: h = gen_disjoint(n, uni(1, 50), uni(0, 50)); break;
    case 5: h = gen_nested(n, 5000); break;
    case 6: h = gen_two_groups(n); break;
    case 7: h = gen_random(n, uni(10, 300), uni(1, 20)); break;
    }
    shuffle_hulls(h);
    check(h, "random");
  }

  // A few large intervals, with timings.
  for (int r = 0; r < 4; ++r) {
    vector<Hull> h = r % 2 ? gen_duplicates(1500, 300, 20000, 400)
                           : gen_random(1500, 20000, 400);
    shuffle_hulls(h);
    auto t0 = chrono::steady_clock::now();
    const auto ref = hac_legacy(h);
    auto t1 = chrono::steady_clock::now();
    HacStats st;
    const auto got = hac_fast(h, HacOptions(), &st);
    auto t2 = chrono::steady_clock::now();
    ++tests;
    if (got != ref) {
      ++failures;
      printf("MISMATCH large r=%d\n", r);
    }
    printf("large n=%zu: legacy %.3f s, fast %.3f s (components=%zu, largest "
           "m=%zu n=%zu)\n",
           h.size(), chrono::duration<double>(t1 - t0).count(),
           chrono::duration<double>(t2 - t1).count(), st.n_components,
           st.max_comp_m, st.max_comp_n);
  }

  printf("seed=%llu tests=%zu failures=%zu\n", seed, tests, failures);
  return failures ? 1 : 0;
}
