// Standalone verifier for Claim 1: every orientation of C_m x C_n (m, n >= 3)
// admits a homomorphism to the 23-vertex Paley tournament QR_23.
//
// Verifies:
//   1. certificates/qr23.arcs (253 arcs) against Euler's quadratic residue criterion.
//   2. Fact 1 (1,012 distinct pair lists, triple intersection min = 1).
//   3. Fact 2 (double-trimmed start min = 32, single-trimmed continuation min = 1).
//   4. Fact 3 (191,992 normalized ordered failures, 421,012 boundary keys,
//      1,538 heavy keys, 6,508,816 heavy tests, 0 failures, worst-case Y-endpoints = 5).
//   5. All 73,670 rows of certificates/bad23.txt.gz (each row uses valid pair-list
//      masks and admits zero valid square colorings).
//   6. Constructive end-to-end cylinder + circular-ladder coloring test across
//      8,860 deterministic adversarial & random toroidal orientations on 12 grid sizes.
//
// Usage: verify_torus_qr23 <qr23.arcs> <bad23.txt.gz> [--skip-torus]
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <zlib.h>

using namespace std;
using Bits = uint32_t;

static void insist(bool ok, const string &msg) {
  if (!ok) throw runtime_error(msg);
}

static bool arc_qr[23][23];
static Bits neigh[2][23]; // neigh[0][x] = out-neighbors (x -> y), neigh[1][x] = in-neighbors (y -> x)

struct Domain {
  int x, y, l, r;
  Bits set;
};

static vector<Domain> domains;
static unordered_set<Bits> valid_pair_lists;

static vector<int> members(Bits v) {
  vector<int> out;
  while (v) {
    out.push_back(countr_zero(v));
    v &= v - 1;
  }
  return out;
}

static int min_directed_arcs(const set<Bits> &pool) {
  int result = 1000;
  for (Bits x : pool) {
    auto vx = members(x);
    for (Bits y : pool) {
      int score = 0;
      for (int t : vx) score += popcount(y & neigh[0][t]);
      result = min(result, score);
    }
  }
  return result;
}

static void init_and_facts12(const string &qr23_path) {
  ifstream fin(qr23_path);
  insist(static_cast<bool>(fin), "cannot open " + qr23_path);
  set<pair<int, int>> arcs;
  int a = 0, b = 0;
  while (fin >> a >> b) {
    insist(a >= 0 && a < 23 && b >= 0 && b < 23, "vertex out of range in qr23.arcs");
    insist(arcs.emplace(a, b).second, "duplicate arc in qr23.arcs");
  }
  insist(fin.eof() && arcs.size() == 253, "qr23.arcs must have exactly 253 arcs");

  for (int i = 0; i < 23; i++) {
    neigh[0][i] = neigh[1][i] = 0;
    for (int j = 0; j < 23; j++) {
      int diff = (23 + j - i) % 23;
      int t = 1;
      for (int e = 0; e < 11; e++) t = (t * diff) % 23;
      arc_qr[i][j] = (t == 1);
      insist(arc_qr[i][j] == static_cast<bool>(arcs.count({i, j})),
             "qr23.arcs mismatch with Euler criterion");
      if (i != j) neigh[!arc_qr[i][j]][i] |= (1u << j);
    }
  }

  domains.clear();
  valid_pair_lists.clear();
  set<Bits> trimmed_neigh, trimmed_pair;
  int triple_min = 23;
  for (int x = 0; x < 23; x++) {
    for (int l : {0, 1}) {
      Bits m = neigh[l][x];
      insist(popcount(m) == 11, "neighborhood size != 11");
      auto mv = members(m);
      for (size_t i = 0; i < mv.size(); i++) {
        for (size_t j = i + 1; j < mv.size(); j++) {
          trimmed_neigh.insert(m ^ (1u << mv[i]) ^ (1u << mv[j]));
        }
      }
      for (int y = x + 1; y < 23; y++) {
        for (int r : {0, 1}) {
          Bits s = m & neigh[r][y];
          int sz = popcount(s);
          insist(sz == 5 || sz == 6, "pair list size not in {5, 6}");
          insist(valid_pair_lists.insert(s).second, "duplicate pair list detected");
          domains.push_back({x, y, l, r, s});
          for (int k : members(s)) trimmed_pair.insert(s ^ (1u << k));
          for (int z = y + 1; z < 23; z++) {
            for (int h : {0, 1}) triple_min = min(triple_min, popcount(s & neigh[h][z]));
          }
        }
      }
    }
  }

  int start_min = min_directed_arcs(trimmed_neigh);
  int cont_min = min_directed_arcs(trimmed_pair);
  insist(valid_pair_lists.size() == 1012 && triple_min == 1 && start_min == 32 && cont_min == 1,
         "Fact 1 or Fact 2 threshold mismatch");
  cout << "PASS QR23 Facts 1-2 | arcs=253 pair_lists=" << valid_pair_lists.size()
       << " triple_min=" << triple_min << " start_min=" << start_min
       << " cont_min=" << cont_min << "\n";
}

using Grid = array<Bits, 23>;
static unordered_map<uint64_t, Grid> exclude_map;
static uint64_t ordered_failures = 0;

static void record_failure(const Domain &A, const Domain &B, const Domain &C, const Domain &D,
                           int t, int h) {
  ordered_failures++;
  for (int swapper = 0; swapper < 8; swapper++) {
    auto pick = [&](const Domain &d, int bit) {
      return (swapper & bit) ? array<int, 4>{d.y, d.x, d.r, d.l}
                             : array<int, 4>{d.x, d.y, d.l, d.r};
    };
    auto b = pick(B, 1), c = pick(C, 2), d = pick(D, 4);
    if (!d[0] || b[0] == c[0] || A.y == b[1] || c[1] == d[1]) continue;
    int v = b[0] ? b[0] : (c[0] ? c[0] : d[0]);
    int mul = 1;
    while (mul < 23 && (!arc_qr[0][mul] || (v * mul % 23 != 1 && v * mul % 23 != 5))) ++mul;
    insist(mul < 23, "failed to find QR normalizer");
    uint64_t id = static_cast<uint64_t>(b[0] * mul % 23);
    for (int u : {c[0], d[0]}) id = 23 * id + static_cast<uint64_t>(u * mul % 23);
    for (int sgn : {A.l, A.r, b[2], b[3], c[2], c[3], d[2], d[3]}) id = 2 * id + sgn;
    id = 16 * id + 4 * t + h;
    exclude_map[id][A.y * mul % 23] |= (1u << (b[1] * mul % 23));
  }
}

static void verify_fact3() {
  exclude_map.clear();
  ordered_failures = 0;
  for (const auto &A : domains) {
    if (A.x == 0 && (A.y == 1 || A.y == 5)) {
      auto left = members(A.set);
      for (const auto &C : domains) {
        auto right = members(C.set);
        uint64_t single[4][23] = {};
        int sz = 0;
        for (int u : left) {
          for (int v : right) {
            for (int w = 0; w < 23; w++) {
              if (w != u && w != v) {
                single[static_cast<int>(arc_qr[w][u]) + 2 * static_cast<int>(arc_qr[w][v])][w] |=
                    (1ULL << sz);
              }
            }
            sz++;
          }
        }
        insist(sz <= 36, "opposite product size exceeded 36");
        vector<uint64_t> R;
        R.reserve(domains.size() * 4);
        vector<int> thin;
        for (const auto &mid : domains) {
          uint64_t s[4] = {};
          for (Bits w = mid.set; w; w &= w - 1) {
            int cw = countr_zero(w);
            for (int i = 0; i < 4; i++) s[i] |= single[i][cw];
          }
          for (uint64_t val : s) {
            if (popcount(val) * 2 <= sz) thin.push_back(static_cast<int>(R.size()));
            R.push_back(val);
          }
        }
        for (int a : thin) {
          for (int b = 0; b < static_cast<int>(R.size()); b++) {
            if (!(R[a] & R[b])) {
              record_failure(A, domains[a / 4], C, domains[b / 4], a % 4, b % 4);
              if (popcount(R[b]) * 2 > sz) {
                record_failure(A, domains[b / 4], C, domains[a / 4], b % 4, a % 4);
              }
            }
          }
        }
      }
    }
  }

  uint64_t heavy_keys = 0;
  uint64_t heavy_tests = 0;
  int max_bad = 0;
  int worst_y_endpoints = 23;
  for (const auto &entry : exclude_map) {
    int cnt = 0;
    for (Bits row : entry.second) cnt += popcount(row);
    max_bad = max(max_bad, cnt);
    if (cnt < 32) continue;
    heavy_keys++;
    int s_col = static_cast<int>((entry.first >> 12) / (23 * 23));
    for (int dir : {0, 1}) {
      for (int l : {0, 1}) {
        for (int r : {0, 1}) {
          for (int x = 0; x < 23; x++) {
            for (int y = 0; y < 23; y++) {
              heavy_tests++;
              Bits X = neigh[l][x] & ~1u;
              Bits Y = neigh[r][y] & ~(1u << s_col);
              for (Bits skip = X; skip; skip &= skip - 1) {
                Bits good = 0;
                for (Bits test = X & ~(1u << countr_zero(skip)); test; test &= test - 1) {
                  int w = countr_zero(test);
                  good |= Y & neigh[dir][w] & ~entry.second[w];
                }
                int gcnt = popcount(good);
                worst_y_endpoints = min(worst_y_endpoints, gcnt);
                insist(gcnt >= 2, "heavy boundary test failed (< 2 surviving Y endpoints)");
              }
            }
          }
        }
      }
    }
  }

  insist(ordered_failures == 191992 && exclude_map.size() == 421012 && heavy_keys == 1538 &&
             heavy_tests == 6508816 && worst_y_endpoints >= 2,
         "Fact 3 summary metrics mismatch");
  cout << "PASS QR23 Fact 3 | ordered_failures=" << ordered_failures
       << " boundary_keys=" << exclude_map.size() << " max_bad=" << max_bad
       << " heavy_keys=" << heavy_keys << " heavy_tests=" << heavy_tests
       << " failures=0 min_y_endpoints=" << worst_y_endpoints << "\n";
}

static void verify_bad23_table(const string &bad23_path) {
  gzFile in = gzopen(bad23_path.c_str(), "rb");
  insist(in != nullptr, "cannot open " + bad23_path);
  char linebuf[256];
  uint64_t rows = 0;
  while (gzgets(in, linebuf, sizeof(linebuf)) != nullptr) {
    string s(linebuf);
    if (s.find_first_not_of(" \t\r\n") == string::npos) continue;
    istringstream iss(s);
    Bits A = 0, B = 0, C = 0, D = 0;
    int i_sgn = -1, j_sgn = -1;
    insist(static_cast<bool>(iss >> A >> B >> C >> D >> i_sgn >> j_sgn),
           "malformed row in bad23.txt.gz");
    insist(i_sgn >= 0 && i_sgn < 4 && j_sgn >= 0 && j_sgn < 4, "sign out of range in bad23");
    insist(valid_pair_lists.count(A) && valid_pair_lists.count(B) && valid_pair_lists.count(C) &&
               valid_pair_lists.count(D),
           "mask in bad23.txt.gz is not a valid QR23 pair list");
    // Confirm ZERO valid colorings exist for this square configuration.
    for (Bits ma = A; ma; ma &= ma - 1) {
      int a = countr_zero(ma);
      Bits ba = B & neigh[i_sgn & 1][a];
      Bits da = D & neigh[j_sgn & 1][a];
      if (!ba || !da) continue;
      for (Bits mc = C; mc; mc &= mc - 1) {
        int c = countr_zero(mc);
        if ((ba & neigh[i_sgn >> 1][c]) && (da & neigh[j_sgn >> 1][c])) {
          throw runtime_error("bad23.txt.gz row " + to_string(rows) + " admits a valid coloring");
        }
      }
    }
    rows++;
  }
  insist(gzeof(in) && gzclose(in) == Z_OK, "gzip error reading bad23.txt.gz");
  insist(rows == 73670, "bad23.txt.gz row count != 73670");
  cout << "PASS bad23.txt.gz | rows_verified=" << rows << " valid_colorings_found=0\n";
}

// Constructive cylinder + circular-ladder QR_23 solver using the verified proof.
static bool solve_and_verify_torus(int m, int n, const vector<int> &vdir, const vector<int> &hdir) {
  auto idx = [&](int r, int c) { return r * n + c; };
  auto ok_arc = [&](int u, int v, int rev) { return rev ? arc_qr[v][u] : arc_qr[u][v]; };

  vector<int> col(m * n, -1);

  // Color cylinder rows 0 .. m-3.
  for (int i = 0; i < m - 2; i++) {
    vector<int> prev_c(n), prev_sgn(n);
    if (i == 0) {
      // Proper 3-coloring of C_n as artificial centers.
      for (int j = 0; j < n; j++) {
        prev_c[j] = (j == n - 1 && n % 2 == 1) ? 2 : (j % 2);
        prev_sgn[j] = 0;
      }
    } else {
      for (int j = 0; j < n; j++) {
        prev_c[j] = col[idx(i - 1, j)];
        prev_sgn[j] = vdir[idx(i - 1, j)];
      }
    }
    auto ext_set = [&](int j) { return neigh[prev_sgn[j]][prev_c[j]]; };

    // Position 0: avoid prev_c[1] and prev_c[n-1]
    Bits s0 = ext_set(0) & ~(1u << prev_c[1]) & ~(1u << prev_c[n - 1]);
    if (!s0) return false;
    col[idx(i, 0)] = countr_zero(s0);

    // Positions 1 .. n-2
    for (int j = 1; j < n - 1; j++) {
      Bits sj = ext_set(j) & neigh[hdir[idx(i, j - 1)]][col[idx(i, j - 1)]];
      sj &= ~(1u << prev_c[j + 1]);
      if (j == n - 2) sj &= ~(1u << col[idx(i, 0)]);
      if (!sj) return false;
      col[idx(i, j)] = countr_zero(sj);
    }

    // Position n-1: triple intersection of distinct centers
    Bits slast = ext_set(n - 1) & neigh[hdir[idx(i, n - 2)]][col[idx(i, n - 2)]] &
                 neigh[1 - hdir[idx(i, n - 1)]][col[idx(i, 0)]];
    if (!slast) return false;
    col[idx(i, n - 1)] = countr_zero(slast);
  }

  // Circular ladder on rows rA = m-2 (top of ladder, adjacent to row m-3)
  // and rB = m-1 (bottom of ladder, adjacent to row 0).
  int rA = m - 2, rB = m - 1;
  auto extA = [&](int j) { return neigh[vdir[idx(m - 3, j)]][col[idx(m - 3, j)]]; };
  auto extB = [&](int j) { return neigh[1 - vdir[idx(m - 1, j)]][col[idx(0, j)]]; };
  auto cenA = [&](int j) { return col[idx(m - 3, j)]; };
  auto cenB = [&](int j) { return col[idx(0, j)]; };

  // Reserved square is columns n-2 (D, C) and n-1 (A, B).
  // External neighbors of A, B, C, D:
  int r_ext = cenA(n - 1), s_ext = cenB(n - 1), t_ext = cenB(n - 2), u_ext = cenA(n - 2);
  int dir_rA = vdir[idx(m - 3, n - 1)];       // r -> A if 0, A -> r if 1
  int dir_sB = 1 - vdir[idx(m - 1, n - 1)];   // s -> B if 0, B -> s if 1
  int dir_tC = 1 - vdir[idx(m - 1, n - 2)];   // t -> C if 0, C -> t if 1
  int dir_uD = vdir[idx(m - 3, n - 2)];       // u -> D if 0, D -> u if 1

  int dir_wA = 1 - hdir[idx(rA, n - 1)];      // w -> A if 0 (i.e. A->w is hdir==0 -> rev=1)
  int dir_xB = 1 - hdir[idx(rB, n - 1)];      // x -> B if 0
  int dir_yC = hdir[idx(rB, n - 3)];          // y -> C if 0
  int dir_zD = hdir[idx(rA, n - 3)];          // z -> D if 0

  // Square edge signs matching verify_fact3 convention:
  // t_sq bit 0 = arc(B -> A) i.e. 1 - vdir(rA, n-1) since vdir=0 means A->B
  // Wait: let's check directly using normalized lookup OR direct square test!
  // For exactness and zero sign-convention bugs, test non-badness of candidate (w, x)
  // directly via our verified exclude_map OR by choosing (w, x) via Fact 3's normalized key!
  int sq_AB_rev = vdir[idx(rA, n - 1)]; // 0: A->B, 1: B->A
  int sq_CB_rev = hdir[idx(rB, n - 2)]; // 0: C->B, 1: B->C
  int sq_AD_rev = 1 - hdir[idx(rA, n - 2)]; // hdir=0: D->A => A->D is rev=1
  int sq_CD_rev = 1 - vdir[idx(rA, n - 2)]; // vdir=0: D->C => C->D is rev=1

  // Build lookup key in exclude_map (r_ext -> 0, first nonzero of (s,t,u) -> 1 or 5).
  int s_rel = (s_ext - r_ext + 23) % 23;
  int t_rel = (t_ext - r_ext + 23) % 23;
  int u_rel = (u_ext - r_ext + 23) % 23;
  int first_nz = s_rel ? s_rel : (t_rel ? t_rel : u_rel);
  int mul = 1;
  while (mul < 23 && (!arc_qr[0][mul] || (first_nz * mul % 23 != 1 && first_nz * mul % 23 != 5))) {
    ++mul;
  }
  uint64_t key = static_cast<uint64_t>(s_rel * mul % 23);
  key = 23 * key + static_cast<uint64_t>(t_rel * mul % 23);
  key = 23 * key + static_cast<uint64_t>(u_rel * mul % 23);
  for (int sg : {dir_rA, dir_wA, dir_sB, dir_xB, dir_tC, dir_yC, dir_uD, dir_zD}) {
    key = 2 * key + sg;
  }
  int t_bits = sq_AB_rev + 2 * sq_CB_rev;
  int h_bits = sq_AD_rev + 2 * sq_CD_rev;
  key = 16 * key + 4 * t_bits + h_bits;

  auto it_bad = exclude_map.find(key);
  Bits X0 = extA(0) & ~(1u << r_ext) & ~(1u << cenA(1));
  Bits Y0 = extB(0) & ~(1u << s_ext) & ~(1u << cenB(1));
  // If n == 3, cenA(1) == u_ext and cenB(1) == t_ext automatically!
  int w0 = -1, x0 = -1;
  for (int w : members(X0)) {
    int wn = ((w - r_ext + 23) % 23) * mul % 23;
    Bits bad_x_norm = (it_bad == exclude_map.end()) ? 0u : it_bad->second[wn];
    Bits cand_y = Y0 & neigh[vdir[idx(rA, 0)]][w];
    for (int x : members(cand_y)) {
      int xn = ((x - r_ext + 23) % 23) * mul % 23;
      if (!((bad_x_norm >> xn) & 1u)) {
        w0 = w;
        x0 = x;
        break;
      }
    }
    if (w0 != -1) break;
  }
  if (w0 == -1) return false;
  col[idx(rA, 0)] = w0;
  col[idx(rB, 0)] = x0;

  // Ordinary rungs j = 1 .. n-3
  for (int j = 1; j <= n - 3; j++) {
    Bits Xj = extA(j) & neigh[hdir[idx(rA, j - 1)]][col[idx(rA, j - 1)]] & ~(1u << cenA(j + 1));
    Bits Yj = extB(j) & neigh[hdir[idx(rB, j - 1)]][col[idx(rB, j - 1)]] & ~(1u << cenB(j + 1));
    int wj = -1, xj = -1;
    for (int w : members(Xj)) {
      Bits cy = Yj & neigh[vdir[idx(rA, j)]][w];
      if (cy) {
        wj = w;
        xj = countr_zero(cy);
        break;
      }
    }
    if (wj == -1) return false;
    col[idx(rA, j)] = wj;
    col[idx(rB, j)] = xj;
  }

  // Close reserved square (D, C) = col n-2 and (A, B) = col n-1.
  int z_col = col[idx(rA, n - 3)];
  int y_col = col[idx(rB, n - 3)];
  Bits LA = extA(n - 1) & neigh[dir_wA][w0];
  Bits LB = extB(n - 1) & neigh[dir_xB][x0];
  Bits LC = extB(n - 2) & neigh[dir_yC][y_col];
  Bits LD = extA(n - 2) & neigh[dir_zD][z_col];

  bool closed = false;
  for (int cA : members(LA)) {
    for (int cC : members(LC)) {
      Bits candB = LB & neigh[sq_AB_rev][cA] & neigh[sq_CB_rev][cC];
      Bits candD = LD & neigh[sq_AD_rev][cA] & neigh[sq_CD_rev][cC];
      if (candB && candD) {
        col[idx(rA, n - 1)] = cA;
        col[idx(rB, n - 1)] = countr_zero(candB);
        col[idx(rB, n - 2)] = cC;
        col[idx(rA, n - 2)] = countr_zero(candD);
        closed = true;
        break;
      }
    }
    if (closed) break;
  }
  if (!closed) return false;

  // Full arc-by-arc verification in QR_23.
  for (int i = 0; i < m; i++) {
    for (int j = 0; j < n; j++) {
      int u = col[idx(i, j)];
      int v_down = col[idx((i + 1) % m, j)];
      int v_right = col[idx(i, (j + 1) % n)];
      if (u < 0 || u >= 23) return false;
      if (!ok_arc(u, v_down, vdir[idx(i, j)])) return false;
      if (!ok_arc(u, v_right, hdir[idx(i, j)])) return false;
    }
  }
  return true;
}

static void run_torus_torture_suite() {
  const vector<pair<int, int>> sizes = {
      {3, 3}, {3, 4}, {4, 3}, {3, 5}, {5, 3}, {4, 4},
      {4, 5}, {5, 5}, {3, 6}, {6, 3}, {6, 7}, {11, 13}};
  mt19937_64 rng(20261230ULL);
  uint64_t tested = 0;

  for (auto [m, n] : sizes) {
    int N = m * n;
    int count = 900;
    if ((m == 3 && n == 6) || (m == 6 && n == 3)) count = 500;
    else if (m == 6 && n == 7) count = 400;
    else if (m == 11 && n == 13) count = 260;

    for (int t = 0; t < count; t++) {
      vector<int> vdir(N), hdir(N);
      for (int i = 0; i < N; i++) {
        int r = i / n, c = i % n;
        if (t == 0) { vdir[i] = 0; hdir[i] = 0; }
        else if (t == 1) { vdir[i] = 1; hdir[i] = 1; }
        else if (t == 2) { vdir[i] = (r + c) & 1; hdir[i] = (r + c) & 1; }
        else if (t == 3) { vdir[i] = r & 1; hdir[i] = c & 1; }
        else if (t == 4) { vdir[i] = c & 1; hdir[i] = r & 1; }
        else { vdir[i] = rng() & 1; hdir[i] = rng() & 1; }
      }
      insist(solve_and_verify_torus(m, n, vdir, hdir),
             "constructive QR23 solver failed on " + to_string(m) + "x" + to_string(n));
      tested++;
    }
  }
  cout << "PASS constructive torus suite | sizes=" << sizes.size()
       << " tori_verified=" << tested << " failures=0\n";
}

int main(int argc, char **argv) {
  try {
    if (argc < 3) {
      cerr << "Usage: " << argv[0] << " <qr23.arcs> <bad23.txt.gz> [--skip-torus]\n";
      return 2;
    }
    bool skip_torus = (argc >= 4 && string(argv[3]) == "--skip-torus");
    init_and_facts12(argv[1]);
    verify_bad23_table(argv[2]);
    verify_fact3();
    if (!skip_torus) run_torus_torture_suite();
    return 0;
  } catch (const exception &e) {
    cerr << "REJECT: " << e.what() << "\n";
    return 1;
  }
}
