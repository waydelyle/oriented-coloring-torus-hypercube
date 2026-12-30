// Standalone verifier for exact hypercube upper bounds (Q_3 and Q_4).
// Independently computes Burnside orbit counts over GF(2), confirms full
// disjoint switching-class coverage (32 for Q_3, 131,072 for Q_4), and replays
// all pushable maps (6 + 560) and ordinary maps (384 + 9,175,040).
//
// Usage: verify_hypercube_ub <cert_dir> [--dim 3|4]
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
#include <zlib.h>

using namespace std;
using Word = uint64_t;

static void require_cond(bool ok, const string &why) {
  if (!ok) throw runtime_error(why);
}

struct Cube {
  int D, N, E, Cdim;
  vector<int> a, b;
  vector<Word> squares;
  Word all_edges;

  explicit Cube(int d) : D(d), N(1 << d) {
    for (int x = 0; x < N; x++) {
      for (int h = 1; h < N; h <<= 1) {
        if (!(x & h)) {
          a.push_back(x);
          b.push_back(x + h);
        }
      }
    }
    E = static_cast<int>(a.size());
    Cdim = E - N + 1;
    all_edges = (1ULL << E) - 1;
    for (int x = 0; x < N; x++) {
      for (int h = 1; h < N; h <<= 1) {
        for (int j = h << 1; j < N; j <<= 1) {
          if (!(x & (h | j))) {
            squares.push_back(bit(x, x + h) | bit(x, x + j) |
                              bit(x + h, x + h + j) | bit(x + j, x + h + j));
          }
        }
      }
    }
  }

  Word bit(int x, int y) const {
    for (int k = 0; k < E; k++) {
      if ((x == a[k] && y == b[k]) || (y == a[k] && x == b[k])) return 1ULL << k;
    }
    throw runtime_error("non-edge");
  }

  int edge_index(int x, int y) const {
    for (int k = 0; k < E; k++) {
      if ((x == a[k] && y == b[k]) || (y == a[k] && x == b[k])) return k;
    }
    throw runtime_error("non-edge");
  }

  Word signature(Word mask) const {
    Word f = 0;
    for (Word s : squares) f = (f << 1) | static_cast<Word>(__builtin_parityll(mask & s));
    return f;
  }

  // Independent Burnside orbit count over Aut(Q_d) = Z_2^d rtimes S_d acting
  // linearly on the switching-class quotient F_2^E / im(delta) ~= F_2^{E-V+1}.
  uint64_t burnside_orbits() const {
    // Build a basis of Cdim = E - N + 1 non-tree edges via BFS spanning tree.
    vector<bool> vis(N, false);
    vector<bool> in_tree(E, false);
    vector<int> q{0};
    vis[0] = true;
    for (size_t qi = 0; qi < q.size(); qi++) {
      int u = q[qi];
      for (int e = 0; e < E; e++) {
        int v = (a[e] == u) ? b[e] : ((b[e] == u) ? a[e] : -1);
        if (v >= 0 && !vis[v]) {
          vis[v] = true;
          in_tree[e] = true;
          q.push_back(v);
        }
      }
    }
    vector<int> non_tree;
    for (int e = 0; e < E; e++) {
      if (!in_tree[e]) non_tree.push_back(e);
    }
    require_cond(static_cast<int>(non_tree.size()) == Cdim, "spanning tree size mismatch");

    // Fundamental cycle for each non-tree edge (equivalently: projection of any
    // edge vector onto F_2^{Cdim} modulo cuts is computed by zeroing tree edges
    // via a unique cut rooted at vertex 0).
    auto reduce_mod_cuts = [&](Word edge_mask) -> uint32_t {
      vector<int> pot(N, -1);
      pot[0] = 0;
      vector<int> bfs{0};
      for (size_t qi = 0; qi < bfs.size(); qi++) {
        int u = bfs[qi];
        for (int e = 0; e < E; e++) {
          if (!in_tree[e]) continue;
          int v = (a[e] == u) ? b[e] : ((b[e] == u) ? a[e] : -1);
          if (v >= 0 && pot[v] == -1) {
            pot[v] = pot[u] ^ static_cast<int>((edge_mask >> e) & 1ULL);
            bfs.push_back(v);
          }
        }
      }
      uint32_t coords = 0;
      for (int i = 0; i < Cdim; i++) {
        int e = non_tree[i];
        int bitval = static_cast<int>((edge_mask >> e) & 1ULL) ^ pot[a[e]] ^ pot[b[e]];
        if (bitval) coords |= (1u << i);
      }
      return coords;
    };

    // Every automorphism g(x) = perm(x) ^ t induces a linear map M_g on F_2^{Cdim}.
    vector<int> perm(D);
    iota(perm.begin(), perm.end(), 0);
    uint64_t fixed_sum = 0;
    uint64_t group_size = 0;
    do {
      for (int trans = 0; trans < N; trans++) {
        group_size++;
        auto apply_v = [&](int x) {
          int y = 0;
          for (int i = 0; i < D; i++) {
            if ((x >> i) & 1) y |= (1 << perm[i]);
          }
          return y ^ trans;
        };
        // Compute columns of (M_g + I) on the standard basis of F_2^{Cdim}.
        vector<uint32_t> cols(Cdim, 0);
        for (int i = 0; i < Cdim; i++) {
          int e = non_tree[i];
          int u2 = apply_v(a[e]), v2 = apply_v(b[e]);
          int e2 = edge_index(u2, v2);
          uint32_t img = reduce_mod_cuts(1ULL << e2);
          cols[i] = img ^ (1u << i);
        }
        // Rank over GF(2)
        int rank = 0;
        for (int bitpos = 0; bitpos < Cdim; bitpos++) {
          int piv = -1;
          for (int r = rank; r < Cdim; r++) {
            if ((cols[r] >> bitpos) & 1u) {
              piv = r;
              break;
            }
          }
          if (piv == -1) continue;
          swap(cols[rank], cols[piv]);
          for (int r = 0; r < Cdim; r++) {
            if (r != rank && ((cols[r] >> bitpos) & 1u)) cols[r] ^= cols[rank];
          }
          rank++;
        }
        int nullity = Cdim - rank;
        fixed_sum += (1ULL << nullity);
      }
    } while (next_permutation(perm.begin(), perm.end()));

    require_cond(fixed_sum % group_size == 0, "Burnside divisibility error");
    return fixed_sum / group_size;
  }

  int transform_gen(int x, int g) const {
    if (g < D) return x ^ (1 << g);
    int h = 1 << (g - D);
    return (((x & h) != 0) == ((x & (2 * h)) != 0)) ? x : (x ^ (3 * h));
  }

  void expand_orbit(Word root, set<Word> &seen) const {
    require_cond(seen.insert(signature(root)).second, "duplicate switching-class orbit");
    vector<Word> todo{root};
    while (!todo.empty()) {
      Word x = todo.back();
      todo.pop_back();
      for (int g = 0; g < 2 * D - 1; g++) {
        Word y = 0;
        for (int e = 0; e < E; e++) {
          int u = transform_gen(a[e], g), v = transform_gen(b[e], g);
          if ((u > v) != static_cast<bool>((x >> e) & 1ULL)) y |= bit(u, v);
        }
        if (seen.insert(signature(y)).second) todo.push_back(y);
      }
    }
  }

  void check_map(Word root, int push_mask, Word packed_colors, int max_colors) const {
    unsigned char c[16];
    unsigned out_mask[16] = {};
    for (int v = 0; v < N; v++) {
      c[v] = static_cast<unsigned char>(packed_colors & 15ULL);
      packed_colors >>= 4;
      if (c[v] >= max_colors) throw runtime_error("color out of range");
    }
    if (packed_colors != 0) throw runtime_error("nonzero high bits in packed colors");
    for (int e = 0; e < E; e++) {
      int u = c[a[e]], v = c[b[e]];
      if (((root >> e) ^ (push_mask >> a[e]) ^ (push_mask >> b[e])) & 1ULL) swap(u, v);
      if (u == v) {
        throw runtime_error("monochromatic edge at root=" + to_string(root) +
                            " cut=" + to_string(push_mask) + " edge=" + to_string(e));
      }
      if (out_mask[v] & (1u << u)) {
        throw runtime_error("opposing arcs between colors at root=" + to_string(root) +
                            " cut=" + to_string(push_mask) + " edge=" + to_string(e));
      }
      out_mask[u] |= (1u << v);
    }
  }

  void verify(const string &cert_dir, int ko, int kp) const {
    uint64_t expected_orbits = burnside_orbits();
    string prefix = cert_dir + "/q" + to_string(D);
    ifstream table(prefix + ".txt", ios::binary);
    require_cond(static_cast<bool>(table), "cannot open " + prefix + ".txt");
    string raw_table((istreambuf_iterator<char>(table)), istreambuf_iterator<char>());
    require_cond(!raw_table.empty() && raw_table.back() == '\n',
                 prefix + ".txt must be non-empty and end with LF");
    require_cond(raw_table.find('\r') == string::npos && raw_table.find('\0') == string::npos,
                 prefix + ".txt contains forbidden CR or NUL byte");

    auto parse_canon_u64 = [](const string &tok, Word &out) -> bool {
      if (tok.empty()) return false;
      if (tok.size() > 1 && tok[0] == '0') return false;
      Word v = 0;
      for (char ch : tok) {
        if (ch < '0' || ch > '9') return false;
        Word d = static_cast<Word>(ch - '0');
        if (v > (numeric_limits<Word>::max() - d) / 10) return false;
        v = v * 10 + d;
      }
      out = v;
      return true;
    };

    string bin_path = prefix + (D == 4 ? ".bin.gz" : ".bin");
    gzFile in = gzopen(bin_path.c_str(), "rb");
    require_cond(in != nullptr, "cannot open " + bin_path);

    set<Word> seen;
    Word root = 0, push_mask = 0, code = 0;
    uint64_t reps = 0, ordinary_count = 0;
    const size_t maps_per_rep = 1ULL << (N - 2);
    const size_t bytes_per_map = static_cast<size_t>(N / 2);
    vector<unsigned char> buf(maps_per_rep * bytes_per_map);

    size_t tpos = 0;
    while (tpos < raw_table.size()) {
      size_t nl = raw_table.find('\n', tpos);
      require_cond(nl != string::npos, "missing LF in " + prefix + ".txt");
      string line = raw_table.substr(tpos, nl - tpos);
      tpos = nl + 1;
      require_cond(!line.empty() && line.front() != ' ' && line.back() != ' ',
                   "malformed whitespace in " + prefix + ".txt");
      size_t s1 = line.find(' ');
      require_cond(s1 != string::npos, "truncated orbit table line");
      size_t s2 = line.find(' ', s1 + 1);
      require_cond(s2 != string::npos && line.find(' ', s2 + 1) == string::npos,
                   "orbit table line must have exactly 3 space-separated integers");
      require_cond(parse_canon_u64(line.substr(0, s1), root) &&
                       parse_canon_u64(line.substr(s1 + 1, s2 - s1 - 1), push_mask) &&
                       parse_canon_u64(line.substr(s2 + 1), code),
                   "non-canonical integer in " + prefix + ".txt");
      require_cond(root <= all_edges && push_mask < (1ULL << N), "orbit entry out of range");
      expand_orbit(root, seen);
      check_map(root, static_cast<int>(push_mask), code, kp);
      reps++;

      int nread = gzread(in, buf.data(), static_cast<unsigned>(buf.size()));
      require_cond(nread == static_cast<int>(buf.size()), "truncated ordinary map stream");
      size_t pos = 0;
      for (size_t t = 0; t < maps_per_rep; t++) {
        Word f = 0;
        for (size_t j = 0; j < bytes_per_map; j++) {
          f |= static_cast<Word>(buf[pos++]) << (8 * j);
        }
        check_map(root, static_cast<int>(4 * t), f, ko);
        ordinary_count++;
      }
    }

    int extra = gzgetc(in);
    bool eof_ok = gzeof(in);
    int close_rc = gzclose(in);
    require_cond(extra == -1 && eof_ok && close_rc == Z_OK,
                 "trailing data or gzip error in " + bin_path);
    require_cond(reps == expected_orbits,
                 "orbit count mismatch: got " + to_string(reps) + " expected " +
                     to_string(expected_orbits));
    require_cond(seen.size() == (1ULL << Cdim),
                 "incomplete switching-class coverage: " + to_string(seen.size()) + " / " +
                     to_string(1ULL << Cdim));

    uint64_t total_orientations = static_cast<uint64_t>(seen.size()) << (N - 1);
    cout << "PASS Q_" << D << " burnside_orbits=" << expected_orbits
         << " reps=" << reps << " switching_classes=" << seen.size()
         << " push_maps=" << reps << " ordinary_maps=" << ordinary_count
         << " orientations_covered=" << total_orientations
         << " chi_o<=" << ko << " chi_p<=" << kp << "\n";
  }
};

int main(int argc, char **argv) {
  try {
    if (argc < 2) {
      cerr << "Usage: " << argv[0] << " <cert_dir> [--dim 3|4]\n";
      return 2;
    }
    string cert_dir = argv[1];
    int only_dim = 0;
    if (argc >= 4 && string(argv[2]) == "--dim") {
      only_dim = stoi(argv[3]);
    }
    if (only_dim == 0 || only_dim == 3) Cube(3).verify(cert_dir, 7, 5);
    if (only_dim == 0 || only_dim == 4) Cube(4).verify(cert_dir, 9, 8);
    return 0;
  } catch (const exception &e) {
    cerr << "REJECT: " << e.what() << "\n";
    return 1;
  }
}
