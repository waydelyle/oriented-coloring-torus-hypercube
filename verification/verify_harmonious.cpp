// Standalone verifier for the explicit parity-split harmonious coloring of Q_d:
//   1. Checks all 16 serialized colorings in certificates/family.txt.gz (d=1..16).
//   2. Explicitly implements encoder and unordered-pair edge decoder and verifies
//      100% unique edge recovery for d=1..18 (up to 2,359,296 edges on Q_18).
//   3. Verifies U(d) / sqrt(d * 2^d) < 3 / sqrt(2) for d=1..10,000.
//
// Usage: verify_harmonious <family.txt.gz>
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>
#include <zlib.h>

using namespace std;

static void require_cond(bool ok, const string &why) {
  if (!ok) throw runtime_error(why);
}

static uint32_t encode_vertex(unsigned d, uint32_t v) {
  unsigned s = (d <= 1) ? 0u : static_cast<unsigned>(bit_width(d - 1));
  unsigned h = d - 1 - s;
  unsigned a = h / 2;
  uint32_t syndrome = 0;
  uint32_t aux = 0;
  for (unsigned j = 1; j < d; j++) {
    uint32_t bit = (v >> j) & 1u;
    if (!has_single_bit(j)) aux = (aux << 1) | bit;
    if (bit) syndrome ^= j;
  }
  uint32_t col = (popcount(v) & 1) ? ((1u << a) + (aux >> a)) : (aux & ((1u << a) - 1u));
  return (col << s) | syndrome;
}

// Recover unordered edge {u_even, w_odd} solely from the unordered color pair {c1, c2}.
static pair<uint32_t, uint32_t> decode_edge(unsigned d, uint32_t c1, uint32_t c2) {
  unsigned s = (d <= 1) ? 0u : static_cast<unsigned>(bit_width(d - 1));
  unsigned h = d - 1 - s;
  unsigned a = h / 2;
  unsigned b = h - a;
  uint32_t smask = (1u << s) - 1u;

  uint32_t col1 = c1 >> s, h1 = c1 & smask;
  uint32_t col2 = c2 >> s, h2 = c2 & smask;

  // Disjoint parity palettes: even vertices have col < 2^a, odd have col >= 2^a.
  bool odd1 = (col1 >= (1u << a));
  bool odd2 = (col2 >= (1u << a));
  require_cond(odd1 != odd2, "decoder received same-parity color pair");
  if (odd1) {
    swap(col1, col2);
    swap(h1, h2);
  }
  uint32_t b1_u = col1;
  uint32_t b2_w = col2 - (1u << a);

  // Flipped coordinate index f = H(u) ^ H(w).
  unsigned f = h1 ^ h2;
  require_cond(f < d, "decoded flipped coordinate out of range");

  // Reconstruct the list of non-power-of-two nonzero coordinates in order.
  vector<unsigned> free_coords;
  free_coords.reserve(h);
  for (unsigned j = 1; j < d; j++) {
    if (!has_single_bit(j)) free_coords.push_back(j);
  }
  // In encode_vertex, aux shifts left across free_coords[0..h-1].
  // Thus low 'a' bits of aux are free_coords[b..h-1] (block B1 stored at even vertex),
  // and high 'b' bits (aux >> a) are free_coords[0..b-1] (block B2 stored at odd vertex).
  uint32_t u = 0;
  for (unsigned idx = 0; idx < b; idx++) {
    unsigned coord = free_coords[idx];
    uint32_t bit_w = (b2_w >> (b - 1 - idx)) & 1u;
    uint32_t bit_u = (coord == f) ? (bit_w ^ 1u) : bit_w;
    if (bit_u) u |= (1u << coord);
  }
  for (unsigned idx = 0; idx < a; idx++) {
    unsigned coord = free_coords[b + idx];
    uint32_t bit_u = (b1_u >> (a - 1 - idx)) & 1u;
    if (bit_u) u |= (1u << coord);
  }

  // Subtract XOR contribution of recovered free coordinates from H(u) to obtain
  // the power-of-two coordinates directly.
  uint32_t rem = h1;
  for (unsigned coord : free_coords) {
    if ((u >> coord) & 1u) rem ^= coord;
  }
  for (unsigned k = 0; k < s; k++) {
    if ((rem >> k) & 1u) u |= (1u << (1u << k));
  }

  // Even Hamming weight determines coordinate 0 uniquely.
  if (popcount(u) & 1) u |= 1u;
  uint32_t w = u ^ (1u << f);
  return {u, w};
}

static void verify_serialized_file(const string &path) {
  gzFile in = gzopen(path.c_str(), "rb");
  require_cond(in != nullptr, "cannot open " + path);

  string content;
  char chunk[65536];
  int n;
  while ((n = gzread(in, chunk, sizeof(chunk))) > 0) content.append(chunk, n);
  require_cond(n == 0 && gzclose(in) == Z_OK, "gzip read error in " + path);

  istringstream iss(content);
  string line;
  unsigned expected_d = 1;
  uint64_t q16_pairs = 0;
  uint32_t q16_colors = 0;

  while (getline(iss, line)) {
    if (line.empty()) continue;
    istringstream lss(line);
    unsigned d = 0;
    require_cond(static_cast<bool>(lss >> d) && d == expected_d, "dimension mismatch");
    unsigned s = (d <= 1) ? 0u : static_cast<unsigned>(bit_width(d - 1));
    unsigned h = d - 1 - s;
    uint32_t U = (1u << s) * ((1u << (h / 2)) + (1u << ((h + 1) / 2)));
    uint32_t N = 1u << d;

    vector<uint32_t> col(N);
    vector<bool> seen_color(U, false);
    for (uint32_t v = 0; v < N; v++) {
      require_cond(static_cast<bool>(lss >> col[v]), "truncated vertex colors");
      require_cond(col[v] < U, "color out of range");
      seen_color[col[v]] = true;
    }
    uint32_t extra;
    require_cond(!(lss >> extra), "trailing data on line");
    for (uint32_t c = 0; c < U; c++) require_cond(seen_color[c], "unused palette color");

    unordered_set<uint64_t> pairs;
    pairs.reserve(static_cast<size_t>(d) * (N / 2) * 2);
    for (uint32_t v = 0; v < N; v++) {
      for (unsigned j = 0; j < d; j++) {
        uint32_t u = v ^ (1u << j);
        if (u < v) {
          uint32_t a = col[u], b = col[v];
          require_cond(a != b, "monochromatic edge in serialized family");
          if (a > b) swap(a, b);
          uint64_t key = (static_cast<uint64_t>(a) << 32) | b;
          require_cond(pairs.insert(key).second, "duplicate unordered edge color pair");
        }
      }
    }
    uint64_t expected_edges = static_cast<uint64_t>(d) * (N / 2);
    require_cond(pairs.size() == expected_edges, "edge pair count mismatch");
    if (d == 16) {
      q16_pairs = pairs.size();
      q16_colors = U;
    }
    expected_d++;
  }
  require_cond(expected_d == 17, "expected dimensions 1..16 in family.txt.gz");
  cout << "PASS serialized family.txt.gz d=1..16 | Q_16 colors=" << q16_colors
       << " distinct_edge_pairs=" << q16_pairs << "\n";
}

int main(int argc, char **argv) {
  try {
    if (argc != 2) {
      cerr << "Usage: " << argv[0] << " <family.txt.gz>\n";
      return 2;
    }
    verify_serialized_file(argv[1]);

    // Explicit edge-recovery verification for d = 1..18.
    uint64_t q18_edges = 0;
    uint32_t q18_colors = 0;
    for (unsigned d = 1; d <= 18; d++) {
      unsigned s = (d <= 1) ? 0u : static_cast<unsigned>(bit_width(d - 1));
      unsigned h = d - 1 - s;
      uint32_t U = (1u << s) * ((1u << (h / 2)) + (1u << ((h + 1) / 2)));
      uint32_t N = 1u << d;
      vector<uint32_t> col(N);
      for (uint32_t v = 0; v < N; v++) {
        col[v] = encode_vertex(d, v);
        require_cond(col[v] < U, "encoded color out of range");
      }
      uint64_t decoded_edges = 0;
      for (uint32_t v = 0; v < N; v++) {
        if (popcount(v) & 1) continue; // iterate each undirected edge once from its even endpoint
        for (unsigned j = 0; j < d; j++) {
          uint32_t w = v ^ (1u << j);
          auto [ru, rw] = decode_edge(d, col[v], col[w]);
          require_cond(ru == v && rw == w, "forward edge decoding mismatch");
          auto [ru2, rw2] = decode_edge(d, col[w], col[v]);
          require_cond(ru2 == v && rw2 == w, "unordered pair edge decoding mismatch");
          decoded_edges++;
        }
      }
      uint64_t expected_edges = static_cast<uint64_t>(d) * (N / 2);
      require_cond(decoded_edges == expected_edges, "decoded edge count mismatch");
      if (d == 18) {
        q18_edges = decoded_edges;
        q18_colors = U;
      }
    }
    cout << "PASS explicit edge decoding d=1..18 | Q_18 colors=" << q18_colors
         << " decoded_edges=" << q18_edges << "\n";

    // Asymptotic ratio check U(d) / sqrt(d * 2^d) < 3 / sqrt(2) for d = 1..10,000.
    const double limit = 3.0 / sqrt(2.0);
    double max_ratio = 0.0;
    int argmax_d = 0;
    for (int d = 1; d <= 10000; d++) {
      int s = (d <= 1) ? 0 : static_cast<int>(bit_width(static_cast<unsigned>(d - 1)));
      int h = d - 1 - s;
      int a = h / 2;
      int b = h - a;
      // U(d) = 2^s * 2^a * (1 + 2^{b-a}), so log2(U(d) / sqrt(d * 2^d))
      //      = s + a + log2(1 + (b-a==0 ? 1 : 2)) - 0.5*(log2(d) + d).
      double log2_ratio = static_cast<double>(s + a) + log2(b == a ? 2.0 : 3.0) -
                          0.5 * (log2(static_cast<double>(d)) + static_cast<double>(d));
      double ratio = exp2(log2_ratio);
      require_cond(ratio < limit, "ratio exceeded 3/sqrt(2)");
      if (ratio > max_ratio) {
        max_ratio = ratio;
        argmax_d = d;
      }
    }
    cout << fixed << setprecision(5)
         << "PASS ratio check d=1..10000 | max_ratio=" << max_ratio
         << " at d=" << argmax_d << " < 3/sqrt(2)=" << limit << "\n";
    return 0;
  } catch (const exception &e) {
    cerr << "REJECT: " << e.what() << "\n";
    return 1;
  }
}
