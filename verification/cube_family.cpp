// Explicit parity-split harmonious coloring generator for hypercubes Q_1..Q_16.
// Coordinates are indexed 0..d-1; coordinate 0 and powers of two are recovered
// from the Hamming syndrome H(v) and vertex parity.
#include <bit>
#include <cstdint>
#include <iostream>

using namespace std;

int main() {
  for (unsigned d = 1; d <= 16; d++) {
    int s = (d <= 1) ? 0 : static_cast<int>(bit_width(d - 1));
    int a = (static_cast<int>(d) - 1 - s) / 2;
    cout << d;
    for (unsigned v = 0; v < (1u << d); v++) {
      unsigned h = 0, aux = 0;
      for (unsigned j = 1; j < d; j++) {
        if (!has_single_bit(j)) aux = 2 * aux + ((v >> j) & 1);
        if ((v >> j) & 1) h ^= j;
      }
      unsigned col = (popcount(v) & 1) ? ((1u << a) + (aux >> a)) : (aux & ((1u << a) - 1));
      cout << " " << ((col << s) + h);
    }
    cout << "\n";
  }
}
