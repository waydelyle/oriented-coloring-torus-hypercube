# Oriented, Pushable, and Harmonious Coloring Bounds for Toroidal Grids and Hypercubes

**Author:** Wayde Lyle (Independent, Isle of Man; ORCID `0009-0002-3379-4540`)

---

## Abstract

We present machine-checked proofs, SAT/DRAT certificates, complete symmetry-orbit witness tables, and standalone C++20/Python verifiers for three results on oriented, pushable, and harmonious graph colorings:

1. **Toroidal Grids (`C_m x C_n`, all `m, n >= 3`):** Every orientation of every toroidal grid `C_m x C_n` (`m, n >= 3`) admits an oriented homomorphism to the fixed 23-vertex Paley tournament `QR_23`, establishing `chi_o(C_m x C_n) <= 23`. For narrow widths `3 <= min(m, n) <= 6`, Anna Nenca's width-specific bounds (`16, 18, 20, 22`) remain tighter; the `QR_23` theorem strictly improves the prior upper bounds of Nenca (`24` at width 7; `27` for general toroids) and Dybizbanski, Ochem, Pinlou, and Szepietowski (`26` for all maximum-degree-4 graphs) strictly for **`min(m, n) >= 7`**.
2. **Exact Small Hypercubes (`Q_4` headline; `Q_3` machine-checked confirmation):** Across all `2^32 = 4,294,967,296` orientations of the 4-dimensional hypercube `Q_4` (isomorphic to `C_4 x C_4`), we determine the exact oriented and pushable chromatic numbers **`chi_o(Q_4) = 9`** and **`chi_p(Q_4) = 8`** (improving the trivial vertex-count baseline `|V(Q_4)| = 16` and the easy harmonious merge baseline `12`). As a calibration and machine-checked confirmation, we also verify **`chi_o(Q_3) = 7`** and **`chi_p(Q_3) = 5`** across all `2^12 = 4,096` orientations of `Q_3`, noting that the upper bound `chi_o(Q_3) <= 7` is already covered by Pinlou's 2006 PhD thesis on connected cubic graphs with fewer than 20 vertices (as reported in Duffy, `arXiv:1908.02883`, Section 4).
3. **Explicit Harmonious Coloring of Hypercubes (`Q_d`, all `d >= 1`):** We give an elementary parity-split Hamming-syndrome construction proving the harmonious-coloring theorem **`h(Q_d) <= U(d) = 2^s (2^floor(h/2) + 2^ceil(h/2)) < (3 / sqrt(2)) sqrt(d * 2^d)`** (where `s = ceil(log_2 d)` and `h = d - 1 - s`), which matches the edge-counting lower bound `h(Q_d) > sqrt(d * 2^d)` up to a factor of `3 / sqrt(2)` and establishes **`h(Q_d) = Theta(sqrt(d * 2^d))`**. As immediate corollaries, **`chi_p(Q_d) <= chi_o(Q_d) <= U(d) < (3 / sqrt(2)) sqrt(d * 2^d)`**, improving Wood's (2006) bound `2d sqrt(2^d - 1)` (derived via McDiarmid and Luo 1991) by a factor of `Theta(sqrt(d))`. A `Theta(sqrt(d))` gap remains between this corollary and Wood's `Omega(sqrt(2^d))` lower bound for `chi_o(Q_d)`. Priority of this harmonious-coloring bound is labeled **provisional** pending full-text library review of paywalled papers by Edwards (1997, 1998) and Krasikov and Roditty (1994).

---

## 1. Preliminaries and Definitions

Let `G = (V, E)` be a finite simple graph, and let `D = (V, A)` be an orientation of `G`.

- **Oriented coloring and `chi_o(G)`:** An *oriented `k`-coloring* of `D` is a graph homomorphism `c: V(D) -> V(T)` into a loopless oriented graph `T` on `k` vertices (equivalently, a proper vertex coloring of `G` with `k` colors such that no two arcs of `D` between the same pair of color classes point in opposite directions). Completing all unused pairs of `T` arbitrarily yields a tournament of order `k`. The *oriented chromatic number* `chi_o(D)` is the minimum such `k`, and `chi_o(G) = max_D chi_o(D)` over all orientations `D` of `G`.
- **Pushable coloring and `chi_p(G)`:** Given a subset `S subseteq V(D)` (a vertex *push*), let `D^S` denote the orientation obtained from `D` by reversing every arc with exactly one endpoint in `S`. The *pushable chromatic number* is `chi_p(D) = min_{S subseteq V} chi_o(D^S)` and `chi_p(G) = max_D chi_p(D)`. Clearly `chi_p(G) <= chi_o(G)` for every graph `G`.
- **Harmonious coloring and `h(G)`:** A *harmonious `k`-coloring* of `G` is a proper `k`-coloring `c: V(G) -> {0, ..., k - 1}` in which every unordered pair of colors `{a, b}` appears on at most one edge of `G`. Because every edge maps to a distinct unordered color pair, any orientation `D` of `G` induces at most one arc between any two color classes, yielding the standard inequality `chi_p(G) <= chi_o(G) <= h(G)`. Counting edges gives `C(h(G), 2) >= |E(G)|`, hence `h(G) > sqrt(2 |E(G)|)`.
- **Trivial baseline:** Every `n`-vertex simple graph satisfies `chi_p(G) <= chi_o(G) <= h(G) <= n`.

For a comprehensive background on oriented coloring, see Sopena's updated survey (*Discrete Mathematics* 339(7), 2016, pp. 1993-2005, `doi:10.1016/j.disc.2015.03.018`; HAL `hal-01330535v1`), where determining `chi_o(Q_d)` is listed as Problem 6.

---

## 2. Toroidal Grids: Fixed-Target Paley `QR_23` Proof (`chi_o(C_m x C_n) <= 23`)

### 2.1 Theorem and Exact Improvement Scope

**Theorem 1.** *For all integers `m, n >= 3`, every orientation of the toroidal grid `C_m x C_n` admits an oriented homomorphism to the fixed 23-vertex Paley tournament `QR_23`. Consequently,*

`chi_o(C_m x C_n) <= 23` for all `m, n >= 3`.

**Scope of Improvement.** Theorem 1 holds uniformly for all `m, n >= 3` with a single fixed target tournament `QR_23`, but it strictly improves the best previously published upper bounds **only when `min(m, n) >= 7`**. For narrow widths `3 <= min(m, n) <= 6`, Nenca's width-specific upper bounds (`16, 18, 20, 22`) remain smaller than `23`. Table 1 lists all comparison bounds side by side.

| Torus family / width | Best prior upper bound | Prior source | `QR_23` bound | Strict improvement? |
| --- | ---: | --- | ---: | --- |
| `C_3 x C_3` (exact) | 9 | Nenca (PhD thesis, Thm 6.5) | 23 | No (exact value 9) |
| `C_3 x C_n` (width 3) | 16 | Nenca (PhD thesis, Thm 6.5 & Table 1.2) | 23 | No |
| `C_4 x C_n` (width 4) | 18 | Nenca (PhD thesis, Thm 6.5 & Table 1.2) | 23 | No (note `C_4 x C_4 = Q_4` has exact `chi_o = 9` in Section 3) |
| `C_5 x C_n` (width 5) | 20 | Nenca (PhD thesis, Thm 6.5 & Table 1.2) | 23 | No |
| `C_6 x C_n` (width 6) | 22 | Nenca (PhD thesis, Thm 6.5 & Table 1.2) | 23 | No |
| `C_7 x C_n` (width 7, `n >= 7`) | 24 | Nenca (PhD thesis, Thm 6.5 & Table 1.2) | **23** | **Yes (`24 -> 23`)** |
| `C_m x C_n`, `min(m, n) >= 8` | 26 | Dybizbanski, Ochem, Pinlou, Szepietowski (Cor. 14, all max-degree-4 graphs) | **23** | **Yes (`26 -> 23`)** |
| `C_m x C_n`, all `m, n >= 3` (torus-specific) | 27 | Nenca (PhD thesis, Thm 6.4, `QR_11` + Tromp 24) | **23** | **Yes (`27 -> 23`, single fixed target)** |

The family lower bound `chi_o(C_3 x C_3) = 9` (Nenca) remains the sharpest known lower bound for toroidal grids.

### 2.2 Finite Structural Lemmas for `QR_23`

Let `QR_23` be the Paley tournament on `Z_23` with directed arc `x -> y` whenever `y - x` is a nonzero quadratic residue modulo 23. Since `23 == 3 (mod 4)`, `-1` is a quadratic non-residue mod 23, so `QR_23` is a well-defined 11-regular tournament with `253` arcs (`certificates/qr23.arcs`). Its automorphism group contains all affine maps `v -> q(v - r) (mod 23)` where `q` is a nonzero square mod 23.

A *signed neighborhood* `N^sigma(x)` (`sigma in {0, 1}`) is the out-neighborhood (`sigma = 0`, arcs `x -> y`) or in-neighborhood (`sigma = 1`, arcs `y -> x`) of `x` in `QR_23`. A *pair list* is the intersection `N^{sigma_1}(x) cap N^{sigma_2}(y)` of two signed neighborhoods with distinct centers `x != y`.

The standalone verifier `verification/verify_torus_qr23.cpp` checks the following three finite facts directly from `QR_23` (without consulting any precomputed obstruction table):

1. **Fact 1 (Neighborhoods, Pair Lists, and Triples):** Every signed neighborhood has size `11`. All `C(23, 2) * 4 = 1,012` pair lists are pairwise distinct subsets of `Z_23` of size `5` or `6`. Every intersection of three signed neighborhoods with three pairwise distinct centers has size at least `1`.
2. **Fact 2 (Trimmed Arc Density):** Between any two signed neighborhoods after deleting at most two colors from each, there are at least `32` ordered pairs forming a `QR_23` arc in a prescribed direction. Between any two pair lists after deleting at most one color from each, there is at least `1` ordered pair forming a `QR_23` arc in a prescribed direction.
3. **Fact 3 (Square Extension Property):** Consider a 4-cycle `(A, B, C, D)` in cyclic order where corners `A, B, C, D` have fixed external neighbors of colors `r, s, t, u` satisfying `r != u` and `s != t`, and additional neighbors of colors `w, x, y, z` respectively, with all 4 square edge directions and all 8 incident edge directions fixed. Call an ordered pair `(w, x)` *bad* if `w != x`, `w != r`, `x != s`, and there exist colors `y, z` (`y != z`, `y != t`, `z != u`) such that the four resulting pair lists at `A, B, C, D` admit no valid `QR_23` coloring of the directed square `(A, B, C, D)`. Then for every ordered pair of signed neighborhoods `(X, Y)` (including equal or same-center pairs) and either rung direction between `w in X` and `x in Y`, after deleting `r` from `X`, `s` from `Y`, and at most one additional color from each of `X` and `Y`, there exists at least one arc `(w, x)` in the prescribed direction that is **not bad**.

**Exhaustive Proof of Fact 3.** Because all `1,012` pair lists are pairwise distinct subsets of `Z_23`, each pair list uniquely determines its unordered pair of signed centers. Using the affine automorphism `v -> q(v - r) (mod 23)` with `5` a nonsquare mod 23, we normalize `A`'s centers to `r = 0` and `w in {1, 5}`, reducing `A` to `8` ordered signed configurations with nothing restricted at `C`. Since `B` and `D` are non-adjacent in the 4-cycle, for fixed `(A, C)` with `|L_A x L_C| <= 36`, the subsets `S_B, S_D subseteq L_A x L_C` of opposite-corner color pairs compatible with a choice at `B` or `D` fit exactly in 64-bit bitmasks, and a square fails if and only if `S_B cap S_D = empty`. Enumerating every half-sized mask against all masks (accounting for both orders and ties) yields exactly **`191,992`** normalized ordered square failures.

Trying all `2^3 = 8` assignments of external vs. ladder-neighbor roles at `B, C, D`, enforcing the exact inequalities `r != u`, `s != t`, `w != x`, `y != z`, and re-normalizing solely by external data (scaling the first nonzero element of `(s, t, u)` to `{1, 5}`, well-defined since `u != r = 0`) groups all bad pairs `(w, x)` into **`421,012`** nonempty canonical boundary keys, with maximum `|Bad(K)| = 99`.

- Any key `K` with `|Bad(K)| <= 31` is automatically settled by Fact 2 (`32 - 31 >= 1` non-bad arc remains after deleting at most 2 colors from `X` and 2 from `Y`).
- For each of the **`1,538`** heavy keys (`|Bad(K)| >= 32`), all `46 x 46 x 2 = 4,232` choices of `(X, Y, rung_dir)` (`6,508,816` tests total) are checked exhaustively: after removing `r` from `X`, `s` from `Y`, and every possible additional forbidden color `a in X \ {r}`, the union of valid non-bad endpoints in `Y \ {s}` has cardinality at least `5 >= 2` (`0` failures), so deleting any single additional color `b in Y \ {s}` always leaves at least `4` valid choices.

An independent generator also serialized the `73,670` canonical opposite-corner square obstructions in `certificates/bad23.txt.gz`; `verify_torus_qr23.cpp` independently confirms all `73,670 / 73,670` rows admit zero valid square colorings.

### 2.3 Constructive Homomorphism Algorithm for All `m, n >= 3`

Given any orientation of `C_m x C_n` (`m, n >= 3`), reserve two adjacent rows (`m - 2` and `m - 1`) as a circular ladder and color the remaining cylinder (`m - 2 >= 1` rows) row by row:

1. **Cylinder rows `i = 0, ..., m - 3`:** For `i = 0`, impose artificial signed neighborhoods whose centers form a proper 3-coloring of `C_n` (always exists for `n >= 3`). For each row `i`:
   - Choose `c(i, 0)` from its signed neighborhood (size `11`) avoiding the centers at columns `1` and `n - 1` (`>= 9` choices).
   - For `j = 1, ..., n - 2`, intersect the two signed neighborhoods (from row `i - 1` and column `j - 1`, distinct centers, size `>= 5`) and avoid the center at column `j + 1` (and for `j = n - 2`, also avoid `c(i, 0)`), leaving `>= 3` choices.
   - Choose `c(i, n - 1)` from the intersection of three signed neighborhoods with pairwise distinct centers (`>= 1` choice by Fact 1).
2. **Circular ladder (rows `m - 2` and `m - 1`):** Reserve columns `n - 2` (corners `D, C`) and `n - 1` (corners `A, B`) as the final square:
   ```text
   column:      0        ...      n - 3       n - 2       n - 1      (wraps to 0)
   row m - 2:   w        ...        z           D           A             w
   row m - 1:   x        ...        y           C           B             x
   ```
   The cylinder neighbors `u, r` of `D, A` are adjacent in row `m - 3` so `r != u`; likewise the cylinder neighbors `t, s` of `C, B` are adjacent in row `0` so `s != t`.
   - Choose the first rung `(w, x)` at column `0` via Fact 3, deleting `r` and the external center at `(m - 3, 1)` from `X`, and deleting `s` and the external center at `(0, 1)` from `Y`, so `(w, x)` is not bad. (When `n = 3`, column `0` is also column `n - 3`, so the second deletions are automatically `u` and `t`, with `z = w` and `y = x`.)
   - For each remaining ordinary rung `j = 1, ..., n - 3`, intersect each vertex's external neighborhood with the neighborhood from column `j - 1` (distinct centers by prior avoidance) and delete the next external center on each side (using `u, t` at `j = n - 3`). Fact 2 supplies a valid arc at every rung.
   - By non-badness of `(w, x)` and the enforced inequalities, the reserved square `(A, B, C, D)` extends to a valid `QR_23` coloring.
   - When `m = 3`, rows `m - 3` and `0` coincide, so `r = s` and `u = t` and `(X, Y)` share external centers; this case is explicitly included in Fact 3 (`r != u` and `s != t` still hold because columns `n - 2` and `n - 1` are adjacent).

### 2.4 Explicit Example Format (`certificates/examples.txt`)

To supplement the general proof, `certificates/examples.txt` and `certificates/examples.maps` provide 8 explicit orientations and verified `QR_23` homomorphisms ranging from `3 x 3` (`18` arcs) to `31 x 29` (`1,798` arcs). Each line of `certificates/examples.txt` has four space-separated fields in exact column order:

```text
m n vbits hbits
```

- `m`, `n`: integer grid dimensions (`m, n >= 3`).
- `vbits`: binary string of length `m * n` in row-major order (`idx = i * n + j`); `vbits[idx] = '0'` encodes the vertical arc `(i, j) -> ((i + 1) % m, j)` and `'1'` encodes the reversed arc `((i + 1) % m, j) -> (i, j)`.
- `hbits`: binary string of length `m * n` in row-major order (`idx = i * n + j`); `hbits[idx] = '0'` encodes the horizontal arc `(i, j) -> (i, (j + 1) % n)` and `'1'` encodes the reversed arc `(i, (j + 1) % n) -> (i, j)`.

Each corresponding line of `certificates/examples.maps` lists `m * n` space-separated vertex colors in `{0, ..., 22}` in row-major order.

---

## 3. Exact Determinations for Small Hypercubes (`Q_4` Headline; `Q_3` Confirmation)

### 3.1 Summary Table with Trivial Baselines

Let `Q_d` be the `d`-dimensional hypercube on vertices `{0, ..., 2^d - 1}`, with edges between vertices differing in one bit, ordered lexicographically by `(min(u, v), max(u, v))`. An orientation bitmask of length `d * 2^(d - 1)` sets bit `e = 1` when edge `e` is directed from larger to smaller vertex. Table 2 presents all exact values alongside trivial vertex-count baselines `|V(Q_d)| = 2^d` and easy harmonious-merge upper bounds.

| Graph | `|V|` (trivial UB) | Easy harmonious merge UB | Exact `chi_o` | Exact `chi_p` | Hard lower-bound masks (`chi_o`, `chi_p`) | Status and attribution |
| --- | ---: | ---: | ---: | ---: | --- | --- |
| `Q_2 = C_4` | 4 | 4 | **4** | **4** | `7` (cyclic convention) | Calibration control (`16` orientations) |
| `Q_3` | 8 | 7 (merge 1 antipodal pair) | **7** | **5** | `1314`, `72` | Machine-checked confirmation (`4,096` orientations). Upper bound `chi_o(Q_3) <= 7` is already covered by Pinlou (2006) via Duffy (`arXiv:1908.02883`, Section 4); lower bound `7` and exact `chi_p(Q_3) = 5` verified here. |
| **`Q_4 = C_4 x C_4`** | **16** | **12** (merge 4 antipodal pairs on one parity class) | **9** | **8** | **`1415944462`**, **`1166590832`** | **New exact determinations across all `2^32 = 4,294,967,296` orientations** (note Nenca's width-4 bound `18` and Wood's Eq. (1) bound `30` are weaker than trivial `16` at `Q_4`). |

Note on `Q_3`: Because `|V(Q_3)| = 8`, the general connected-cubic upper bound `8` is vacuous for `Q_3` and is not used as a comparator. Only `12` of the `4,096` orientations of `Q_3` require `7` oriented colors.

### 3.2 Lower-Bound Certificates (DRAT Proofs and Zero-SAT `GF(2)` Unsatisfiability)

For each of the four lower bounds (`chi_o(Q_3) >= 7`, `chi_p(Q_3) >= 5`, `chi_o(Q_4) >= 9`, `chi_p(Q_4) >= 8`), we provide two completely independent proofs:

1. **SAT CNF + Binary DRAT Proofs (`certificates/{q3o,q3p,q4o,q4p}.{arcs,cnf,drat}`):**
   - One-hot vertex colors `X(v, c)`, antisymmetric tournament variables `t_{a,b}` (`a < b`), and (in push mode) vertex push bits `Z(v)`.
   - Symmetry breaking 1 orders first appearances of colors (`c` cannot appear before `c - 1`), which preserves satisfiability via color relabeling.
   - Symmetry breaking 2 (push mode only) fixes the first vertex of each color class `c` to be unpushed (`Z(v) = 0`): toggling `Z(u) -> 1 - Z(u)` on all vertices of a single color class `C_a` reverses every edge incident to `C_a` (since `C_a` is independent) and is exactly compensated by reversing all arcs incident to color `a` in the target tournament `T`. Because color classes are pairwise disjoint, this involution acts independently on each color class without losing any valid pushable coloring.
   - All four binary DRAT proofs derive the empty clause using 100% RUP lemmas (`0` RAT lemmas required), independently verified by `verification/verify_drat.cpp`:
     * `q3o.drat` (`k = 6` UNSAT): `63` vars, `600` clauses, `87` RUP adds, `249` dels.
     * `q3p.drat` (`k = 4` UNSAT): `46` vars, `736` clauses, `83` RUP adds, `258` dels.
     * `q4o.drat` (`k = 8` UNSAT): `156` vars, `2,624` clauses, `878` RUP adds, `1,871` dels.
     * `q4p.drat` (`k = 7` UNSAT): `149` vars, `6,160` clauses, `12,391` RUP adds, `17,604` dels.
2. **Independent Zero-SAT `GF(2)` Partition Proof (`verification/verify_hypercube_lb.py`):**
   - Reads only the directed edge lists (`.arcs`) and enumerates proper vertex partitions up to color permutation alone (with zero push symmetry-breaking assumptions), solving the linear system over `GF(2)`:
     `t_{min(a, b), max(a, b)} XOR z_u XOR z_v = rev(u, v) XOR [a > b]`
     incrementally via Gaussian elimination (omitting `z_u, z_v` in ordinary mode). Unsatisfiability is proved in `17`, `19`, `1,765`, and `4,335` search nodes for `q3o`, `q3p`, `q4o`, and `q4p` respectively.

### 3.3 Exhaustive Upper-Bound Certificates (Burnside Orbits and Full Replay)

Let `V = 2^d` and `E = d * 2^(d - 1)`. The cut (switching) space `C = im(delta) subseteq F_2^E` has dimension `V - 1`, partitioning all `2^E` orientations into `2^(E - V + 1)` switching classes (`2^5 = 32` for `Q_3`; `2^17 = 131,072` for `Q_4`). The 4-cycles (squares) of `Q_d` span the cycle space `Z = C^perp`, so two orientations lie in the same switching class if and only if they have identical reversed-edge parities on every square.

The hypercube automorphism group `Aut(Q_d) = Z_2^d rtimes S_d` (`|Aut(Q_3)| = 48`, `|Aut(Q_4)| = 384`) acts linearly on `F_2^E / C ~= F_2^(E - V + 1)`. Applying Burnside's Lemma over `GF(2)`:

`|Orbits(Q_d)| = (1 / |Aut(Q_d)|) * sum_{g in Aut(Q_d)} 2^{nullity(M_g + I)}`

yields exact theoretical orbit counts **`6`** for `Q_3` and **`560`** for `Q_4` (recomputed from scratch in `verification/verify_hypercube_ub.cpp`).

- **Pushable upper bounds:** One valid pushable witness `(root, push_mask, packed_colors)` per orbit suffices because arbitrary switching cuts compose by symmetric difference with `push_mask` and automorphisms transport colorings equivariantly. Files `certificates/q3.txt` (`6` rows, `<= 5` colors) and `certificates/q4.txt` (`560` rows, `<= 8` colors) cover `32 / 32` and `131,072 / 131,072` switching classes with zero overlaps and zero gaps.
- **Oriented upper bounds:** Because `Q_d` is bipartite, pushing by the all-ones vector `1` leaves every orientation unchanged, while pushing by the odd-parity bipartition vector `p` (`p_v = popcount(v) mod 2`) yields the converse orientation `D^rev`, which preserves `chi_o` by reversing the target tournament. Restricting `span_{F_2}{1, p}` to `(v = 0, v = 1)` hits all 4 pairs `{(0, 0), (1, 1), (0, 1), (1, 0)}` bijectively, uniquely normalizing every switching cut `z` to `z'` with `z'_0 = z'_1 = 0`. Thus `2^(V - 2)` ordinary maps per orbit (`64` for `Q_3`, `16,384` for `Q_4`) cover all `2^(V - 1)` orientations in every switching class:
  * `certificates/q3.bin`: `6 * 64 = 384` ordinary maps (`<= 7` colors), covering all `4,096 = 2^12` orientations of `Q_3`.
  * `certificates/q4.bin.gz`: `560 * 16,384 = 9,175,040` ordinary maps (`<= 9` colors), covering all `4,294,967,296 = 2^32` orientations of `Q_4`.

---

## 4. Explicit Harmonious Coloring of All Hypercubes `Q_d` (`d >= 1`)

### 4.1 Main Harmonious-Coloring Theorem and Oriented/Pushable Corollaries

**Theorem 2 (Explicit Harmonious Coloring of `Q_d`).** *For every integer `d >= 1`, let `s = ceil(log_2 d)`, `h = d - 1 - s`, `a = floor(h / 2)`, and `b = ceil(h / 2) = h - a`. Then the `d`-dimensional hypercube `Q_d` admits an explicit harmonious coloring using*

`U(d) = 2^s (2^a + 2^b)`

*colors. Consequently, for all `d >= 1`,*

`sqrt(d * 2^d) < h(Q_d) <= U(d) < (3 / sqrt(2)) sqrt(d * 2^d)`,

*establishing `h(Q_d) = Theta(sqrt(d * 2^d))` with upper constant `3 / sqrt(2) = 2.12132...`.*

**Corollary 3 (Oriented and Pushable Chromatic Numbers of `Q_d`).** *For every integer `d >= 1`,*

`chi_p(Q_d) <= chi_o(Q_d) <= U(d) < (3 / sqrt(2)) sqrt(d * 2^d)`.

*This improves Wood's (2006) upper bound `chi_o(Q_d) <= 2d sqrt(2^d - 1)` (obtained via McDiarmid and Luo 1991) by a factor of `Theta(sqrt(d))`.*

**Remaining Gap for `chi_o(Q_d)`.** Wood (2006, Equation (1)) proves the probabilistic lower bound `chi_o(Q_d) >= 0.8007... sqrt(2^d) = Omega(sqrt(2^d))`. Because any harmonious coloring of `Q_d` requires strictly more than `sqrt(2 |E(Q_d)|) = sqrt(d * 2^d)` colors, Theorem 2 is asymptotically tight up to a constant factor for `h(Q_d)`, and the harmonious-coloring approach alone cannot tighten `chi_o(Q_d)` further. A **`Theta(sqrt(d))` gap remains** between `Omega(sqrt(2^d))` and `O(sqrt(d * 2^d))` for `chi_o(Q_d)`.

### 4.2 Proof of Theorem 2

Label the `d` coordinates of `Q_d` by `{0, 1, ..., d - 1}`. Since `s = ceil(log_2 d)`, there are exactly `s` powers of two strictly below `d` (`1, 2, 4, ..., 2^(s - 1)` for `d >= 2`, and `0` powers of two when `d = 1`, `s = 0`). Setting aside coordinate `0` and these `s` power-of-two coordinates leaves `h = d - 1 - s >= 0` remaining ("free") coordinates. Partition the `h` free coordinates into two disjoint blocks `B_1` of size `a = floor(h / 2)` and `B_2` of size `b = ceil(h / 2)`.

For each vertex `v in {0, 1}^d`, define its Hamming syndrome `H(v) in {0, ..., 2^s - 1}` as the bitwise XOR of the indices of its `1`-coordinates:

`H(v) = XOR_{0 <= j < d, v_j = 1} j`.

Assign colors using disjoint palettes on the two bipartition (Hamming-weight parity) classes of `Q_d`:
- If `v` has **even** Hamming weight: `c(v) = (0, B_1(v), H(v))`, using `2^a * 2^s` colors.
- If `v` has **odd** Hamming weight: `c(v) = (1, B_2(v), H(v))`, using `2^b * 2^s` colors.

The total number of colors is `U(d) = 2^s (2^a + 2^b)`. Because every edge `{u, w}` connects an even-weight vertex `u` and an odd-weight vertex `w = u XOR e_f`, disjoint parity palettes guarantee `c(u) != c(w)` (properness). Moreover, the unordered color pair `{c(u), c(w)}` uniquely decodes `{u, w}`:

1. The palette tag immediately identifies `c(u) = (0, B_1(u), H(u))` and `c(w) = (1, B_2(w), H(w))`.
2. Computing `H(u) XOR H(w) = f` uniquely recovers the flipped coordinate `f in {0, ..., d - 1}` (including `f = 0`, the unique coordinate giving XOR `0`).
3. `B_1(u)` is read directly from `c(u)`, and `B_2(u)` is obtained from `B_2(w)` by flipping bit `f` if and only if `f in B_2`.
4. XORing the indices of all recovered `1`-bits in `B_1(u) union B_2(u)` out of `H(u)` leaves `XOR_{k = 0}^{s - 1} u_{2^k} * 2^k` (since coordinate `0` contributes `0`), whose `s` binary bits directly read off all `s` power-of-two coordinates of `u`.
5. Finally, `u` has even Hamming weight, which uniquely determines `u_0 = XOR_{j = 1}^{d - 1} u_j`, recovering `u` and hence `w = u XOR e_f`.

Thus no two edges share the same unordered color pair, so `c` is harmonious.

**Sharp Constant `3 / sqrt(2)`.** Since `2^s < 2d` holds strictly for all `d >= 1`:
- If `h = d - 1 - s` is even (`a = b = h / 2`), then `U(d) = 2 * 2^s * 2^((d - 1 - s)/2) = sqrt(2) * sqrt(2^s * 2^d) < 2 sqrt(d * 2^d) < (3 / sqrt(2)) sqrt(d * 2^d)`.
- If `h` is odd (`a = (h - 1)/2`, `b = (h + 1)/2`), then `U(d) = 3 * 2^s * 2^((d - 2 - s)/2) = (3 / 2) * sqrt(2^s * 2^d) < (3 / sqrt(2)) sqrt(d * 2^d)`.

The constant `3 / sqrt(2)` is asymptotically tight along `d = 2^m + 1` (even `m`) and `d = 2^m + 2` (odd `m`). Machine verification (`verification/verify_harmonious.cpp`) checks serialized colorings for `d = 1..16` (`certificates/family.txt.gz`), explicit encoder/decoder edge recovery through `Q_18` (`2,359,296` edges, `U(18) = 4,096`), and `U(d) / sqrt(d * 2^d) < 3 / sqrt(2)` for `d = 1..10,000` (maximum `2.12106` at `d = 8,194`).

### 4.3 Literature Positioning and Provisional Priority Statement

- **Miller and Pritikin (1991), Section 4 ("The `n`-cube"):** Uses the same even/odd Hamming-weight parity split on `Q_d` to construct explicit harmonious colorings with `O(2^(4d/5))` colors against the `Omega(sqrt(d * 2^d))` lower bound. Theorem 2 closes the order-of-magnitude gap left by Miller and Pritikin up to a constant factor (`3 / sqrt(2)`).
- **McDiarmid and Luo (1991) and Wood (2006):** McDiarmid and Luo prove `h(G) <= 2 Delta sqrt(n - 1)`, which Wood (2006, Equation (1)) applies to `Q_d` to obtain `chi_o(Q_d) <= h(Q_d) <= 2d sqrt(2^d - 1)`. Note that Wood's bound beats the trivial `2^d` only starting at `d = 8` (`255 < 256`), whereas `U(d)` beats `2^d` starting at `d = 4` (`12 < 16`).
- **Roichman (2000):** Determines the complementary *achromatic* number of hypercubes as `psi(Q_d) = Theta(sqrt(d * 2^d))`.
- **Edwards (1997, 1998) and Krasikov and Roditty (1994):** Edwards (1997) establishes `h(G) <= (1 + eps) sqrt(2m)` for graphs of fixed bounded maximum degree (which does not apply directly to `Q_d` since `Delta(Q_d) = d` grows with `d`). **Provisional Priority Label:** Because full texts of paywalled articles Edwards (1997, 1998), the 1997 Edwards survey, and Krasikov and Roditty (1994) have not yet been inspected directly via library access (though Wood 2006 cites all four while still using McDiarmid and Luo's weaker bound), the priority of Theorem 2 (`h(Q_d) = Theta(sqrt(d * 2^d))`) is explicitly marked **provisional** pending full-text inspection of those four sources.

---

## 5. Verification Summary

All proofs and certificates are verified end-to-end by running `bash verification/verify_all.sh` (which compiles C++20 verifiers into an ephemeral temporary directory and leaves zero binaries in the repository):

- **Claim 1 (`QR_23` Toroidal Grids):** `253` arcs exact; `1,012` distinct pair lists; triple min `1`; start min `32`; continuation min `1`; `191,992` ordered failures; `421,012` nonempty boundary keys; `1,538` heavy keys; `6,508,816` heavy tests (`0` failures, min `5` surviving `Y` endpoints); `73,670 / 73,670` rows of `bad23.txt.gz` verified; `8,860 / 8,860` constructive torus orientations verified; `8 / 8` explicit examples (`3 x 3` to `31 x 29`) verified.
- **Claim 2 (Exact `Q_3` and `Q_4`):** `Q_2 = C_4` control (`16` orientations, `chi_o = chi_p = 4`); exact CNF clause-set match + 4/4 binary DRAT proofs verified (`87, 83, 878, 12,391` RUP lemmas) + 4/4 independent zero-SAT `GF(2)` UNSAT proofs (`17, 19, 1,765, 4,335` nodes); exact Burnside orbit counts `6` (`Q_3`) and `560` (`Q_4`) covering `32 / 32` and `131,072 / 131,072` switching classes (`2^12` and `2^32` orientations) with `384` and `9,175,040` ordinary maps replayed.
- **Claim 3 (Harmonious Coloring of `Q_d`):** `16 / 16` serialized colorings (`Q_1..Q_16`, `524,288` edge pairs on `Q_16`) verified; explicit unordered-pair edge decoding verified through `Q_18` (`2,359,296 / 2,359,296` edges, `U(18) = 4,096`); ratio `< 3 / sqrt(2)` verified for `d = 1..10,000`.
- **Hostile Negative Controls:** `12 / 12` targeted certificate mutations (arc reversal, colorable `bad23` row, perturbed example map, monochromatic edge, out-of-range color, corrupted push mask, missing orbit representative, opposed arcs, harmonious pair collision, flipped DRAT literal, truncated DRAT empty clause, mismatched CNF+DRAT) rejected 100%.

---

## 6. References

1. **Duffy, C.** (2019). Oriented colouring of planar graphs and cubic graphs. Preprint, `arXiv:1908.02883` (Section 4 reports Pinlou's 2006 PhD thesis result confirming `chi_o(G) <= 7` for connected cubic graphs with fewer than 20 vertices).
2. **Dybizbanski, J., Ochem, P., Pinlou, A., and Szepietowski, A.** (2020). Oriented cliques and colorings of graphs with low maximum degree. *Discrete Mathematics* 343(5), 111829 (Corollary 14: `chi_o(G) <= 26` for all graphs with `Delta(G) <= 4`; preprint `arXiv:1905.12484`).
3. **Edwards, K.** (1997). The harmonious chromatic number of bounded degree graphs. *Journal of the London Mathematical Society* 55(3), 435-447. `doi:10.1112/S0024610797004857`.
4. **Edwards, K.** (1997). The harmonious chromatic number and the achromatic number. In *Surveys in Combinatorics, 1997*, LMS Lecture Note Series 241, Cambridge University Press, pp. 13-47.
5. **Edwards, K.** (1998). A new upper bound for the harmonious chromatic number. *Journal of Graph Theory* 29(4), 257-261.
6. **Krasikov, I. and Roditty, Y.** (1994). Bounds for the harmonious coloring of a graph. *Discrete Mathematics* 131(1-3), 137-143.
7. **McDiarmid, C. and Luo, X.** (1991). Upper bounds for harmonious colorings. *Journal of Graph Theory* 15(6), 629-636.
8. **Miller, Z. and Pritikin, D.** (1991). The harmonious coloring number of a graph. *Discrete Mathematics* 93(2-3), 211-228. `doi:10.1016/0012-365X(91)90257-3` (Section 4: "The `n`-cube").
9. **Nenca, A.** (2018). *Oriented coloring of grids and toroidal grids*. PhD thesis, University of Warsaw (Theorem 6.4: `chi_o(C_m x C_n) <= 27`; Theorem 6.5 and Table 1.2: `chi_o(C_3 x C_3) = 9` and width-3..7 upper bounds `16, 18, 20, 22, 24`).
10. **Pinlou, A.** (2006). *Coloration orientee des graphes*. PhD thesis, Universite Bordeaux 1.
11. **Roichman, Y.** (2000). On the achromatic number of hypercubes. *Journal of Combinatorial Theory, Series B* 79(2), 177-182. `doi:10.1006/jctb.2000.1955`.
12. **Sopena, E.** (2016). Homomorphisms and colourings of oriented graphs: An updated survey. *Discrete Mathematics* 339(7), 1993-2005. `doi:10.1016/j.disc.2015.03.018` (HAL: `hal-01330535v1`; Problem 6: oriented chromatic number of hypercubes).
13. **Wood, D. R.** (2006). On the oriented chromatic number of dense graphs. *Contributions to Discrete Mathematics* 2(2), 2007, pp. 145-152; preprint `arXiv:math/0611865` (Equation (1): `0.8007... sqrt(2^d) <= chi_o(Q_d) <= 2d sqrt(2^d - 1)`).
14. **Related hypercube parameter dataset (distinct parameter):** Lyle, W. (2026). Acyclic chromatic number bounds for hypercubes. Zenodo record `25780300` (`https://zenodo.org/records/25780300`).
