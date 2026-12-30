# Oriented, Pushable, and Harmonious Coloring Bounds for Toroidal Grids and Hypercubes

Machine-checked proofs, binary DRAT certificates, complete Burnside symmetry-orbit witness tables, and standalone C++20/Python verifiers for oriented (`chi_o`), pushable (`chi_p`), and harmonious (`h`) colorings of toroidal grids `C_m x C_n` and hypercubes `Q_d`.

Full mathematical proofs, literature analysis, and certificate specifications are in [paper/MANUSCRIPT.md](paper/MANUSCRIPT.md).

---

## Main Results

### 1. Toroidal Grids: Fixed-Target Paley `QR_23` Bound (`chi_o(C_m x C_n) <= 23`)

Every orientation of every toroidal grid `C_m x C_n` (`m, n >= 3`) admits a homomorphism to the single fixed 23-vertex Paley tournament `QR_23`, giving **`chi_o(C_m x C_n) <= 23`**.

**Improvement scope (`min(m, n) >= 7`):** This bound strictly improves the previously published bounds of Nenca (`24` at width 7; `27` for general toroids) and Dybizbanski, Ochem, Pinlou, and Szepietowski (`26` for all maximum-degree-4 graphs) **strictly for `min(m, n) >= 7`**. For narrow widths `3 <= min(m, n) <= 6`, Nenca's width-specific bounds (`16, 18, 20, 22`) remain smaller than `23`.

| Torus family / width | Best prior upper bound | Source | `QR_23` bound | Improves prior? |
| --- | ---: | --- | ---: | --- |
| `C_3 x C_3` (exact) | 9 | Nenca (Thm 6.5) | 23 | No (exact 9) |
| Width 3 (`C_3 x C_n`) | 16 | Nenca (Thm 6.5 & Table 1.2) | 23 | No |
| Width 4 (`C_4 x C_n`) | 18 | Nenca (Thm 6.5 & Table 1.2) | 23 | No (exact `C_4 x C_4 = Q_4` is `9` below) |
| Width 5 (`C_5 x C_n`) | 20 | Nenca (Thm 6.5 & Table 1.2) | 23 | No |
| Width 6 (`C_6 x C_n`) | 22 | Nenca (Thm 6.5 & Table 1.2) | 23 | No |
| **Width 7 (`C_7 x C_n`, `n >= 7`)** | **24** | Nenca (Thm 6.5 & Table 1.2) | **23** | **Yes (`24 -> 23`)** |
| **Width `>= 8` (`min(m, n) >= 8`)** | **26** | Ochem et al. (Cor. 14, max degree 4) | **23** | **Yes (`26 -> 23`)** |
| **General toroids (all `m, n >= 3`)** | **27** | Nenca (Thm 6.4) | **23** | **Yes (`27 -> 23`, single fixed target)** |

### 2. Exact Small Hypercubes: `Q_4` Determinations and `Q_3` Confirmation

Across all `2^32 = 4,294,967,296` orientations of `Q_4` (isomorphic to `C_4 x C_4`), we determine **`chi_o(Q_4) = 9`** and **`chi_p(Q_4) = 8`** via `560` Burnside switching-class orbits (`9,175,040` ordinary maps replayed) and matching DRAT + zero-SAT `GF(2)` lower-bound proofs.

As a secondary calibration and machine-checked confirmation, we verify **`chi_o(Q_3) = 7`** and **`chi_p(Q_3) = 5`** across all `2^12 = 4,096` orientations (`6` Burnside orbits, `384` ordinary maps). The upper bound `chi_o(Q_3) <= 7` is already covered by Pinlou's 2006 PhD thesis on connected cubic graphs with fewer than 20 vertices (as reported in Duffy, `arXiv:1908.02883`, Section 4).

| Graph | Trivial UB `|V| = 2^d` | Easy harmonious merge UB | Exact `chi_o` | Exact `chi_p` | Hard masks (`chi_o`, `chi_p`) | Notes |
| --- | ---: | ---: | ---: | ---: | --- | --- |
| `Q_2 = C_4` | 4 | 4 | 4 | 4 | `7` (cyclic) | Control (`16` orientations) |
| `Q_3` | 8 | 7 | 7 | 5 | `1314`, `72` | Machine-checked confirmation (`chi_o <= 7` credited to Pinlou 2006 via Duffy `arXiv:1908.02883` Sec. 4) |
| **`Q_4 = C_4 x C_4`** | **16** | **12** | **9** | **8** | **`1415944462`**, **`1166590832`** | **New exact determinations** (Nenca `18` and Wood `30` exceed trivial `16`) |

![Toroidal Grid Scope and Exact Small Hypercube Bounds](figures/fig1_torus_and_small_cubes.png)

### 3. Explicit Harmonious Coloring of All Hypercubes (`h(Q_d) = Theta(sqrt(d * 2^d))`)

**Theorem (Harmonious Coloring):** For every `d >= 1`, let `s = ceil(log_2 d)` and `h = d - 1 - s`. An explicit even/odd Hamming-weight parity-split Hamming-syndrome coloring proves

`sqrt(d * 2^d) < h(Q_d) <= U(d) = 2^s (2^floor(h/2) + 2^ceil(h/2)) < (3 / sqrt(2)) sqrt(d * 2^d)`,

establishing **`h(Q_d) = Theta(sqrt(d * 2^d))`** (closing up to a constant factor the gap from Miller and Pritikin 1991, Section 4, who used the same even/odd weight split to achieve `O(2^(4d/5))`).

**Corollaries (Oriented and Pushable Bounds):**

`chi_p(Q_d) <= chi_o(Q_d) <= U(d) < (3 / sqrt(2)) sqrt(d * 2^d)`,

improving Wood (2006) `2d sqrt(2^d - 1)` (derived via McDiarmid and Luo 1991) by a factor of `Theta(sqrt(d))`. A **`Theta(sqrt(d))` gap remains** for `chi_o(Q_d)` relative to Wood's lower bound `Omega(sqrt(2^d))`.

**Provisional Priority Notice:** Priority of the harmonious-coloring theorem is labeled **provisional** pending full-text library inspection of paywalled papers by Edwards (1997, 1998) and Krasikov and Roditty (1994). Related complementary work includes Roichman (2000) on the achromatic number of hypercubes (`Theta(sqrt(d * 2^d))`).

![Hypercube Harmonious and Oriented Asymptotics](figures/fig2_hypercube_asymptotics.png)

---

## Repository Structure

```text
.
├── README.md
├── LICENSE                              # MIT License
├── .zenodo.json                         # Zenodo archival metadata
├── SHA256SUMS                           # SHA-256 manifest for all non-manifest files
├── paper/
│   └── MANUSCRIPT.md                    # Complete proofs, literature survey, and specifications
├── data/
│   ├── bounds.txt                       # Hard lower-bound witness masks for Q_3 and Q_4
│   ├── control.txt                      # Q_2 = C_4 control maps into QR_7
│   ├── torus_comparison.csv             # Toroidal grid bound comparisons (widths 3..9+)
│   └── hypercube_bounds.csv             # Hypercube bounds and ratios for d = 1..18
├── certificates/
│   ├── qr23.arcs                        # 253 directed arcs of Paley QR_23
│   ├── bad23.txt.gz                     # 73,670 canonical square obstruction rows
│   ├── examples.txt, examples.maps      # 8 explicit torus orientations and QR_23 homomorphisms
│   ├── q{3,4}{o,p}.{arcs,cnf,drat}      # 4 lower-bound witnesses, CNFs, and binary DRAT proofs
│   ├── q3.txt, q3.bin                   # 6 Burnside orbits + 384 ordinary Q_3 maps
│   ├── q4.txt, q4.bin.gz                # 560 Burnside orbits + 9,175,040 ordinary Q_4 maps
│   └── family.txt.gz                    # Serialized harmonious colorings for Q_1..Q_16
├── verification/
│   ├── verify_all.sh                    # Master end-to-end verification script (ephemeral builds)
│   ├── verify_torus_qr23.cpp            # Claim 1 verifier (Facts 1-3, bad23, 8,860 tori)
│   ├── verify_examples.py               # Verifies examples.txt (m n vbits hbits) + examples.maps
│   ├── verify_drat.cpp                  # Standalone binary DRAT verifier (RUP + RAT + deletion)
│   ├── verify_hypercube_lb.py           # Q_2 control, CNF audit, and zero-SAT GF(2) UNSAT proofs
│   ├── verify_hypercube_ub.cpp          # Burnside orbit counter + switching-class & map replay
│   ├── verify_harmonious.cpp            # family.txt.gz + Q_1..Q_18 edge decoding + ratio check
│   ├── verify_negative_controls.py      # 12 hostile certificate mutation tests
│   ├── color_torus.py                   # Constructive QR_23 torus homomorphism solver
│   ├── encode_cnf.py                    # First-principles CNF encoder from bounds.txt
│   └── cube_family.cpp                  # Harmonious coloring generator for Q_1..Q_16
└── figures/
    ├── generate_figures.py              # Reproducible Pillow figure generator
    ├── fig1_torus_and_small_cubes.png   # Torus width scope + exact small hypercube bars
    └── fig2_hypercube_asymptotics.png   # Asymptotic bounds + normalized ratio sawtooth
```

### `certificates/examples.txt` Column Format

Each line of `certificates/examples.txt` stores one toroidal orientation in exact order:

```text
m n vbits hbits
```

where `vbits` and `hbits` are row-major binary strings of length `m * n` (`idx = i * n + j`). A `'0'` in `vbits` encodes the vertical arc `(i, j) -> ((i + 1) % m, j)` and `'1'` its reversal; a `'0'` in `hbits` encodes the horizontal arc `(i, j) -> (i, (j + 1) % n)` and `'1'` its reversal.

---

## Independent Verification

Requirements: C++20 compiler (`g++` or `clang++`), `zlib`, and Python 3.9+. No external SAT solver or `drat-trim` binary is required; all verifiers are self-contained and compiled into an ephemeral temporary directory that is automatically deleted on exit.

```bash
# 1. Verify file integrity
shasum -a 256 -c SHA256SUMS

# 2. Run the complete verification suite (torus QR_23, DRAT, Burnside replay, Q_18 decoding, 12 negative controls)
bash verification/verify_all.sh
```

---

## Key References

- **Sopena, E.** (2016). Homomorphisms and colourings of oriented graphs: An updated survey. *Discrete Mathematics* 339(7), 1993-2005. `doi:10.1016/j.disc.2015.03.018` (HAL: `hal-01330535v1`).
- **Dybizbanski, J., Ochem, P., Pinlou, A., and Szepietowski, A.** (2020). Oriented cliques and colorings of graphs with low maximum degree. *Discrete Mathematics* 343(5), 111829 (`arXiv:1905.12484`).
- **Nenca, A.** (2018). *Oriented coloring of grids and toroidal grids*. PhD thesis, University of Warsaw.
- **Duffy, C.** (2019). `arXiv:1908.02883` (Section 4, citing Pinlou 2006 PhD thesis for `chi_o(G) <= 7` on connected cubic graphs with fewer than 20 vertices).
- **Wood, D. R.** (2006). `arXiv:math/0611865`, Equation (1).
- **Miller, Z. and Pritikin, D.** (1991). *Discrete Mathematics* 93(2-3), 211-228 (`doi:10.1016/0012-365X(91)90257-3`, Section 4).
- **McDiarmid, C. and Luo, X.** (1991). *Journal of Graph Theory* 15(6), 629-636.
- **Edwards, K.** (1997), *J. London Math. Soc.* 55(3), 435-447 (`doi:10.1112/S0024610797004857`); **Edwards, K.** (1998), *J. Graph Theory* 29(4), 257-261; **Krasikov, I. and Roditty, Y.** (1994), *Discrete Mathematics* 131(1-3), 137-143.
- **Roichman, Y.** (2000). *Journal of Combinatorial Theory, Series B* 79(2), 177-182 (`doi:10.1006/jctb.2000.1955`).
