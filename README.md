# Upper bounds for non-midpoint reducible sets in small groups

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25118661.svg)](https://doi.org/10.5281/zenodo.25118661)

This repository has computations that bound the largest **non-midpoint reducible** subsets of some small finite abelian groups, together with everything needed to check them.

These sets come from C. Elsholtz and A. Roth, *A tower of reducible sets and new lower bounds for three-term progression-free sets in F_p^n and in the integers*, arXiv:2611.40206 (2026). A set S is reducible if its points can be removed one by one so that no removed point is the midpoint of two distinct points that are still there. Write M(G) for the size of the largest reducible subset of a finite group G, and v_d for the largest volume of a measurable reducible subset of the torus [0,1)^d.

By their Proposition 7.5(b), v_d ≤ M((Z/m)^d) / m^d for every m ≥ 2. They show v_2 ≤ 2/5 and v_3 ≤ 1/3. Their Open Problem 4 asks for the largest reducible area in dimension 2, which is known to lie between 0.2943 and 2/5.

**Status:** computer-assisted, not peer reviewed. Every result below was produced by one program and then re-derived by a second, independently written program. Details are in the table further down.

## Results

| Group G | M(G) | Consequence |
|---|---|---|
| (Z/7)^2 | **19** (exact) | v_2 ≤ 19/49 ≈ 0.388 |
| (Z/9)^2 | **30** (exact) | v_2 ≤ 10/27 ≈ 0.370 |
| C_3 × C_5^2 | **29** (exact) | auxiliary, used for (Z/15)^2 |
| (Z/15)^2 | **77 ≤ M ≤ 81** | v_2 ≤ 9/25 = 0.36 |
| C_3^2 × C_9 | **26** (exact) | M((Z/9)^3) ≤ 225, so v_3 ≤ 25/81 ≈ 0.309 |

So the largest reducible area in dimension 2 now lies between 0.2943 and 0.36. The largest reducible volume in dimension 3 is at most 25/81, down from 1/3.

What this means for progression-free sets: by Elsholtz–Roth (Theorem 1.2 and Proposition 6.2), a d-dimensional reducible set of volume v gives the Behrend-type constant C = 2·sqrt((2/d)·log2(1/v)), where smaller is better. So no two-dimensional reducible set can give C below 2.43; the previous limit was 2.30. No three-dimensional one can give C below 2.13; the previous limit was 2.06. For comparison, the best two-dimensional set known (area 0.2943) gives C ≈ 2.66. These results do **not** change the status of Erdős Problem #142. They only say how far this particular construction can be pushed in small dimensions.

## How the 3D bound follows from M(C_3^2 × C_9) = 26

Split (Z/9)^3 into the 27 cosets of 3·(Z/9)^3, which is isomorphic to F_3^3. A reducible set meets each coset in a cap, so in at most 9 points. Each line of the quotient F_3^3 lifts to a coset of a subgroup isomorphic to C_3^2 × C_9, which holds at most 26 points. So no line has three full cosets, and the full cosets form a cap in AG(3,3), which has at most 9 points. That gives at most 9·9 + 18·8 = 225 points.

## How it was obtained

- **GPT-6.3 Astra** (OpenAI) ran most of the searches and proposed the arguments for (Z/9)^2, C_3 × C_5^2, (Z/15)^2 and C_3^2 × C_9. It also produced the LRAT proof certificates for (Z/7)^2.
- **Claude** (Anthropic) found M((Z/7)^2) = 19 with its own exhaustive search. It then re-implemented every other computation from the mathematical description alone. It never ran Astra's code, and it checked Astra's outputs (witnesses, certificates) only as data.
- **Faruk Eren Çıracıoğlu** directed the work and provided the computer for the larger runs.

Both systems' counts agree exactly wherever they can be compared:

| Check | Claude | Astra |
|---|---|---|
| reducible 8-, 9-, 10-subsets of F_5^2 | 421,500 / 313,500 / 88,000 | same |
| C_3 × C_5^2, 30-point candidates tested (2nd route) | 23,505,600, none reducible | 23,505,600, none |
| (10,10,9) line configurations: normalized hits | 66 + 16 | 66 + 16 |
| affine orbits of 29-point line configurations | 69, SHA-256 `80b12cd1…297d775` | 69, same hash |
| (Z/15)^2 ≤ 83: triangles / survivors / 4-cycles | 418 / 112 / 39,604 (two orientations) | 209 / 56 / 19,802 |
| (10,10,8) line configurations: normalized records | 3,797 | 3,797 |
| (10,9,9) line configurations: normalized records | 14,761 | 14,761 |
| (Z/15)^2 ≤ 81: largest single-point extension counts (star / triangle cases) | 10 / 11 | 10 / 11 |
| C_3^2 × C_9: 27-point tests | 2,956,824, none reducible | same |

## Checking the results

- `python3 witnesses/check_witnesses.py` checks all the lower-bound examples (19, 30, 29, 26 and 77 points) in a few seconds, using only the Python standard library.
- `programs/` has the C sources of the exhaustive searches, one folder per group. Compile with `gcc -O3 -march=native` and add `-fopenmp` for `programs/z15/g15b.c`. `logs/` has their outputs.
- (Z/7)^2: the 11 CNF files and LRAT certificates of the upper bound are in `certificates/`. They were verified with `cake_lpr`, a formally verified checker, with `lrat-trim`, and with a separate RUP checker (`programs/z7/lratcheck.c`). `programs/z7/mred.c` repeats the search without SAT.
- (Z/15)^2 ≤ 83: `programs/z15/g15a.c` runs in about 15 minutes on two cores. (Z/15)^2 ≤ 81: `programs/z15/cover82.py` checks that every weight profile of an 82-point set falls into one of four cases, and `programs/z15/g15b.c` rules out each case. It takes about 10 minutes on 24 cores.

## How to cite

Faruk Eren Çıracıoğlu, *Upper bounds for non-midpoint reducible sets in small abelian groups* (2026), Zenodo, https://doi.org/10.5281/zenodo.25118661. That DOI always points to the latest version; version 1.0.0 is https://doi.org/10.5281/zenodo.25118662.

## Licence

Text and data: CC BY 4.0. Code: MIT.

## References

- C. Elsholtz, A. Roth, *A tower of reducible sets and new lower bounds for three-term progression-free sets in F_p^n and in the integers*, arXiv:2611.40206 (2026).
- Erdős Problem #142, https://www.erdosproblems.com/142
