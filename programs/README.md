# Programs

All programs are written in plain C (C99) or Python 3 (standard library). The C programs compile with `gcc -O3 -march=native`, and `z15/g15b.c` also needs `-fopenmp`. Their outputs are in `../logs/`.

Every exhaustive search tests reducibility with the peeling procedure: repeatedly delete any point that is not the midpoint of two remaining points. The set is reducible exactly when everything gets deleted.

| Folder | Program | What it checks | Runtime |
|---|---|---|---|
| `z7` | `mred.c` | growth-order search on (Z/m)^2 with affine normalization. `./mred 7 20 1` finds no 20-point set, `./mred 7 19 1` finds 19-point sets, and `./mred 5 10 0` reproduces the 88,000 ten-point sets of (Z/5)^2 | minutes |
| `z7` | `lratcheck.c` | a separately written RUP checker for the LRAT certificates in `../certificates/` | seconds |
| `z7` | `regen7.py`, `cover7.py`, `diff7.py`, `diff7b.py` | regenerate the 11-case split and the CNF encoding, check that the cases cover all normalized prefixes, and compare with the certificate CNFs | seconds |
| `z7` | `run_outside.sh` | runs `lrat-trim` and `cake_lpr` on all 11 cases | about 1 minute |
| `z9` | `prefixes9.py`, `pre9b.c`, `posctl.sh` | the (Z/9)^2 search: 252 normalized four-point removal prefixes, coset-cap branching. `./pre9b 31 0 <prefix>` for each line of the prefix list, and `posctl.sh` for the positive control (target 30) | about 1000 CPU-seconds in total |
| `c3c3c9` | `g339.c` | no reducible 27-point subset of C_3^2 × C_9 | 7 seconds |
| `c3c5c5` | `c355.c`, `c355b.c` | no reducible 30-point subset of C_3 × C_5^2, by two different normalizations | 1–3 minutes each |
| `c3c5c5` | `c355c.c`, `check29.py` | positive control: finds a reducible 29-point set and checks it independently | seconds |
| `z15` | `g15a.c` | no reducible 84-point subset of (Z/15)^2: (10,10,9) line catalogue, triangles, 4-cycles | about 15 minutes on 2 cores |
| `z15` | `cover82.py` | every weight profile of an 82-point set contains configuration I, II, III or IV | seconds |
| `z15` | `g15b.c` | rules out configurations II, III and IV, so there is no reducible 82-point set | about 10 minutes on 24 cores |
| `z15` | `check77.py` | checks the 77-point example | seconds |

The (Z/9)^2 run in `../logs/z9_le30_pc_run.log` used `pre9w.c`, a port of `pre9b.c` to the Microsoft compiler that replaces 128-bit integers with a pair of 64-bit words. The two builds give identical node counts on test cases.
