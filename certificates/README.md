# Certificates for M((Z/7)^2) <= 19

A hypothetical reducible 20-point subset of (Z/7)^2 is split into 11 cases by normalizing its first deleted points with affine maps. Each case is a CNF formula (`z7/caseNN.cnf`) whose unsatisfiability is certified by an LRAT proof.

- `z7/*.cnf`: the 11 formulas (about 2 MB in total).
- `z7_proofs_cnf_lrat.tar.xz`: the formulas together with the 11 LRAT proofs (650 MB once unpacked; `case01.lrat` alone is 537 MB).
- `z7/lrat_sha256.txt`: SHA-256 checksums of the LRAT files.

To check, unpack with `tar -xJf z7_proofs_cnf_lrat.tar.xz` and run either checker on each case:

    cake_lpr caseNN.cnf caseNN.lrat     # https://github.com/tanyongkiam/cake_lpr (prints "s VERIFIED UNSAT")
    lrat-trim caseNN.cnf caseNN.lrat    # https://github.com/arminbiere/lrat-trim (prints "s VERIFIED")

For case 01, cake_lpr may need `--CML_HEAP_SIZE=5000 --CML_STACK_SIZE=1000`. The outputs of both checkers, and of a separately written RUP checker (`programs/z7/lratcheck.c`), are in `logs/`. `programs/z7/regen7.py` regenerates the case split, and `programs/z7/cover7.py` checks that the 11 cases cover all normalized prefixes.

The CNF and LRAT files were produced by GPT-6.3 Astra. They were checked here as data; the program that generated them was not run.
