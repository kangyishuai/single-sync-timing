# Arithmetic supplement

The four rows of Table 1 appear verbatim in table-source.txt. The wrapper checks these numbers arithmetically. Compare the rows with the printed table. No LaTeX installation is needed. It needs no network, accounts, data sets, or third-party Python packages. Tested with CPython 3.12 and a C++17 compiler supporting signed and unsigned 128-bit arithmetic under the command c++. Use a POSIX environment and leave assertions enabled. Run from this directory.

    python3.12 -IB check.py

The shorter command below checks the prior examples, tie ordering and all columns of Table 1, including the one-observation loss. It needs no C++ compiler.

    python3.12 -IB check.py --short

The full run compiles into a temporary directory and does not change the packaged evidence. For a full run the wrapper check.py prints "All checks passed." The short mode ends after checking the printed table. On the reference machine the full run takes several minutes. Each compiled check must finish before its explicit timeout. A failed check or an interrupted run is not a certificate.

## What is checked

- For the target-prior proposition, prior.py enumerates labelled searcher sets. It forms Cartesian products for both the next round and the remaining post-broadcast lists. It uses all-failure paths, keeps the mass of the unseen labels and minimizes in each of the three information regimes. The second calculation uses inclusion-exclusion on the count of new labels. Four small instances with point, triangular and uniform priors have identical profiles for every fixed date and every scheduled observation date and identical adaptive optima. The label-dependent rule has miss probability 17/96 and expected miss count 41/48. These are finite checks. The unrestricted proof is in the main text.

- Section 6 uses roots.py to enclose the exponentials by rational bounds and check the 25 small pairs. examples.py encloses all 17 feasible cases by integer recursions with a certified cumulative rounding error. The other three rows violate the budget. check.py independently checks all 20 nearest team sizes by signed rational comparisons against square roots. The integer endpoint fields are authoritative. The six-decimal printed cells are checked by exact integer square comparisons. The last two CSV fields are illustrative.
- The last column of Table 1 uses absolute loss in labels. one-count.json contains both integer enclosures per row. Divide each endpoint by ten raised to the corresponding digits field. The checker rebuilds all eight intervals and compares them to this file. conditional.py encloses absolute expected costs at scale 10^240. It computes all conditional future-date costs before minimizing, averages under each forward law and then minimizes over observation dates. Bounds propagate by positive linear combinations, with outward rounding after division, and by coordinatewise minima. In particular the lower bound for a difference subtracts the upper endpoint of the second argument. This implements the definition of V1 directly.
- single.py independently accumulates the extra cost of each forced action relative to the fully adaptive Bellman value. The loss from continuing equals the current excess of the continuation cost plus the expected later loss. Stopping pays only the current excess. A look at j chooses the smallest forced-date loss, after which earlier rounds only propagate this chosen loss backwards. At scale Q=10^278 all divisions round down. The adaptive costs and both actions are within Kb+1 units of their exact scaled values, by contraction of the conditional average. A difference of action and value is therefore within 2(Kb+1) units. There are at most b nonterminal rounds and Kb further averaged exposures. Taking minima cannot increase the largest error. The checker adds one more unit for slack and requires overlap for all nine observation dates and both benchmarks. Each method must isolate the fixed and observation optima and strictly enclose the displayed loss within its rounding cell.
- Appendix A uses pair/certificate.py for the 293 closed tail intervals and all 16,256 smaller pairs. pair/bellman_check.py uses a different Bellman recursion, comparing each gain with the first-crossing calculation from certificate.py. The two checks use the same case generator. The tie count refers to exact equalities between stopping and continuing at individual states.
- Appendix B uses team/verify.py. Two C++ screens enumerate the same 2,704,699 keys in different orders. Only their 2,702,193 common strict exclusions stand. The other 2,506 keys include 485 disagreements. All of them, 8,462 small keys, and 166 additional audit cases are checked by both integer Bellman programs. Both intervals must overlap for every one of the 11,134 inputs. Each upper endpoint must clear the strict separator except at (18,3,6), where both intervals must contain the same exact value. inclusion.py computes that value, and the wrapper checks both rational costs and their difference. The second recursion also faces 118 comparisons with exact small cases.
- See [team/README.md](team/README.md) for the reconciliation and how to retain all audit files. The command python3.12 -IB check2/check.py runs the finite portion of Appendix B, with both screens and both direct methods. No input list of exceptions is trusted. The full verifier additionally covers the two infinite branches using rational enclosures, 154,367 boxes and 2,160 intervals of 120 bins each. The short-budget code checks the exact list of budgets.
- For the full calculation, retain the wrapper and its directory structure, including table-source.txt. A failed comparison, missing key or timeout leaves the result unverified.

These computations check the specified arithmetic statements. The reduction to those statements and the optimal stopping arguments are in the manuscript. There is no simulation. A fixed seed of 167903 selects extra audit keys only. The exhaustive proofs use no sampling.

## Matching the preprint source

The exact source is identified by these SHA-256 digests. A PDF regenerated on another system may have different bytes. Run the arithmetic checks from the directory containing check.py.

    1bf7c4196617363a1993b9521899cb1aa8485424ca71b9198caee313cbe61f6b  certificates.tex
    e5129e6a8cb18dbdb8c40a22bdf00d97de534d80ef31c6ca28281c492029aae1  discussion.tex
    933536853648402ae8233e7e8565a2db36f4e9aa819c6da2dd32fb444fe41125  estimates.tex
    cf80918b48d5bdca367bab157c95ae6592eff69e83fa69e0f1cc550f12393b80  extreme.tex
    92cf3ac04bd51d779bfd4b94e118635e9b9fe980230d472865cfc83333ed6954  finite.tex
    41b4c7c0f2b69157c5d3f36a721475160b12ce248d1397543228c004e0f9e52c  intermediate.tex
    01375d307fdaa43ebe6b9cf801ec612e099eabae52767dfbee74619df0929b89  introduction.tex
    005d3d0d5fcce00426b23c4fe2631baf3a8e5f1a2e0ef92eb66177cb40f02aff  lattice.tex
    b562831d0ad42e5426fe4e2fc0fccbba03c7934cdd82899703a6bd4b2f7754f6  main.tex
    c8093d10e774499b28ac7011d783371539bf1f32a16213a0fdde6baf7f253e54  observation.tex
    02847f7f3b0adf1ffbda521d0c41f05bc68713ae2ee9ab6d7d4d8dd05a0aa677  pairproof.tex
    926db5e9ee39cceadd31b7733f49423d637d42a93f31b8ed539b62e91bc3ee34  references.tex
    577637bee686d2202c80cc592bc728b4668e4d19f35b32dff84859527924afe6  sharp-look.tex
    67c9bb2096681de9b8cfb2a6adab0b9e2aa4cef3dfec623a7a185e2f3f4479eb  twodates.tex
