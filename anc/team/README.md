# Rebuilding the finite certificate

From the reproduce directory, run with assertions enabled in a POSIX environment. CPython 3.12 and a C++17 compiler supporting 128-bit integers are required. Select a new writable directory for the second command if the full evidence is wanted. Either command suffices to run the finite check.

    python3.12 -IB team/verify.py --middle-only
    python3.12 -IB team/verify.py --middle-only --audit-dir audit

The second command writes roughly 250 MiB including the two complete ledgers. Omit --middle-only to include the two analytic tail programs. Run the top-level check.py for the paper as a whole. An isolated run of paired.py on an existing table cannot detect a missing row in that table. Any error, timeout, unexpected digest or incomplete run leaves the certificate unverified.

## Which numbers are trusted

The analytic input is the inequality of Appendix B, with a positive residual before squaring. Both screens share this input. The implementation of each screen starts from the integer budget constraints. Each writes a pass or a hold for every key. A hold means that the program makes no claim of strict separation. There is no reliance on a precomputed exception list.

* A enumerates in n, K, b order. Its binary scale is 2^58. It encloses powers by repeated squaring and sums variance levels against nonnegative falls in upper suffix maxima. Its last two columns bound the squared-test slack and the positive residual from below, both in units of 2^-58.
* B enumerates in b, K, n order with decimal scale 10^15. It bounds the variance correction by alternating binomial terms and uses upper bounds for successive variance increments. It checks the unsquared comparison as well. Its last column bounds the gap below 0.007494 in normalized units of 10^-12. These three margins must be ranked separately.
* Each successful row gives a minimizing date l and a pair t,t+1 containing it. The central minimizing date agrees on every joint exclusion. The two permissible neighbors differ on 1,228,377 rows. Each such choice is recorded in neighbors.tsv. The inequality for a chosen pair uses the actual outer gaps on both sides, with no restriction to a prescribed closest neighbor.

For fixed n,b the legal K form a contiguous block from 3 through floor(n/b). Assign each block an offset equal to the total length of all earlier blocks in n,b order. Offset plus K minus 3 maps the domain bijectively to 0 through 2,704,698. The byte at each position in reconcile.py must undergo exactly one first-screen transition and one second-screen transition. Records with missing, repeated or illegal keys fail. The two screens exclude 2,702,193 and 2,702,678 triples, respectively. The intersection has size 2,702,193. All 2,021 common holds and 485 one-sided holds require both direct calculations.

## Arithmetic contract

Use m=n−Kl>0, p=p_l, v=v_l and r=b−l. The three common upper bounds for the mean remainder J are 4pv/9, K(K−1)r²np²v/(2m³), and 2np²v/(9m). B may also minimize with 4np²v/[9(np+m)]. Each bound is separately valid by Appendix B. A uses the minimum of three, B of four. A fourth bound can certify a case which A holds. Direct recursion remains mandatory in this event. All denominators in the outer gaps must be strictly positive, including the explicit date-zero check. A vanishing gap outside the pair cannot count as a zero ratio. The remainder is zero at the terminal date, but the terminal variance is retained.

## Independent checks and their limits

The paired table keeps every held key, plus the lowest twelve margins by each measure, a fixed-seed sample of 128 keys and seven endpoint cases, with duplicates removed. This adds 166 keys. The smallest positive A residual occurs at (100,10,10). The smallest A squared slack and B normalized gap occur at (100,8,10), with integer lower endpoints 53415632484 and 46591 respectively.

For this table audit.py forms powers from exact integer numerators and denominators, keeps the variances as exact fractions, then encloses the final f and g values on a grid of spacing 10^-35. For A it checks both reported margins. For B it subtracts the exact reported decimal gap from the threshold before repeating the strict test. It checks 817 positive decisions at 651 different keys, including every one-sided exclusion. This audit supplements the two complete screens. It does not independently prove their shared inequality.

The two direct programs receive exactly the same sorted 11,134 keys. These include all 8,462 small keys, 2,506 held keys and 166 additional probes. The driver verifies every returned key, overlap and strict upper separation by integer comparisons, with exact rational inclusion at (18,3,6). Both direct methods have their largest nonexceptional normalized upper endpoint among these keys at (19,3,6). The direct programs use scales 2^43 and 12 times 10^12. See the appendix and [the second recursion](../check2/PROOF.md) for their different error arguments.

The reference directory contains the selected keys, both direct outputs, coverage statistics and SHA-256 digests for the regenerated files. Digests check reproducibility of the files. Arithmetic tests must pass independently. check_faults.py exercises dropped keys, malformed rows, one-sided holds, nonpositive residuals and exact equality. No simulation enters the bound.

## Optional stratified audit

After building the full ledgers with the second command, run the following from the same directory.

    python3.12 -IB team/layers.py audit

Group the joint exclusions by consecutive n bands of length 100 starting at 81 and by the binary lengths of K and b. Select the smallest squared slack of A in each occupied group, breaking ties lexicographically. This relies on the verified ledger identity that every A pass is a joint pass, and explicitly checks both records of each selected key. There are 404 strata and 808 checks. These may overlap the first audit. Do not add the counts to estimate distinct coverage.
