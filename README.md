# The value of timing a single synchronization in parallel random search

**Yishuai Kang** · Independent Researcher

When should a team of independent searchers share their lists if they can do so only once? This repository accompanies the mathematical preprint. It includes the article, its TeX source and the calculations behind the finite examples and certificates.

[Read the preprint](paper.pdf) · [Source and checks](source-and-checks.zip) · [Arithmetic guide](anc/README.md) · [Example data](anc/examples.csv)

## What the paper measures

Each searcher avoids repeating its own inspections. Different searchers may inspect the same label. At the chosen round they exchange their lists. For the rest of the search they draw from the common set left at that time, without updating it again. The total number of inspections cannot exceed the population size.

The paper compares fixing the exchange date in advance, observing progress every round, and taking a single count on a predetermined date before committing to the exchange date. In the worst case, full monitoring can gain on the order of the square root of the population size in expected coverage over a fixed date. Yet the largest absolute loss from the single count, compared with full monitoring, tends to zero. The two worst cases involve different team sizes.

## Reproduce the calculations

Use CPython 3.12 in a POSIX environment. The short check uses the standard library and needs no network connection.

```sh
cd anc
python3.12 -IB check.py --short
```

For the full check, run the following command in the same directory with a C++17 compiler named `c++` that supports signed and unsigned 128-bit integers. Leave assertions enabled.

```sh
python3.12 -IB check.py
```

The full run rebuilds its calculations in a temporary directory. A successful run ends with `All checks passed.` The [certificate notes](anc/team/README.md) explain how to retain the intermediate ledgers. The checks concern the finite computations. See the paper for the general proofs.

## Files and attribution

The archive contains 14 TeX files at the top level and 37 files in `anc/`. The unpacked `anc/` here is identical to the archive copy. To build the manuscript, extract the archive into a fresh directory and use `main.tex` as the entry point. The [checksum list](SHA256SUMS) identifies this release.

The paper describes the author's contributions and use of AI tools. This is a preprint. No peer review or journal acceptance is implied. The statement about use of materials in the paper's AI disclosure refers to the author's research inputs. Copyright remains with the respective rights holders. This repository grants no additional open-source or data reuse license.
