# PC-90070 · Weight 31 for the [[5278,1456]] logical-spectroscopy product

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90070) · [original specification](https://github.com/OpenRSI-Foundation/physics-commons/issues/1137) · [proof PDF](proof.pdf) · [proof and sources](proof.md)

For the fixed code12 input we obtain **32 ≤ dX = dZ ≤ 58**. Every nonempty support through weight 31 passing the opposite parity checks is a single same-type row: 819 of weight 18 and 1,092 of weight 19 per sector. The upper witness is due to Hu and Zhang. This improves their reported lower bound of 31 by one. The exact distance remains open.

The calculation has two parts. For supports in a single kind of array, we prove an exclusion in a shorter classical factor by cyclic erasure, disjoint information sets and exact lifting. For mixed supports, we use the individual slices and the total weight budget. Any minimum counterexample would also have to satisfy every stabilizer overlap bound. Transposition is checked directly, so it suffices to search one sector.

## Reproduction

Use Linux on x86-64, Python 3.10+ (standard library), and a recent GCC with C++20, 128-bit integers and OpenMP. We used Python 3.12 and GCC 13.3. Run from the checkout root. For example:

```sh
python3 -B verify.py input
OMP_NUM_THREADS=120 python3 -B verify.py full
```

`full` includes the input checks. Set the thread count to suit the machine; the default is 8. Allow several GB of RAM and at least 2 GB of free disk for scratch files. A run on a smaller machine can take hours. Keep runs in different checkouts: all stages within one checkout use `run/`.

On first use [instance.py](instance.py) fetches two files at one pinned AgentQED revision. For offline operation, copy the exact bytes into the listed paths first:

- [Matrices](https://github.com/hongyehu/AgentQED/blob/9b904f7cbbcc7733502c8e97a350c23fd4544800/codes/open/code12.json) → `run/code12.json`, SHA-256 `474bd337a168a54dd9e60c25e9e46d93d81dc1a74e0776c7813df3dd04a82c25`.
- [Bounds and Z support](https://github.com/hongyehu/AgentQED/blob/9b904f7cbbcc7733502c8e97a350c23fd4544800/results/code12.json) → `run/result12.json`, SHA-256 `c59b5ea8ad37095ac4a8895f5ec31666fffcaa891a784c16522f259c7e6af5ba`.

The verifier checks both digests. The Z support is `witness.support` in the second file. The X support is obtained from it by transposing both arrays as in the proof. Neither a previously reported lower bound nor an external verification service is used.

The [driver](verify.py) builds the programs, runs the controls, regenerates every list of pending masks from the beginning, and compares all 39 stage outputs with [check_output.txt](check_output.txt). Successful full verification ends with `Verified all stages` and the SHA-256 of this block of outputs. The comparison is an additional reproducibility check. It does not replace execution of the exclusions. There is no official automatic checker for this question.

Other modes are useful for inspection. Only `full` runs all parts together:

| Mode | Checks |
|---|---|
| `input` | Matrix presentation, row counts, transposition, rank, commutation, small restrictions and both upper witnesses. |
| `controls` | In addition, detect removed check orbits, synthetic relations and a boundary case at weight 31. |
| `pure` | Input checks and the factor exclusion only. |
| `mixed` | Input checks and the mixed enumeration, **conditional on the factor exclusion**. |

## Where to inspect the computation

- [mixed.cpp](mixed.cpp) enumerates mixed slices, including small-cell bounds, affine completion and all incident-position branches. [base.hpp](base.hpp) defines the common time masks.
- [seed.cpp](seed.cpp), [selectors.hpp](selectors.hpp) and [pure.hpp](pure.hpp) implement the cyclic covers, singleton deletion and binary kernel construction. Each binary mask file is an array of native unsigned 128-bit integers; a one bit is a forbidden **output time**, not a selected physical site.
- [pack.cpp](pack.cpp) and [packing.hpp](packing.hpp) generate and check disjoint systematic sets. [planes.cpp](planes.cpp) and [extend.cpp](extend.cpp) generate the larger selector spaces through all required parent unions.
- [fiber.cpp](fiber.cpp), [lifting.hpp](lifting.hpp), [sparse.cpp](sparse.cpp) and [sparse.hpp](sparse.hpp) implement sparse projections, including every affine lift. [intersect.cpp](intersect.cpp) covers the final pairs. [test_pure.cpp](test_pure.cpp) checks deletion, planted relations and both sides of the cutoff.
- The [work log](log.md) and [redacted trajectory](trace/actions.jsonl) include the exploratory algorithms and tests. Their intermediate counts can differ from those in the proof. The final numbers correspond to this release.

## Credit and license

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally through supervision and computational resources. OpenAI Codex (gpt-6.3-astra xhigh) performed source searches, derivation, implementation, computation, verification and drafting. See the proof for the work of Lee, Hu and Zhang and the problem proposal by Qian.

Our text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and our code under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). External inputs and quoted excerpts retain their original terms.
