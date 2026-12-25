# C_1b > 0.38075: computer-assisted lower bound for the Erdős minimum overlap constant

Candidate lower bound for the Erdős minimum overlap constant (Erdős Problem #36, constant 1b of
[optimizationproblems](https://teorth.github.io/optimizationproblems/constants/1b.html)): for every measurable
h : [-1,1] → [0,1] with integral 1, the maximum over all real x of ∫ h(t)(1 − h(t+x)) dt is larger than **0.38075**.
No evenness is assumed. The previous value in the table is 0.380740200030115 ([Ercan2026-1b]).

**Credit.** The analytic method is that of Eren Ercan, *Extremal functions and an O(N^(1/3) log N) error in Erdős's minimum overlap
problem*, [doi 10.5281/zenodo.25618379](https://doi.org/10.5281/zenodo.25618379): the lifted certificate with two quadratic forms (even and odd part), the inertia test,
the improvement step for the odd part, and a tree over the cosine moments. What is new here: **product constraints**
(products of two nonnegative affine functionals of the even part, PROOF.md section 3), our own multipliers and tree, and checkers written from scratch.
None of Ercan's programs were run and none of that data is used.

Status: **candidate, unrefereed.** It was checked only with this repository's own AI-written programs, run by the submission's AI agent. Nobody else has replayed it. Independent
replay is welcome.

## Contents

| | |
|---|---|
| `PROOF.md` | statement and proof; what the programs have to check |
| `tree/` | the tree: 33,732 splits, 33,733 leaves, 46,383 records of improved bounds for the odd part (38,020 of them improve something), with the multipliers (220 MB) |
| `verify/` | the checkers |
| `logs/` | their output |
| `search/` | the search code (PyTorch); not needed for the verification |
| `SHA256SUMS` | hashes of the data files; SHA-256 of this file: `8605cf5f7461531e9f1480130062731c624b3812829b81a5bf9a127a70e53750` |

## Verify

```
cd verify
OMP_NUM_THREADS=1 python ver1t.py ../tree 0.38075 7
python export.py ../tree tree.bin && rustc --edition 2021 -C opt-level=3 -C target-cpu=native -o main main.rs && ./main tree.bin 0.38075 7
rustc --edition 2021 -C opt-level=3 -C target-cpu=native -o dd dd.rs && ./dd tree.bin 0.38075 7
python ver3.py ../tree 0.38075 7        # slow
```

The last argument is the number of processes. Each program walks the tree from the root box itself, checks that nothing is left out, checks every leaf and every improvement step, and ends with `ALL PROVEN`.
On a 12-thread desktop expect roughly one to three hours for each of the first three; `ver3.py` is much slower.

| program | arithmetic |
|---|---|
| `ver1.py`, `ver1t.py` | numpy float64 with a-priori bounds for every rounding error; tables from mpmath |
| `main.rs` (`export.py` only converts the data) | Rust standard library, interval arithmetic rounded outwards after every operation |
| `dd.rs` | Rust standard library, double-double (about 32 digits), formulas of `ver3.py` (exact integration by parts, plain Gaussian elimination); rounding errors not bounded formally |
| `ver3.py` (slow, run on part of the checks) | Python integers in fixed point with 240 fractional bits, no floating point in the decisions; its rounding errors (about 1e-70) are not bounded formally |

At 78 nodes (`search/relax.txt`) and below them the recorded bounds for the odd part are written slightly larger (0.2 %, at one node 1 %) than the search found them, because the exact values were too tight for
interval arithmetic. This is a weaker claim, and everything below those nodes is checked with it.

Smallest certified margin over all leaves: 1.143e-09 (the leaves are accepted as soon as they pass T, so this number says nothing about how far T could be pushed).

`dd.rs` uses the formulas of `ver3.py` in double-double arithmetic (about 32 digits, rounding errors not bounded formally) and checks the whole tree. The slower `ver3.py` was run on
11,179 of the 71,753 checks, all passed; it has not been run on the rest. `ver1t.py` and `main.rs` take the double above 0.38075 as T.

All programs were run in several parts with their `CACHE` option (a check that passed is remembered by a hash of all its inputs), so the times in the logs are only those of the last part. About a third of the `main.rs` checks were passed by an
earlier version of that program with the same interval operations in a different loop order (slower). A complete run of the published files without a cache has not been made.

## AI assistance

The code, the checkers, the runs, the proof text and this file were produced by an AI agent (Anthropic Claude) under the submitter's direction.

## Licence

MIT, see `LICENSE`.
