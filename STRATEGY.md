# Strategy

Exact minimum set cover, U ≤ 40, M ≤ 64, T ≤ 64, one file in
(`MAKEFUN_INPUT_DIR`, fallback `/input`), one file out
(`MAKEFUN_OUTPUT_DIR`, fallback `/output`), one answer per line, `-1`
when some element is in no subset. Python standard library only.

## Method

- Subsets as bitmask ints; empty, duplicate and dominated subsets
  (contained in another subset) removed.
- Upper bound: greedy cover, then greedy with every remaining subset
  forced first in turn (skipping first subsets whose size lower bound
  already reaches the incumbent). Forcing the first subset closed most
  of the greedy gap on the public batches (greedy alone was optimal on
  12/56 coverable practice instances, forced-first on 32/56), and a
  tight incumbent prunes the proof search far more than it costs:
  search nodes on the practice batch fell from ~51k to ~32k.
- Branch and bound branching on the uncovered element with the fewest
  still-available covering subsets (dynamic degree via per-element
  subset bitmasks). Candidates are ordered by new coverage, candidates
  whose new coverage another candidate contains are dropped, and
  branching partitions the candidates: branch i takes candidate i and
  excludes the earlier ones, so sibling subtrees never repeat a cover
  (this alone cut nodes ~84k → ~53k versus plain branching on the
  practice batch).
- Lower bounds: fewest largest subsets whose sizes add up to the
  uncovered count, plus a dynamic packing bound computed when close to
  the incumbent — greedily pick uncovered elements no two of which
  share an available subset; each needs a distinct subset. Memoisation
  on (uncovered, excluded) states.
- Variants measured and rejected: iterative-deepening decision search
  (repeatedly proving smaller sizes infeasible was slower than one
  branch-and-bound pass), dual/LP-style element weights (fewer nodes,
  more time), element-domination preprocessing (no node win), packing
  bound at every node (scan cost beat the pruning).

## Validation

- Public examples, run as the grader does (env dirs, `python3 -P -s
  main.py`), outputs byte-identical to the reference outputs:
  ex1-brief, ex2-edges, p1-practice, p2-large all OK.
  Wall times on this shared VM under load (min of 7, Python 3.12):
  ex1-brief 30 ms, ex2-edges 334 ms, p1-practice 925 ms,
  p2-large 954 ms. The machine was running several other builds
  (load ≈ 4 on 4 cores), so these overstate unloaded time; in-process
  solver time for the practice batch measured ~0.55 s under lighter
  load. Cap is 1.7 s per case.
- `grade-local` could not run here: the process driver needs
  python3.13 (only 3.12 installed) and the docker driver has no
  Docker. The manual env-dir runs above mirror its process driver.
- Random small instances vs brute force: 600 instances (U ≤ 16,
  M ≤ 20, including empty/duplicate subsets and impossible ones),
  0 mismatches.
- Hard unfiltered random instances (30 each, solver only, under the
  same load): U=40 M=64 subset size 3 → 26 ms/instance, size 4 →
  34 ms, size 5 → 59 ms, sizes 3–7 → 25 ms, sizes 5–10 → 30 ms;
  U=30 M=42 sizes 4–8 → 2.9 ms. Answers 5–15. These are unfiltered;
  the hidden instances are sized so the reference stays fast.

Validated locally before submission.
