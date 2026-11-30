# archive/gpu-perf-rejected

This branch holds no usable code. Its tree is the same as `main` plus this file.
It exists so that every commit from the GPU perf arc (2026-11, xpmath v0.3.0 to
v0.4.0) that did NOT land stays reachable. Each row below is the tip of a former
`wip/*` branch, merged here with `git merge -s ours`.

Before trying a speedup idea, look for it here. Read the reason column first.
To recover code: `git show <tip>` or `git checkout <tip> -- <path>`.

Reasons come from the plan and status notes in xpmath-kokkos
(`docs/GPU_PERF_PLAN.md`, `docs/GPU_PERF_PLAN_STATUS.md`,
`docs/GPU_PERF_PARKED.md`). Where a note does not give a reason, the row says so.

## Tried and rejected (do not retry without a new idea)

| tip | former branch | what was tried | outcome |
|---|---|---|---|
| ddd5701 | wip/P2.2-tf | inline TF multiply/divide/sqrt (FULL) plus renorm copies | NO-GO. TF science after/before: A100 1.646, GB300 1.383 (slower), MI250 0.735, MI300 0.695 (faster). Nothing landed. |
| fa013f2 | wip/P2.2-tf-mkeep | FULL but multiply stays NOINLINE | diagnostic variant of the above; nothing landed |
| b3b6fcd | wip/P2.2-tf-sqrt | only sqrt inline | diagnostic variant of the above; nothing landed |
| 5e59302 | wip/P2.2-qf | inline QF multiply/divide/sqrt plus renorm copies (2 copies dropped, not bit-identical on MI250) | parked (PARKED row 2); re-test was planned at P3.4[qf]. Nothing landed. |
| f6c3a4f | wip/P3.1-ff | FF fast log, 1 Newton step | rejected at gate; FF log stays at 2 steps |
| 92b4580 | wip/P3.1-tf | TF fast log, 2 Newton steps | rejected at gate (stage A, exit 2; worst 24.6 bits lost near 1) |
| 25f0411 | wip/P3.1-dd | DD fast log, 1 and 2 Newton steps (2-step override) | cheapest failing evidence for the first attempt; a later P3.1[dd] version landed (3ab255a, c9e342e) |

## Superseded: a different or trimmed version landed

| tip | former branch | what it was | where the landed version is |
|---|---|---|---|
| 1fce03c | wip/P3.2-dd-chain | fast complex log/exp call the fast real ops | not landed as written; trimmed version landed (11c139c, ff25642) |
| ae607d9 | wip/P3.2-tf-chain | fast complex log calls the fast real log; 6c9828a (same branch) is the Newton-calls-fast-exp change | 6c9828a landed as 7a22449; ae607d9 itself did not land; chain finished at 8522dfc |
| 8b5c338 | wip/F-b200-acos | candidate F1 for the B200 DD:c:acos fault (log1p renormalises log result); 67949b7 beneath it is a throwaway barrier experiment | the same idea landed as 0769d6d (C-b200: dd log1p renormalises log's result) |
| 19b6d8f | wip/P3.0 | perf-vs-accuracy policy memo | brought onto staging as edb4c6f (docs/PERF_ACCURACY_POLICY.md) |

## Test infrastructure never landed (no library code)

| tip | former branch | what it is | status |
|---|---|---|---|
| 18da0d4 | wip/P0.5c | GB300 as an accuracy gate in xpmath CI: sweep_device_gate_gb300, a GB300 baseline, CI test counts, a GB300 column in DEVICE_PRECISION.md. Changes no header. | not landed: the P0.5c section did not say to move gpu-perf and ledger row 1 was open. Not a rejection. Its baseline predates Phase 3, so it must be re-scored on current main before use. Planned as task G1 after v0.4.0 (xpmath-kokkos docs/GPU_PERF_PLAN.md). |

## Not in this archive

`docs/xpmath-kokkos-pointer` (a docs pointer, not an experiment) stays as its own branch.
