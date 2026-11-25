# Fold-back: what slice-1 taught (draft, for the author)

Written in full at FINALIZE (the checklist). Until then, candidates are collected here as they come, each in the
slice-0 form: "Proposed: … Why: … Where: …", with its code (P principles, D a design, S a package `_spec`, C a check,
L the next loop file).

## Candidates, collected during the slice

1. **"Zero-alloc" is a judgment, not a byte count.** (P, L)
   - Proposed: §zero-alloc-hot-loops keeps its rule (no avoidable allocation in steady-state frames and hot loops) and
     says what passes: a small constant per event, measured and stated in the package's Performance row (a coalescing
     microtask, the event object a listener asked for). What blocks a merge is avoidable per-frame or per-move work,
     work that grows with the scene or the stream, or a regression against the base. A guard test budgets the
     measured constant, not 0 B, where the constant has a stated cause.
   - Why: the author (2026-11-25), after HOVER's pointer move measured 30.5 B with no listener (the microtask that
     coalesces the 3D highlight write): "obviously we need to take the "zero alloc" with a grain of salt". The loop
     had read the rule literally ("allocations block merges"); CANVAS's camera mirror, a snapshot on every drawn frame
     with the camera still, is the case the rule exists for.
   - Where: `principles/architecture/bootstrap-patterns/hot-loop-allocations/README.md` (the rule's line and Shape),
     the package README's item 8 ("zero-alloc hot loops"), `_method/loop.md` (the merge's perf gate).
