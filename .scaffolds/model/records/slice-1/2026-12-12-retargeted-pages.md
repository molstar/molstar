# slice-1: retargeted pages (2026-12-12 to 2026-12-12)

## Asked

- A scaffold for `@molstar/model` to track its changes ("maybe let's add scaffold for model too?"), M1 its first work.
- Gate 0: "Yes, as recommended"; the close: "yes, continue with all the work planned here".

## Decided

- `ParticlePagesChange.retargeted` (question 1, as recommended; the alternative, such pages counted `posed`, not taken:
  the store would write them again). `model.md` section 5.
- The same particles by identity (question 2, as recommended), built by the arrays a `withTargets` list shares.
- The store writes a retargeted page again where any id is newly mapped (found by the review). `particle-store.md`
  section 1.

## Delivered

| Lane | What | Commits | Verified by |
|---|---|---|---|
| RETARGET | the class, its consumer, the specs, the design | `995179c19`, `f00217f1f`, `84280054e`, `b493de5f5` | `particle-slots.test.ts` and `target-paged-dispose.test.ts` (each new case failing on the parent or without its fix); the workspace's quick lane; tsc, lint, format, workspace; a fresh reviewer (one must-fix, fixed) |

## Learned

- What a consumer keeps by slot may depend on which ids are mapped (the store skips unmapped ones): a class of the
  model's says what the data did, not what each consumer may keep. Not merged (no fold-back this run).
- A spy on a prototype outlives its case within a file: clear it where a case counts calls.

## Left open

- A retargeted page written again on any newly mapped id, not only its own: `packages/model/TODO.md`.
- Nothing is pushed.

## Self-check

The principles did not change.
