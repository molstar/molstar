# State: slice-1   (updated 2026-11-26, by the orchestrator)

Branch: `struct-viewer`   Head: `064793df2`

## Where it stands

**Paused for the author** (2026-11-26, after the overnight run). Every lane of stages A, B and C is merged; GATE 1
answered; GATE 2 decided as recommended overnight ([gate-2.md](gate-2.md), the author's to reverse); NOVICE (partial)
and MEASURE done; every budget met ([findings.md](findings.md), MEASURE). Unticked: GATE 3 and FINALIZE, both the
author's.

## For the author, in the morning

1. **The Storybook** (`pnpm --filter @molstar/storybook storybook`, `Struct*/Viewer/`): `Design/Real plugin`, the six
   `MolViewSpec stories` (Kinase steps its scenes and camera), and the mocks on the real plugin (Shell; Help; three
   StateTree and four Volume stories); the rest still on the fake plugin (G-10). That is GATE 3.
2. **[foldback.md](foldback.md)**: B1–B10, "merge all, except …".
3. **[gate-2.md](gate-2.md)** and **[gaps.md](gaps.md)** (G-1 … G-11): "as recommended, except …".
4. **Slice-2's plan**: [../slice-2/plan.md](../slice-2/plan.md), its five Gate 0 questions.

## In progress

Nothing running. No lane worktree left; the Storybook preview on port 6006 still serves `struct-viewer`.

## Next

1. The author's answers above, applied in one commit each (fold-back first: `_method/`, principles).
2. FINALIZE: reconcile (`fixes.md`'s three novice items carried to slice-2; the designs' Built notes; `status.md`;
   `packages/struct/TODO.md`), the gate once more, the record in `records/slice-1/` (FINALIZE ticked, "Closed <date>"
   here), slice-2's plan agreed at its Gate 0.

## Followups

- Open items: `packages/struct/TODO.md`, `fixes.md` (three, carried), `gaps.md`.
- Test runs exclude particle and Prism tests (the author, 2026-11-25); Dawn installed in `.cache/native` (WebGPU on
  Metal); native GL left to CI; the large fixture `data/large/4v6x.bcif` fetched by `scripts/fetch-large-fixtures.mjs`.

## Blockers and open questions

- The author's: GATE 3, the fold-back, GATE 2's and the gaps' exceptions, slice-2's Gate 0.

## Verify

The scaffold's checks ([../../AGENTS.md](../../AGENTS.md), Checks), after `git add .scaffolds`. None red at the head.
