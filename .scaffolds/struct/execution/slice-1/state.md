# State: slice-1   (updated 2026-11-25, by the orchestrator)

Branch: `struct-viewer`   Head: `7c0987e0a`

## Where it stands

GATE 0 answered ("As recommended", `c13c7f48c`): answers 1–4 in commands.md, the rest in the briefs and the plan's
Re-plan line.

## In progress

The author (2026-11-25, evening): "run the loop to the finalize step as overnight run, i will review the storybook,
foldback, and slice 2 plan in the morning." The loop runs as Running while the author is away says: GATE 2 decided as
recommended (listed in `gaps.md`), GATE 3 deferred, FINALIZE prepared for the author (foldback, record draft, slice-2's
plan), not closed.

Running (started 2026-11-25):
- ADAPTER (`struct/adapter`, fast): the real plugin in the Storybook; the MolViewSpec stories (item 4).
- CMD (`struct/cmd`, strong): started after DATA's merge.
- SEQ (`struct/seq`, strong): started after CANVAS's merge (`@molstar/seqx-viewer` added to the plugin first).

Test runs: only the touched folders, particle and Prism tests excluded (the author, 2026-11-25). Dawn is in
`.cache/native` (WebGPU on Metal); native GL is left to CI.

## Next

1. CANVAS's merge; wave 5 (SEQ, VOLPART after CANVAS: both touch the engine's side) and wave 6 (TOOLS, EXTHOST), three at once; GATE 2 as recommended; FIX; MOCKS1, MOCKS2, EXAMPLES; NOVICE; MEASURE; FINALIZE prepared.

## Followups

- None new: the open ones are in `packages/struct/TODO.md` and `fixes.md`.

`packages/struct/TODO.md` does not exist until CORE; carried from slice-0 with their owners:

| Followup | Taken by |
|---|---|
| the seq viewer's size check red (1,592.8 kB against < 1,592.0 kB) | SIZES (B5) |
| `@molstar/ui` has no size command | SIZES (B4) |
| `run`'s `checkArgs` skips `mapped`, `conditioned`, colors, vectors, lists | GROUP (Gate 0, 4) |
| region-view's axe flake not reproduced | watched by every ui quick run |
| `visual-language.stories.tsx` past the module-size bound; the mocks' dark stage canvas | slice-2's view lanes |

## Blockers and open questions

- GATE 0 ([plan.md](plan.md), Gate 0).

## Verify

The scaffold's checks ([../../AGENTS.md](../../AGENTS.md), Checks), after `git add .scaffolds`. The base's red check:
`node packages/seq/_measure/sizes.mjs --only viewer.ts` (1,592.8 kB at `a4f622693`).
