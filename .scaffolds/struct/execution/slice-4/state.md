# State: slice-4

Branch: `struct-viewer`   Head: slice-3's close (its record in `records/slice-3/`).

## Where it stands

Not started. `plan.md` written at slice-3's close (the author, 2026-11-29: "yes, finalize with this and write slice 4
plan"). Gate 0 answered (the author, 2026-11-29: "Yes, as recommended"): the queue frozen, the lanes in the order
listed, the three questions as recommended (`plan.md` › Gate 0). Starts after slice-3 closes.

## In progress

- Stage 1 merged: TRIM (`aaad11a08`), HOVER-PERF (`d0c24ad54`); checks green (3,908 tests, layout 825 pages 0).
- HOVER-PERF-2 (the author, 2026-11-29: "Yes, in slice 4": the engine's labelling while focused): HOVER-PERF's agent,
  `.claude/worktrees/hover-perf`, `struct/hover-perf-2`, `798d613ea`; its review (strong) running.

## Owners

Slice-2's owners are cold (SCENE, SELECTION, LAYERS, LOOKS, SHELL, CMDS, FIDELITY, HOVER): their areas go to fresh
agents briefed from the findings rows. Slice-3's: PAE-BOX (the box, the marks' tones, the engine's marker bits) the
warmest; MODEL-ARCHIVE, VIDEO, SYMMETRY, CMDLANG, SCENE-OTHER, EXT-ICONS cold.

## Next

1. HOVER-PERF-2: review, merge (plugin-ui's `./_test/*` export for the classic label test), `.v6` design line and
   changelog entry, `packages/struct/TODO.md`'s hover item removed.
2. Stage 2: UI-FIX and SCENE-FIX briefs.

## Blockers and open questions

None.

## Verify

Slice-3's last merge checks (unit, medium, tsc, lint, format, workspace, sizes, the app build, layout); the plugin
minimal +146.8 of +147 kB; the app's start under 4,945,000 B.
</content>
</invoke>
<invoke name="Bash">
<parameter name="command">cd /Users/davinci001/projects/molstar/molstar-v6/.scaffolds/struct/execution; sed -n 1,200p slice-3/loop.md | grep -n "^## \|^- \*\*" | cut -c1-120