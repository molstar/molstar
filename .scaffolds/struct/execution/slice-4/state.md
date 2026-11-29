# State: slice-4

Branch: `struct-viewer`   Head: slice-3's close (its record in `records/slice-3/`).

## Where it stands

Not started. `plan.md` written at slice-3's close (the author, 2026-11-29: "yes, finalize with this and write slice 4
plan"). Gate 0 answered (the author, 2026-11-29: "Yes, as recommended"): the queue frozen, the lanes in the order
listed, the three questions as recommended (`plan.md` › Gate 0). Starts after slice-3 closes.

## In progress

- Stages 1–2 merged: TRIM, HOVER-PERF, HOVER-PERF-2, UI-FIX, SCENE-FIX (`863c143d9`, `f1c299b2a`).
- Asked: the layout check's RTL pass (never rendered RTL: `check.mjs`'s `addInitScript`); fix now or slice-5.

## Owners

Slice-2's owners are cold (SCENE, SELECTION, LAYERS, LOOKS, SHELL, CMDS, FIDELITY, HOVER): their areas go to fresh
agents briefed from the findings rows. Slice-3's: PAE-BOX (the box, the marks' tones, the engine's marker bits) the
warmest; MODEL-ARCHIVE, VIDEO, SYMMETRY, CMDLANG, SCENE-OTHER, EXT-ICONS cold.

## Next

1. Stage 3: CLIPPING-3 and HIST-LOG-2 briefs, worktrees, lanes.

## Blockers and open questions

None.

## Verify

Slice-3's last merge checks (unit, medium, tsc, lint, format, workspace, sizes, the app build, layout); the plugin
minimal +146.8 of +147 kB; the app's start under 4,945,000 B.
</content>
</invoke>
<invoke name="Bash">
<parameter name="command">cd /Users/davinci001/projects/molstar/molstar-v6/.scaffolds/struct/execution; sed -n 1,200p slice-3/loop.md | grep -n "^## \|^- \*\*" | cut -c1-120