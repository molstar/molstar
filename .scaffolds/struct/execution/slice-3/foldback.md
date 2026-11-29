# Fold-back: what slice-3 taught (draft, for the author)

Slice-3 put the first extensions on Struct\*'s places: Scene's other rows (SCENE-OTHER), Assembly symmetry (SYMMETRY),
the PyMOL and VMD console (CMDLANG), Model Archive with the PAE (MODEL-ARCHIVE, MODEL-ARCHIVE-2), video export (VIDEO),
then the author's gate and what it asked: an extension's own icons (EXT-ICONS) and the PAE box (PAE-BOX, PAE-BOX-2: its
gestures, its ✕, the marks' two tones in 3D as an engine change, kept under a hover, the ranges on the diagonal and the
axes, the tones as look params). The first slice to run slice-2's B1–B16, two lanes at a time, and the first with two
cold pickups (MODEL-ARCHIVE and VIDEO resumed by fresh agents after the orchestrator's context ran out).

Each proposed change is one item the author decides: "Proposed: … Why: … Where: …". Where to: **P** principles, **D**
a design, **S** a package `_spec`, **C** a check, **L** the next loop file (and `_method/`).

## A. What each gate, lane and use found, by kind

Counted from `findings.md` (nits in brackets), the gate's asks and the measurements.

| Gate, lane or use | Bug | Missing design | Look | Other |
|---|---|---|---|---|
| lane reviews (7, fresh; strong for the extensions and the engine) | 31 [16] | — | — | — |
| the lanes' own (their reports) | 1 | 8 | — | — |
| the orchestrator's looks (before each fix round, and the merged app) | 9 | — | 5 | — |
| the orchestrator's merges | — | — | — | 3 (a tsc red past a lane's green; a conflict; a guard test red on `struct-viewer`) |
| the author's gate (the four in the app) | 3 | 4 (custom icons; two tones in 3D; marks kept under a hover; tones configurable) | 3 | 1 (a designed mark removed on a misread brief) |
| the measurements | — | — | — | 2 (the hover +4.25 kB a step, open since slice-2; the start raised three times) |

The reviews found most bugs and none of the box's gesture bugs; the author's one gate found three bugs, three looks and
four design asks on one surface (the PAE box), the part no look had driven. The orchestrator's looks found what the
lanes' stories could not: a model not coloured on load, a track listed and not drawn (B9 and B11 held). Every design
ask the gate raised was answered the same day and built in the slice.

## B. What this work taught

1. **A brief calls a designed mark a bug only after reading its design.** (L)
   - Proposed: a brief's item that removes something names the design line it contradicts, or asks.
   - Why: PAE-BOX's brief called the scored range on the diagonal "a stroke past the box" (look item 5 asked "check it is
     designed"; the plot's header said it was); the lane removed it, the author asked why it was gone, PAE-BOX-2 put it
     back.
   - Where: the loop's brief rules; `_method/brief.md` › Items.
2. **The look drives the gestures, not only the render.** (L)
   - Proposed: an interactive surface's look runs each gesture (draw, move, resize, redraw over, clear, Escape, leave
     mid-drag) at the data's sizes, small and large.
   - Why: MODEL-ARCHIVE's strong review and the orchestrator's look passed the box; the author's first try found a small
     box collapsing on a drag and no room for a new one over a large box.
   - Where: the loop's look (amends slice-2's B4).
3. **A known performance regression blocks the next merge on its path.** (L, C)
   - Proposed: an open allocation or time regression in a TODO is fixed before a lane touching its path merges; the
     path's bench runs at that merge.
   - Why: the hover's +4.25 kB a step was in `packages/struct/TODO.md` at slice-2 (`d0b8b5481`); slice-3's hover and
     marks lanes merged over it; PAE-BOX's bench found it again.
   - Where: the loop's merge; the instance's Adaptations (the author: "perf and allocations gate merges").
4. **An extension's stub has a start allowance.** (D, L)
   - Proposed: an extension's eager stub costs at most 2 kB of the app's start; past it, the stub trims or the author
     raises the allowance, named in the raise's commit.
   - Why: the start's budget went 4,930,000 → 4,940,000 → 4,945,000 B in one slice (stubs' declarations, the glyph and
     its sanitiser, the marks' shaders), each raise after a trim, none planned.
   - Where: extensions.md › Lazy loading; the loop's merge (amends slice-2's B13).
5. **A new colour is checked against what is on screen with it.** (P, L)
   - Proposed: a lane adding a colour lists the palettes beside it (the themes the data loads with, legends, highlight,
     select) and keeps clear of them; a colour is a setting.
   - Why: the box's tones were pLDDT's "Low" yellow and "Very low" orange, on the models PAE exists for; the author
     asked for them configurable.
   - Where: the instance's Adaptations (ux-principles › colour); the loop's look.
6. **A merge's filter includes the guards that read the change.** (L)
   - Proposed: a merge's test filter adds the tests that scan sources across packages (graphics' `backend-neutral`, the
     workspace's checks) whenever a change touches what they scan.
   - Why: `backend-neutral.test.ts` was red on `struct-viewer` after CMDLANG, VIDEO and MODEL-ARCHIVE (their
     `plugin.extensions.load` matched its pattern); graphics was not in any merge's filter until PAE-BOX touched it.
   - Where: the loop's checks (amends slice-2's B10).
7. **An engine design asks its interactions up front.** (D, L)
   - Proposed: a brief for an engine change states what the change wins and loses against the channels beside it (hover,
     select, marks) and asks before building.
   - Why: the two tones took three rounds (one bit; the hover hiding the marks; two bits and a seam fix) because "what
     wins over what" was asked after the first build.
   - Where: the loop's "Engine changes need the author's word" line.
8. **A lane commits as it goes; the owner map is rewritten at each start and stop.** (L)
   - Proposed: a lane commits each finished item before its next, and `state.md`'s owners carry agent, worktree and
     last commit.
   - Why: two cold pickups; one lane's uncommitted work had to be recovered by a fresh agent.
   - Where: `_method/brief.md` › Rules; `_method/state.md` › Owners.

## C. The earlier fold-backs' rules, checked against this work

- B1 owners resumed while warm: held (PAE-BOX resumed for every follow-up; cold lanes got fresh agents).
- B2 layout in a browser: held (825 pages, 0 findings at each merge).
- B3 fidelity run: held (VIDEO's and Model Archive's v5 options each with a test).
- B4 the look walks the core tasks: amended by B2 (and each surface's gestures).
- B5 a look bug is a shared pattern's: held (`OverlayButton`, the icon glyph, the busy overlay's layer).
- B6 a rebuilt view keeps the old one's details: held (Model Archive's presets, hover line, metric picker).
- B7 defaults allow, options restrict: held (video's defaults and the tones as settings).
- B8 nothing left running: held (each look's server stopped).
- B9 proven in the composition: held (every lane's `compose.test.ts`; it caught the track drawn empty).
- B10 filters include consumers: amended by B6.
- B11 the look before the fix round: held (VIDEO, MODEL-ARCHIVE, PAE-BOX's looks joined their fix rounds).
- B12 green is exit 0: held (the load-sensitive WebGPU test reported by its exit code, rerun alone).
- B13 headroom kept: amended by B4 (trims came first; the raises still came).
- B14 a new test fails on its parent: held (every lane's red runs recorded).
- B15 mechanical checks before the review: held.
- B16 the review fresh, fast, aimed: held; strong where a lane touched the engine or designed commands.

## D. Not proposed

- A gate after each extension instead of one at the end: the gate's asks were all answered and built in the slice; a
  gate per lane would cost the author four sittings for the same finds.
- Moving Prism's PAE out before Struct\*'s: Prism is being removed (slice-6 with `packages/sequences`).
- The slices' order (slice-4 the queue, slice-5 the author's walk, slice-6 the rest): the author's, in the next plan.

## Self-check (§self-check), on the claim "these proposals make the loop truer to what was built"

1. **Assume it holds.** B2 and B5 move the gate's finds into the look; B1 and B7 save the rounds the box took; B3, B4
   and B6 make the merge catch what slipped through it.
2. **What it rests on, negated.** That the gate's finds were the loop's to catch, not only the author's eye (a person
   trying a gesture finds what an agent's script does not).
3. **The negated world.** The looks grow longer and still miss what a person tries first; the author's gate stays the
   real test of an interactive surface.
4. **Both held.** B2 names the gestures, so a look tries them; the author's walk (slice-5) stays the gate for what a
   script cannot judge. Carried as a standing tension: a look by script against a look by hand.

## Questions for the author left by this close

1. An extension row's body: in the inspector always, and a compact body under its row too (proposed)?
2. Assembly symmetry's preset (declared in the stub, or dropped) and its axes' node (under the structure's Other group,
   or a root Shapes row as now)?
3. The PAE glyph: kept as a 2×2 matrix with its diagonal, or redrawn as a heat map?

## Decided by the author

Decided by the author, 2026-11-29: merged: "Yes, as recommended"

Applied, one line each: B1 and B8 in `_method/brief.md` (Items, Rules) and B8 in `_method/state.md` › Owners; B3 and
B5 in the instance's Adaptations (`principles/README.md`); B4 in extensions.md › Lazy loading; B2, B6 and B7 in the
next loop; every rule in slice-4's `loop.md` (slice-2's B4, B10 and B13 amended there). The three questions above
answered with slice-4's Gate 0, as recommended: a compact body under an extension row; Assembly symmetry's preset in
its stub and its axes under the structure's Other group (both SCENE-FIX); the PAE glyph kept until slice-5.
</content>
</invoke>
