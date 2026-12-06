# Plan: slice-2

The loop is [loop.md](loop.md); the items are [checklist.md](checklist.md).

Work id `slice-2`. The main area and the stage: what lies over or beside the content, built from the rest of the
agreed [shell](../../design/shell.md) design (D1 the main area beside or under the parts and the free rectangle, D3 the
toolbar line, D4 placements, D6 the chrome slots and corner stacks, D8 sections with a count, D9 the keeper and its
kin, D10 bands). Struct\*'s viewer moves onto the shared parts where it keeps its own copy today (its bands, its
layout's keeping, its `top` home), its look unchanged except where a design says. The carried items of slice-1's
`fixes.md` land here. At the close, the shell and bands mocks are deleted (the built parts play every story they had),
and an app can put its content under its parts, place a view beside, over or along an edge of it, and keep its layout
with one call.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `foundations` | the designs agreed | the scaffold, the sources, five designs, their mocks, the slicing (closed 2026-12-05) |
| `slice-1` | the layout | the split, the bugs, edge containers, chosen views and locks, folds, the drag, Move to, undo, resets (closed 2026-12-06) |
| `slice-2` | the main area and the stage | `over` and the free rectangle, placements, bands, the toolbar line, chrome slots and corner stacks, the keeper; Struct\* on the shared parts |
| `slice-3` | menus, selection, keys | context menus by kind, the selection grammar and its drawing, the selection bar, find, the pick path, contexts, the ladder |
| `slice-4` | components | C1–C14 |

## The designs

| Design | Lanes |
|---|---|
| [shell](../../design/shell.md) (D1, D3, D4, D6, D8, D9, D10) | MAIN, KEEPER, PLACEMENTS, CHROME, BANDS, STRUCT |
| [docking](../../design/docking.md) (the band's target, L2's `over`) | BANDS |

## How this work runs

- The method's loop with slice-1's fold-back applied (`_method/`): every behaviour lane reviewed by a second agent
  before its merge, a short lane read by the orchestrator (B1); budgets from the design (B2); `tsc -b --force` once at a
  lane's start (B3); a lane merges the branch it needs (B4); the export check in the lane (B5); a story's controls
  tested through the real keymap (B6).
- `@molstar/ui`, Struct\* and Seq\* were never released: an API follows its design, no break recorded, no shim.
- The specs move with the code: each lane writes the sections the design's `## In the specs` names (shell › 2, 2.1,
  stage › 2, 3.2); `shell` leaves `designs-in-specs.json`'s pending list when its last lane merges.
- Invariant from the app layer: no Struct\* word, default or mode in `packages/ui`.

## Done when

- `ShellOptions.docking` (`beside` default, `over`), `focusOnPress`; `free`, `freeInsets` and `contentRect` computed
  in the model, headless, changing once per layout write that moves an edge; the ground and the pointer rule in `over`.
- `place(ref, placement, side?)` for `replace`, `beside`, `over`, `off` and `band`, refusals with the app's reason,
  `view.place` greying a refused row; Escape removes `over`; the motion by styles › 7.1; `PaneLinks`, `placementItem`,
  `paneToggle`; the view menu's `stage-*` rows folded into Move to.
- Bands at every edge, `over` or `push`, stacked, fitted up to `maxShare`, little chrome, folded into a corner stack
  taking no room, `relayHover`, the compass's outer guide a band; the region's `top` home and `TopMode` gone.
- `ToolbarLine` with its segments and three fits, idle hide; the slots each one line yielding by cutting, offset by
  `contentRect`; `CornerStack` with "N more" and "Fewer".
- `keepLayout`, kept window places and `freeCorner`, a conditional view giving way, `lazyView`, `ordered` and
  `overridden`; `ShellSection.count` and `SectionList`'s empty line.
- Struct\*'s viewer on `keepLayout` (its port the plugin's `layout` preference store, never a session or a snapshot), the shared bands (its own `bands.ts` gone), the ordered contributions where it
  orders its own; its look unchanged except where a design says; its apps and Seq\* green.
- slice-1's carried items: Layouts › marks the current layout; a window's keyboard move has its step and hint; narrow
  widths keep the content its least and no tab cut against ✕; the stage's ink and the preview's wash in dark.
- The shell and bands mock folders deleted; every story they had played on the built parts in Storybook.
- The checks pass: the repository's and the instance's (`../../AGENTS.md`); the measurements below.

## Gate 0

1. **The lanes and their order** as below (MAIN and KEEPER together; GATE 1; PLACEMENTS and CHROME together; BANDS
   after PLACEMENTS; STRUCT; CARRIED beside STRUCT). **Recommended**: yes.
2. **Struct\*'s moves**: onto `keepLayout`, the shared bands (its sequence track a band at the top, `over`) and
   `ordered` where it orders contributions; it stays `beside` with its corner toolbar (shell, Tensions: its look is
   its authors'). **Recommended**: yes; `over` and the line played on it at GATE 2 only as a story.
3. **The region's `top` home and `TopMode`** removed for bands, with no shim (nothing released). **Recommended**: yes.
4. **The size budget** (B2): the stage and shell views measured at the first drawing lane's merge (PLACEMENTS or
   CHROME) and the bound set there, about 10 % over; the drag chunk stays out of the first load. **Recommended**: yes.
5. **The default docking** stays `beside`; whether it moves to `over` is asked at GATE 2 after the stories play it.
   **Recommended**: yes.
6. **Lanes at once**: three where they do not overlap, never two in one file. **Recommended**: yes.

## Testing strategy

- Every behaviour a story under the shell's or the stage's `_stories/` and a jsdom test driving its gesture; a story's
  controls through the real keymap (B6).
- The free rectangle, placements, band stacking and the fits headless and pure (boxes in, rectangles out); the
  keeper with fake timers and a port.
- The mocks' twins are the first tests of the built parts: each twin case of `mocks/shell/` and `mocks/bands/` has its
  built equivalent before its mock is deleted.
- Performance: the free rectangle unchanged by an unrelated drag frame (0 B warm, beside `dock-drag.quick.ts`); the
  toolbar line measured once a write, not per frame.
- Struct\*'s tests (its layout sweep and look tests) and Seq\*'s at every merge.

## Stages and lanes

### Stage 1: the model

- **MAIN** (`briefs/main.md`, strong): D1 in the model and the view: `docking`, `free`, `freeInsets`, `contentRect`,
  `focusOnPress`, the ground, `over`'s pointer rule; a `Docking` story `beside` and `over` with the free rectangle
  drawn.
- **KEEPER** (`briefs/keeper.md`, fast): D9 and D8: `keep.ts`, `places` and `freeCorner`, a group's short history,
  `lazyView`, `contributions.ts` (`@molstar/core` checked first), `ShellSection.count`. Beside MAIN: its own files.
- **GATE 1** after both: the model's API read against D1, D9 (a short sheet).

### Stage 2: what is drawn

- **PLACEMENTS** (`briefs/placements.md`, strong): D4: `place`, refusals, `view.place`, the `over` home and Escape,
  motion, `PaneLinks`, `placementItem`, `paneToggle`; the `stage-*` rows into Move to.
- **CHROME** (`briefs/chrome.md`, strong): D3 and D6: `ToolbarLine` and its fits, idle hide, the slots by line and
  `insets` on four edges, `CornerStack`, `relayHover`. Owns `stage/`; beside PLACEMENTS (the shell's files).
- **BANDS** (`briefs/bands.md`, strong, after PLACEMENTS, merging CHROME's branch if unmerged): D10: the `band`
  placement, `over` and `push`, stacking, the fit, its chrome and menu, folded into the corner stack, the band's
  `DockTarget` and Move to rows; `top` and `TopMode` removed; the bands mock deleted.

### Stage 3: the apps

- **STRUCT** (`briefs/struct.md`, strong): Struct\*'s viewer onto `keepLayout`, the shared bands, `ordered`; its own
  copies deleted; its look tests green, a diff explained by a design or asked.
- **CARRIED** (`briefs/carried.md`, fast, beside STRUCT): slice-1's carried items in `fixes.md`; the shell mock
  deleted after its twins are ported.

### Last stage: use, measure, finalize

- **GATE 2** (the look): the built stories and Struct\*'s viewer, 1440 and 800, light and dark, pointer and touch;
  question 5 (the default docking).
- **FIXES** after GATE 2; **the novice pass**; **the measurements**; **FINALIZE** (the loop's).

## Measurements

| What | Path and test | Budget | Stage |
|---|---|---|---|
| the shell view, loaded first | `pnpm -C packages/ui size` | 264 kB (240.2 at PLACEMENTS' merge + 10 %, B2); the stage view 225 kB (204.7 at CHROME's + 10 %) | 2 |
| a drag's frame | `dock-drag.quick.ts` (`test:perf`) | 0 B warm | each lane that touches the drag |
| the free rectangle on an unrelated frame | a `*.quick.ts` beside the drag's | 0 B warm on a frame that writes no layout; on a splitter frame (a layout write, about 4.6 kB) the free rectangle adds ≤ 0.2 kB (GATE 1) | 1 |
| the quick lane | `pnpm test:unit packages/ui` | grown only by the new tests' share; no test over a second | each merge |

## Order and parallelism

MAIN and KEEPER together (the model's region and view against new modules). PLACEMENTS and CHROME together (the
shell's region against `stage/`). BANDS after PLACEMENTS (it extends the placement list), merging CHROME's branch for
the corner stack. STRUCT after BANDS; CARRIED beside it (the shell's frame, Layouts, windows; not Struct\*'s files).

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, every `package.json`, `scripts/workspace/inventory.json`, `.v6/changelogs/`,
`.scaffolds/ui/_checks/`, this work folder.

## Known risks

- `shell-model.ts` is at about 797 lines: D1's state and D4's `place` go in modules of their own, the model one
  delegation each.
- Struct\*'s look tests see every stage change; its sequence track moving to a shared band may move pixels: asked, not
  silenced.
- `over` changes what the canvas's box is: Struct\*'s camera follows `free` only if its authors ask (Tensions).

## Out of scope

Menus by kind, selection, keys (slice-3); components (slice-4); pop-out browser windows; layouts a person saves;
Seq\*'s layout; Struct\* moved to `over` or the line (its authors').

## Briefs to write

MAIN and KEEPER after Gate 0; PLACEMENTS and CHROME after GATE 1; BANDS after PLACEMENTS' merge; STRUCT and CARRIED
after BANDS'; FIXES after GATE 2.

Re-planned 2026-12-06: Gate 0 agreed, its six questions as recommended (the authors: "Yes, as recommended").
