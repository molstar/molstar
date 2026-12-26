# Findings: slice-10

## Lanes and gates

| Lane or gate | Merged | Items | Failures | Polish | Left |
|---|---|---|---|---|---|

## Open items

The audits' findings are not repeated here: [audit/scene.md](audit/scene.md), [async.md](audit/async.md), [interact.md](audit/interact.md), [walk.md](audit/walk.md),
each with its cause. The author's words, 2026-12-24:

- **failure**: "when selecting a "component" node, the inspect panel is empty". Done when: ACTIONS' test over every kind.
- **failure**: the density channel: "why can't i edit that particular node in the tree and have to go to the parent". Done when: MARKS.
- **failure**: "the "membrane" loads when open is another weird interaction as i have to click it twice". The second click unpicks the row
  (seen). Done when: SWITCHES, one press.
- **polish**: "some of the UI is ugly. like the "stream density"". Done when: LOOKS, at the last gate.
- **polish**: "the right click menu has "select all" and "clear selection" even in the "interaction mode"". Done when: MENUS.
- **failure, another package's**: Molecular and Coarse Surface presets draw false triangles on WebGPU (WALK-1; seen twice, one
  machine); `@molstar/graphics`'. Done when: an image test over several units on WebGPU, the backends alike.

## Questions for the next gate

The plan's, Gate 0.

## What ui's ACTIVITY and EDITS leave Struct\* to do (2026-12-24)

For SWITCHES and WAITING, once slice-11's SHELL-FIRST is in. The lane's list, not checked line by line.

- Eyes to `Transactions.action`: the viewer's `views/scene/` (`scene-view.tsx`, `scene-inspector-view.tsx`, `scene-eye.tsx`, `scene-other-rows.tsx`,
  `scene-tree.ts`) and `views/state-tree/` (`state-tree-page.tsx`, `state-tree-model.ts`).
- A view's own click to an action (`Pending.action`): `state-tree-page.tsx`, `animation-view.tsx`, `home-view.tsx`; the extensions' `kinemage/panel-view.tsx`,
  `zenodo/section.tsx`, `sb-ncbr/section.tsx`, `model-archive/pane.tsx`.
- `signal` passed on by each `send`. Plugin: `models/scene.ts`, `features/{move/index,clipping/settings,canvas/model,volume/density,look/layers}.ts`. Viewer:
  `views/edit-through.ts`, `settings/settings-model.ts`, `scene/{scene-source.ts,scene-view.tsx}`, `particles/particle-inspector.ts`,
  `volume/volume-inspector.ts`, `selection/{measure-model,clipping-model}.ts`. Extension: `anvil/src/struct/viewer.ts`.
- A removed row dimmed at once: the key `cell:<ref>/removed`.
- Loaders to `LazyPart`/`lazyContent`: `views/scene/{scene-density-view.tsx,scene-inspector-view.tsx,scene-density.ts}`, `particles/{scene-particles.ts,particle-section.tsx}`,
  `selection/selection-view.tsx`, `sequence/{group-inspector.tsx,sequence-band.ts}`, `story/story-card-view.tsx`, `help/help-tab.ts`, `trajectory/frames-bar.tsx`.
- `ContentState` for density, symmetry, PAE, the membrane, the unit cell.

## From WORDS, ACTIONS and MARKS (2026-12-24)

- **polish**: a bar's short word ("Add" for Add representation) has no tip: ui's `OwnAction` takes none. Done when: an action
  has a short word and a whole name, or the author keeps "Add".
- **polish**: a representation colored by a theme shows no mark in the tree. Done when: the structure representations' color
  mark.
- **watch**: the focus's settings said "could not load" once in the dev app, then loaded on the next run; a rebuild between
  (its chunks renamed) is the likely cause, not checked, nor Retry pressed. Done when: a deploy under an open page is tried.
