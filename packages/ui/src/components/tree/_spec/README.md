# Tree: the specification

`@molstar/ui/components/tree/tree` (`packages/ui/src/components/tree/`): a tree view over a flattened row list. Code
comments cite its sections (`tree §3`).

| File              | What                                                                   |
| ----------------- | ---------------------------------------------------------------------- |
| `tree.tsx`        | `Tree`, `TreeRowView`, `TreeProps`: the rows, the window, the fold     |
| `fold.ts`         | `foldOf`: whether a change of the rows is one node's fold (pure)       |
| `tree.module.css` | the rows' placing, the fold's clip, the chevron, picked and muted rows |

## 1. The tree

- **A flat list in, the host's state.** The host gives the shown rows, flattened by what is open (`flattenTree`), kept
  by key (`keepRows`), with a key, a level, whether a row opens and the open keys (`expanded`). The tree draws them; a
  toggle asks the host (`onToggle`), which sets `expanded` and the rows. Why: lazy children (a Loading row), Show all, a
  search's flat matches are the host's rows; the tree needs no node model of its own.
- **A row keeps its element while its key and value stay.** A row's open state is not in the row (it is `expanded`), so
  opening a node does not make its row anew: its chevron turns on the same element. **The focus survives a row made
  anew** for a new value under its key (Density turned on, a cell's state), and a row moved (into screen order, a fold's
  clip): it goes back on the same control, by its accessible name, else its place in the row. Why: a keyboard's eye
  press on Density dropped the focus to the page's body once its row was made again.
- **Virtualized** on `listWindow` (virtual-list): rows of one height, measured; each row placed by its own transform; no
  skeleton behind the rows. In the DOM in screen order (what a screen reader walks). It fills its part, or in a part
  that fits its content (shell §3.1) is as tall as its rows, shrinking to scroll, but at least five rows tall (Scene's
  tree: a short tree keeps its place, then hugs its rows). A step of padding below its last row, so the last row never
  sits on the divider under it.
- **A tree's keyboard and focus** are `TreeNavigation`'s (`dom/tree-keys.ts`): Up, Down, Home, End; Right and Left click
  the row's `[data-tree-toggle]`. Enter is `onActivate` (else `onPick`), Space `onShowHide` (the row's eye; else, or
  where it returns false, `onPick`); where Space is the eye, Enter is the keyboard's pick, as a click: it picks the row,
  Shift+Enter adds it, and it never opens it (opening, Scene's focus of the camera and the surroundings, stays the
  double-click's and the row's Focus action; the author, 2026-12-01: "pick only"). A right-click, Shift+F10 and the menu
  key `onMenu` (the same menu as the row's "…"). `onPick` gets the event: a host reads its modifiers (Scene's Focus
  group adds with Shift).

## 2. A row

- A `ViewRow` (styles §8.5), so a tree row and a list row match: `level` indents it (`--msui-tree-indent`), the icon
  slot, the label, a muted description, what trails (the eye, "…"). `aria-level`, `aria-expanded`, `aria-selected`,
  `aria-posinset`/`aria-setsize` (`place`).
- **One slot**: a row that opens shows its chevron there, a leaf its kind icon. The chevron is one `chevron-down` turned
  by the row's `aria-expanded` (−90° closed, 90° in RTL) at `--msui-motion-fast`, as `Expandable`'s; never swapped for
  another icon. It is the row's toggle: a press on it opens or closes without picking the row.
- `muted` dims a row (a hidden object), `busy` marks a line that is not an item (Loading…: no pick).

## 3. The fold

Opening or closing a node by hand (its chevron, Right, Left) plays the fold; everything else is instant.

- **What plays**: the change that follows a toggle (within `ToggleMs`) when it is that node's fold (`foldOf`: its rows
  shown or hidden as one block under it, the rest the same). A first render, a scroll, a filter, an expand-all, rows
  loaded later (a lazy node's Loading row replaced) are not folds of a pressed node: instant. Why: motion is for what
  the person did and watches (styles §7).
- **One block**: the block's rows, made before it starts (nothing stands in for a row), sit in one clip at the parent's
  bottom edge and move as one; the rows below move with it, the same distance, timing and easing. Opening, they come out
  from under the parent (`--msui-motion-base`, `--msui-ease`: enter); closing, they go back under it
  (`--msui-motion-fast`, `--msui-ease-in`: exit) and are removed only after. The list keeps its height until a closing
  ends (no scroll clamp mid-way).
- **Only what shows moves**: the distance is the block's height, or to the screen's end in whole rows when the block is
  taller; rows off screen at both ends are not made. A node not on screen plays nothing.
- **Toggled back mid-way** (the same node), the fold plays back from where it is and ends as the list now is; any other
  change, or a scroll, ends it at once in its final state and goes on from there. No half state.
- Under reduced motion (the durations 0) or without Web Animations, nothing plays.

## 4. A row that may have nothing (lazily checked)

A row whose content comes from a check (a service's answer, a lazily loaded part) follows one rule, whatever the view.

- **What can be known cheaply is never offered.** A row whose applicability follows from what is already at hand (the
  entry's source and kind: a Model Archive entry has no RCSB symmetry) is not in the tree at all; its `when` reads only
  that. Why: a row offered and then taken away is a promise broken.
- **A runtime answer never removes the row.** What only running tells (the service lists nothing, a read is refused, the
  loaded part finds the structure not covered) leaves the row where it was, `muted`, its reason its description ("Not
  available: RCSB PDB has no symmetry for this entry"), its actions (Open, the eye) disabled with the same reason as
  their tip, its body replaced by the reason, and the status line says it once. Why: a row that vanishes under the
  person's hand says nothing; a muted one says what happened and where.
- **It can be dismissed**: its ⋯ › Hide takes the row out of the view; a later load asks again (the dismissal goes with
  the structure it was for).
- Two consumers, so far: assembly symmetry and the PAE (the viewer's `SceneOtherRowPart.unavailable`).
