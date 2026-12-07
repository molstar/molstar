# Lane DRAG: every move of a view as one drag onto a target

**Model**: strong (the docking design's drawn core). **Base**: `ui/scaffold` at the orchestrator's head (`git reset
--hard ui/scaffold` first; `git log --oneline -1` shows GATE 1's commit or later; stop otherwise). Branch `ui/drag`.
Beside you: FOLDS (`ui/folds`), which owns the frame's header markup, the rail's markup and folds. You own the new
modules `dock-targets.ts` and `dock-drag.tsx` (and any `dock-*` module you add), the drag's overlay and its CSS, and
one delegated pointer listener added to the shell's view (`shell-view.tsx`'s `Desktop`, or a module it mounts). You
read the frame through its data attributes (`data-group`, `data-node`, `data-pane`, `data-window`, `data-rail-button`,
`data-msui-view`, tabs' roles) and never edit the header's or the rail's markup; if you need an attribute that is not
there, report it (the orchestrator adds it after both merge) and find the element another way meanwhile.

**Why**: slice-1, Stage 3. The layout's one checked move (`DockTarget`, `move`, `moveGroup` with `{ by: 'person' }`,
`layoutStep()`) is built (LAYOUT); this lane gives the person the drag, played and agreed at gate 0b (the authors:
"we need to be better about indicating where you can dock"; "it's not very apparent you can dock something to the
rail on right"; of a window: "when you start dragging it, it will try to dock immediately").

**Read first**: `.scaffolds/ui/design/docking.md` L1 (locks, whose moves), L3 (all: zones, the compass, the
content's compass without its band guides, edge guides, tab strips, the rail's slot, nowhere, the hit test, refused
targets), L4 (all), Defaults, Consequences (parts, edge cases, performance); `execution/slice-1/gate-1.md`;
`packages/ui/src/shell/_spec/README.md` §2, §2.1, §3.1–3.4, §4; `packages/ui/src/dom/_spec/README.md` §5 (`drag`, the
frame lane) and `dom/long-press`. The docking mock is the behaviour to match, never imported:
`packages/ui/src/_stories/design/mocks/docking/` (`zones.ts`: zones, pictograms, labels, `hitZone`; `docking.ts`: the
drag, `WindowDrag`, the refused pill; `_test/docking.test.tsx`: every case).

**Items**, a commit at each; each new test shown failing on the parent:

1. **The targets** (`dock-targets.ts`, pure): `dockTargets(layout, ref, boxes, rules): DockZone[]`, `DockZone {
   target, guide?, hit, preview, label, refused?: reason }` from the layout and one box per group, pane, tab strip, the
   rail and the shell, read once at the drag's start: each group's compass (four splits and the join), the content's
   compass (four `region` splits and Window; no band guides: slice-2), the three edge guides (the right one inside the
   rail), tab carets, the rail's slot under its last view button and carets between its view buttons, refused zones
   with their reason (`cannotMove`, `standsAlone`, a group under `MinGroupSize`: no split). Labels in `ShellLabels`
   ("Split right of Notes", "Above Notes", "Below Notes", "New column at the left", "Join Outline", "Into the rail, at
   the end", "Window"; a group "Files and 2 more"). `hitZone(zones, x, y, guidesOnly?)`: a guide first, then an edge
   band (it wins over the group under it), a tab strip, the innermost group's edge, its centre; allocation-free.
   Proof: `shell/_test/dock-targets.test.ts` (the mock's zone cases ported: each kind, labels, the hit order, refusals,
   the rail's slot, `guidesOnly`).
2. **The drag** (`dock-drag.tsx`): from a tab, a docked view's header, a rail button, a group header's empty part
   (the group: `moveGroup`), after `DragSlopPx` (4) by pointer events in the frame lane, a long press on touch; only
   for a view `mayMove` allows, never under `locked` (a press stays a click). From the start: every group and the
   content outlined (1 px dashed, ink 40 %), the edge guides and the rail's slot shown; over a group or the content,
   its compass; the hit guide in the accent, the preview (the accent at 16 %, a 2 px edge, the group's radius) and its
   label pill, moving in `--msui-motion-fast` (none under reduced motion); a ghost of the tab at the pointer; refused
   guides greyed, `cursor: no-drop`, their reason in a pill, no preview. Nothing in the layout moves before the drop.
   Drop: `move(ref, target, { by: 'person' })` (one undo step), the view active and focused, the status says where
   (`ShellLabels.moved`); outside every zone a window at the pointer (`ShellOptions.dropOutside: 'float' | 'cancel'`,
   default `float`); Escape, the other button or leaving the window cancels. Proof: `shell/_test/dock-drag.test.tsx`
   (the mock's drag cases ported: a tab into a group, onto each edge, the rail's slot, beside the content, a window
   from the centre and from outside, a group, cancel, locked and a fixed view start nothing, a refused drop moves
   nothing, touch's long press).
3. **A window's header drag** (L4): the window follows the pointer (the press's offset kept), across groups and
   edges, the guides shown; only a drop on a guide docks it (its preview while on it); a drop elsewhere leaves it
   there; Escape puts it back; one `layoutStep()` for the whole gesture. Proof: tests (crossing a group and the bottom
   band docks nothing; a guide docks; undo puts it back in one step; Escape).
4. **Folded parts** (L4): over a folded edge or a folded header for `DockHoverMs` (500), it unfolds so its groups take
   drops, and folds again if the drag leaves without dropping. With FOLDS beside you, drive it through the model's
   `unfold`/`fold` if FOLDS has merged, else `collapse`; a test with fake timers. Proof: the test.
5. **The performance representative**: `shell/_test/dock-drag.quick.ts` (the package's `test:perf` tier, the
   shared harness): a drag's frame (hit test and the overlay's one transform write) 0 B warm. Proof: `pnpm -C
   packages/ui test:perf` output for it.
6. **The spec and the stories**: the shell `_spec` §2.1 (drop "Not yet: dragging a view onto a pane's edge"), §3.1
   (what drags), §3.4 (a window's header), a new section for the drag (targets, the hit order, what shows, drop,
   cancel, touch), §6 labels, §7 `dropOutside`; stories `DragTab`, `DragGroup`, `DragWindow`, `DragRefused` under the
   shell's `_stories/`. Proof: the diff; the stories typecheck.
7. **The look**: the stories and the struct-viewer app (an extension's panel, the only movable one there) at 1440 and
   800, light and dark, with a real pointer in the browser pane (your own tab), and touch in its device mode: every
   target kind, a window's drag, a refused guide. Screenshots under your scratch space; name what you saw.

**How**:
- **pointer events, never HTML5 drag and drop** (a file drop, shell §3.6, never confused with it).
- **allocation-free in the frame**: boxes read once at the start; zones built once; the overlay's elements made once
  and moved by transform; the layout written once, at the drop.
- **no app word in `packages/ui`**; labels through `ShellLabels`.
- **`shell-view.tsx` and `shell-model.ts` stay under 800**: your code in its own modules.
- **headers** on new and modified files (year range 2026, `@author David Sehnal <david.sehnal@gmail.com>`).

**Where**: a worktree on `ui/drag` (`.claude/worktrees/ui-drag`). Touches `packages/ui/src/shell/` (new modules, one
listener's mount, labels, options), its CSS module for the overlay, tests, stories, `_spec`; `packages/ui/src/dom/`
only to reuse. Out of scope: the frame's header and the rail's markup (FOLDS), Move to and the resets (MOVE-TO), band
guides (slice-2), the mocks. Hot files never staged: `pnpm-lock.yaml`, every `package.json`,
`scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Write only in your worktree and your own
temporary space. Never touch the network.

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
pnpm -C packages/ui test:perf
```

**Commit as you go**: each item committed before the next (`git commit -- <paths>`), messages `@molstar/ui shell: …`,
ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 600 words): commits; each item with its proof and how its test failed on the parent; each check with
its exit code and test count; the perf number; the look; attributes you needed from the frame; the API added; drift;
the changelog text.
