# Lane FLOAT: one floating part, one floating card

**Size**: core. **Base**: the head the orchestrator gives (ACTION merged), on `upstream/float`, in a worktree of its own.

**Goal**: everything that floats is placed, followed and closed by one rule, and nothing is left behind when its anchor goes.

**Read first**: `independent.md`, "One floating part, one floating card"; `reports/ui-b` needs 14 to 16 and decision 4; `ui-a`
decision 5; `ui-d` 1.3 (menus with no root).

**Items**, a commit each, red test first:

1. **`Floating`**: tied to its anchor (read again when it moves, ended with it or its root), root found from the anchor, a greatest
   width, room from the edges, right in a shadow root and at the page's zoom. No layout read a frame while nothing moves.
2. **Its users**: context menu and flyouts, tip, popover, select, a toolbar's menu, the anchored command menu, `openMenuBelow` and
   its kin. The five placers go. A "…" button is marked while its menu is open.
3. **A greyed row's reason** wraps on the row.
4. **`FloatingCard`**: title, fold, close, a scrolling body; in a corner or over the content; Escape by the ladder; a window is
   one that is dragged. `StageCard`, `overFrame`, `overSize` go.

**Files**: `packages/ui/core/src/components/`, `stage/`, `shell/` (windows, layers), Struct\*'s uses. Not: how text is cut (TEXT).
**Checks**: touched tests; `check edit` for ui and struct; by script in Chrome: an anchor that moves, scrolls away or is removed,
each corner of the page, 200 % zoom, keyboard and focus's return; opening time against the base; pictures of every menu.
**Rules**: the loop, Always. **Report**, under 350 words: the contract, each user moved, times, every picture that differs, the
changelog text.
