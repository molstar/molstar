# Lane MOCKS-DOCKING-2: the docking mock's second round, from the authors' play

**Model**: strong. Shared rules: [README](README.md). Nothing beside you.

**Why**: the authors played `Design/Mocks/Docking` at gate 0b (2026-12-05) and found five things the draft left
loose; the draft now says each ([design/docking.md](../../../design/docking.md) L2, L3, L4, Defaults;
[../gate-0b.md](../gate-0b.md), "Played by the authors"). This round makes the mock play the corrected draft.

**Read first**: the docking draft (all of it again: L2's two new bullets, L3 and L4 are rewritten); the first round's
code in `packages/ui/src/_stories/design/mocks/docking/` (you change it in place); gate-0b's "Played by the authors".

**Items**, a commit at each (folder `mocks/docking/`):

1. **No "over" drop**: the content's centre is a **Window** target (a window at the pointer, movable and dockable back
   by its header like any window); the faked over-the-content panel is removed. Proof: twin case `content centre
   floats a window` (and the window then docks back onto a group's guide).
2. **One close rule**: a view moved anywhere (a group, the left, right or bottom edge, beside the content, a window)
   has that place as its home; ✕ hides it there; Put back (the rail's menu, and a "Put back" row in the story's
   toolbar) returns it there. Proof: twin cases, one per place: close then put back lands in the same place.
3. **The docking guides**: from the drag's start, faint dashed outlines on every group and the content and the three
   edge guides; over a group or the content its compass of five 32 px guides with pictograms of the result (draw them
   as small SVGs: a frame with the landing part filled); the hit guide in the accent; the preview with a 2 px accent
   edge and its label pill ("Split right of Notes", "New column at the left", "Join Outline", "Window"); refused
   targets greyed with `cursor: no-drop`. Direct zones stay as the fast path. Proof: the stories; twin cases (a drop
   on each guide kind, a refused guide gives no preview).
4. **The hit order**: guide, then an edge band (32 px; within it, it wins over the group under it), then a tab strip,
   then a group's edge, then its centre. Proof: twin case `bottom band wins over the group's bottom edge`.
5. **The hairline**: every docked part draws its hairline on its side toward the main area (a left column on its
   right). Proof: the story, a twin case reading the border side.
6. **Look**: every story at a 1440 × 900 window and at 800 × 600, light and dark, driven with a real pointer; a
   screenshot of the compass mid-drag and of the edge guides in the report's "what to look at".

**Stop when**: as the README says.
