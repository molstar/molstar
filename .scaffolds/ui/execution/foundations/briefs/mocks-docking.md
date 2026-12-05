# Lane MOCKS-DOCKING: the layout's drag-to-dock, played

**Model**: strong (the gesture is the design's core). Shared rules: [README](README.md). Beside you: MOCKS-SHELL,
MOCKS-SELECTION, MOCKS-KEYS (other folders).

**Why**: gate 0b plays the docking draft before it is agreed (the authors asked for a generic draggable docking,
2026-12-05).

**Read first**: [design/docking.md](../../../design/docking.md) (all of it; the targets L3, the drag L4, the move mode
L5); `packages/ui/src/shell/_spec/README.md` §2, §2.1, §3.1–3.4; the shell's stories (`shell/_stories/`) for how a
`ShellModel` and `ShellView` are composed. The mock drives the real `ShellModel`'s `move` where its targets exist
(`group`, `edge`, `float`) and fakes the rest (`region`, `over`, the edge containers) in the mock's own overlay.

**Items**, a commit at each (folder `mocks/docking/`):

1. **DragTab**: four views in two groups and the main area; drag a tab (4 px slop) and see the five-zone cross over the
   group under the pointer, the shell's edge bands, the tab strip's caret, the preview rectangle; drop on each kind;
   outside floats a window; Escape cancels mid-drag; nothing in the layout moves before the drop. Proof: the story,
   its twin's `drag-tab` cases (one per zone kind, cancel).
2. **DragGroup**: drag a group by its header's empty part; all its views move, the active one kept. Proof: story, twin.
3. **Region**: drop beside the content on each side and over it; a view marked as never entering the region is offered
   no region zone. Proof: story, twin.
4. **MoveMode**: Move… from a tab's menu (Shift+F10); the arrows and Tab walk the zones with the preview, a live line
   names each ("Beside Notes, on its right"), Enter drops, Escape cancels. Proof: story, twin.
5. **Locked and Undo**: a toggle locks the layout (no drag, no layout rows); after any drop, Undo (a button and
   mod+alt+Z in the story) puts the layout back. Proof: story, twin.
6. **Touch**: a long press starts the drag (the story's note says to try it with the device toolbar). Proof: story.

**Stop when**: as the README says.
