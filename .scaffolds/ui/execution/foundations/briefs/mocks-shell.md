# Lane MOCKS-SHELL: the main area over or beside the parts, folds, the toolbar line, placements, homes, slots

**Model**: strong. Shared rules: [README](README.md). Beside you: MOCKS-DOCKING (its folder is `mocks/docking/`; take
nothing from it), MOCKS-SELECTION, MOCKS-KEYS.

**Why**: gate 0b plays the shell draft before it is agreed.

**Read first**: [design/shell.md](../../../design/shell.md) (D1–D8; D9 has no mock); `packages/ui/src/shell/_spec/README.md`
§1–§3; `packages/ui/src/stage/_spec/README.md` §2, §3.2, §3.3; the shell's and the stage's stories. Compose the real
`ShellModel`, `ShellView`, `Stage` and `StageModel` where they do the job; fake in the mock what the draft adds (the
`over` layout, `free`, folds' kinds, the line, placements, the left and bottom homes).

**Items**, a commit at each (folder `mocks/shell/`):

1. **Docking**: one layout, a switch `beside` | `over`; in `over` the stand-in canvas keeps its size as parts open and
   fold, the free rectangle drawn as an outline, a marker at its centre sliding there (200 ms, none under reduced
   motion); a press on the canvas focuses it (a ring and a line "keys reach the canvas"). Proof: story, twin (the
   canvas's size unchanged across a fold in `over`).
2. **Folds**: fold a column by hand (to its 28 px edge with icons and a badge), a lower group and the bottom group (to
   their header); a "content gone / back" toggle rests and wakes a part (a hand fold stays folded at wake); Reveal
   from a button unfolds either; Remove from layout in the view's menu, Put back from the rail's menu. Proof: story,
   twin (rest, wake, hand fold kept, reveal).
3. **ToolbarLine**: a width slider over the stage: `full`, `view-menu` below 800, `one-menu` at compact; the options
   segment's fields going under ⋯ first; the chip ("Editing · Done") never cut; the line following the free
   rectangle as the left column folds. Proof: story, twin (the three fits).
4. **Placements**: a stand-in "Chart" view placed replace, beside on each side, over (the content dimmed), off; a
   second over ends the first; Escape removes over; a refused placement greys its menu row with its reason; the
   motion (cut, fade, slide). Proof: story, twin.
5. **Homes**: views at the left, the right and the bottom; a button registers a view late at the left and one at the
   bottom while the bottom group is folded: it joins folded, its tab with a badge. Proof: story, twin.
6. **Slots**: the stage's slots filled with long words at a narrow width, each cut on one line with its whole text on
   hover, in the draft's order of yielding; a corner stack with five parts, two shown, "3 more" and "Fewer". Proof:
   story, twin (the corner stack).

**Stop when**: as the README says.
