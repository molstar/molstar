# Lane MOCKS-SHELL-2: folds that cost the main area least, from the authors' play

**Model**: strong. Shared rules: [README](README.md). Beside you: MOCKS-DOCKING-2 (`mocks/docking/`) and
MOCKS-SELECTION-2 (`mocks/selection/`); take nothing from them.

**Why**: the authors played `Design/Mocks/Shell` at gate 0b (2026-12-05): "the "fold right" composes very weirdly" (a
28 px strip beside the rail repeating its buttons), and "for the bottom fold .. should this collapse into a single icon
instead? basically i would like the "canvas" to be the "centerpiece" of the app". The draft now says what a folded
group draws ([design/shell.md](../../../design/shell.md) D2, "What a folded group draws", D5, Defaults, Configuration's
`bottomFold`).

**Read first**: D2 and D5 of the draft, its Defaults; the first round's code in `mocks/shell/` (change it in place:
`frame.tsx` and every story that folds).

**Items**, a commit at each (folder `mocks/shell/`):

1. **The right column into the rail**: folding the right column leaves only the rail (its buttons the column's views,
   badges on them); no second strip anywhere, in every story. Proof: twin case `right fold adds no strip` (one
   vertical button column at the right, the main area's width grown by the column's).
2. **The bottom to one button**: folding the bottom group removes its band (the main area at full height) and leaves
   one 24 px button: the group's icon, the sum of its views' badges, their titles in the tip; a press unfolds it on
   the view shown last. A switch in the Docking, Folds and Homes stories picks `bottomFold`: `rail` (a button in the
   rail's foot section, a hairline above it) or `handle` (a small tab at the main area's bottom edge at the group's
   start, in the stage's ink). Proof: twin cases for both (no band, the button's badge sum, unfold on the last view).
3. **The left fold and lower groups unchanged** (the left to its 28 px edge; a lower group to its header in its
   column). Proof: the first round's twin cases still pass.
4. **The header's order** (D2, "The header's order"): title, actions, ⋯, then the fold button last; ⋯'s menu holds
   Fold, Move…, Float, Remove from layout, Reset layout. Proof: twin case reading the header's controls in order; the
   menu's rows.
5. **Look**: Docking, Folds and Homes at 1440 × 900 and 800 × 600, light and dark, real pointer; screenshots of
   right folded, bottom folded with `rail`, and with `handle` in the report.

**Stop when**: as the README says.
