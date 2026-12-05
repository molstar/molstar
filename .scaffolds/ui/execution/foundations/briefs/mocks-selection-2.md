# Lane MOCKS-SELECTION-2: a selection drawn as the picked row's fill, from the authors' play

**Model**: fast (a closed list). Shared rules: [README](README.md). Beside you: MOCKS-DOCKING-2 (`mocks/docking/`;
take nothing from it).

**Why**: the authors played `Design/Mocks/Selection` at gate 0b (2026-12-05): "the UI for the selection isn't really
very nice .. e.g. with how the "borders compose"". Each selected row drew its own box, so boxes doubled where members
met and fought the parent's accent edge. The draft now says how a selection is drawn
([design/menus-and-selection.md](../../../design/menus-and-selection.md) M2, "How a selection is drawn", and Defaults);
the package already has the one-row rule (`packages/ui/src/styles/_spec/README.md` §8.5, "A row that is an item").

**Read first**: M2 and Defaults of the draft; styles §8.5 (the picked row); `packages/ui/src/components/tree/tree.module.css`
(the selected fill `--msui-control-active`, the hover step); the first round's code in `mocks/selection/` (change it
in place).

**Items**, a commit at each (folder `mocks/selection/`):

1. **Members**: every member row in the tree and the list takes the selected fill only (no box, no border, no accent
   edge); contiguous members are one block (no gap, no inner line). Proof: twin case reading a member row's computed
   border (none) and background (the fill), two adjacent members with no gap.
2. **Lit rows**: a row lit from the canvas's hover or as an item of a selected folder takes the hover step's fill,
   never an edge. Proof: twin case.
3. **Focus**: the focus ring on the focused row only, inset, from the keyboard (`:focus-visible`); the anchor unmarked.
   Proof: twin case.
4. **The rest of the mock** (the selection bar, the context menu's rows, find's rows) follows the same rule wherever a
   row is picked or lit. Proof: the stories.
5. **Look**: the Grammar and ContextMenu stories at 1440 × 900 and 800 × 600, light and dark, with real pointer and
   keys: a range of five, a toggle making a gap, a selected folder with its items; a screenshot of each in the report.

**Stop when**: as the README says.
