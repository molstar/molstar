# Lane FIELDS: one form row, one drag for every field

**Size**: core. **Base**: the head the orchestrator gives (LAYERS merged), on `upstream/fields`, in a worktree of its own.

**Goal**: a drag on any field is one undo step and can be taken back; a row is one part an app need not wrap.

**Read first**: `independent.md`, "One drag for every field"; `reports/ui-c` section 1, 3 and decisions 3 and 4; the params
spec's section 2; `scene-inspector-view.tsx` of Struct\* (the press-catching that goes).

**Items**, a commit each, red test first:

1. **Rows**: `Row` in its own file with a test handle (`data`), `hidden` and a note that may change; `ChoiceRow`, `FactRow`.
   No room for a unit that is not there. Struct\*'s field row and its two lists of facts use them.
2. **The binding**: `begin`, `change`, `commit`, `cancel` in one helper. A press begins, a release commits one step; Escape, a lost
   pointer or the field's removal cancels to the value before; a keyboard change is a step of its own.
3. **`Slider` and `Interval`** public, on it; the colour picker, swatches, the transfer function and number fields too. The
   seven handwritten range inputs of the library go where they mean the same.
4. **A unit** on each; **"several values"**: nothing false is shown, the first change sets all, and it is said aloud.
5. **Escape gives a half-typed number back**.
6. Struct\*'s inspector and layer row drop their press-catching: one step a drag, counted in a test on the plugin's history.

**Files**: the fields under `packages/ui/core/src/components/`, `forms/`, their users in Struct\* and the extensions. Not:
`commands/` (CMD).
**Checks**: touched tests; `check edit` for ui and struct; by script in headless Chrome: mouse, touch, keyboard, Escape in
mid-drag and a pointer lost, on a scene inspector's slider and an interval. **Rules**: the loop, Always.
**Report**, under 350 words: the binding's shape, each field's state, what a user notices, what left Struct\*, the changelog text.
