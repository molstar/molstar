# Menus and modes: a menu is about what is under the pointer, and what a focus moved goes back

<!-- A draft of 2026-12-24, not agreed: Gate 0 of slice-10. Evidence: ../audit/interact.md, with every menu's table. Revised the same day after a
     review (../reviews/scene.md): D7's commands, a way back to a focus. -->

## Intent

A right-click gives rows that make sense there and then. A person knows which mode is on and changes it from where they are. A focus
can be left as easily as it was made.

## Precedents

- The viewer these gestures come from: taken, a click on nothing and a second click on the focused residue end the focus.
- Seq\*'s host link: taken, `null` for a hover or a selection that ended.

## Decision

**D1. A menu's order**: the thing, the selection, the mode, the view, output; a divider between.

**D2. Not there, or greyed**: a row that cannot apply to this kind is not there; one a step away is greyed with its reason, at most one a group.

**D3. The canvas's menu**:

| State | Rows |
|---|---|
| Interact, nothing selected | Clear focus (while focused) · Select mode, Select all · Reset camera, Previous view · Legends · Export image… |
| Interact, something selected | Clear focus · Focus the selection, Clear selection, Select mode · Reset camera, … |
| Select | the same, with Interact mode |

**D4. Every pickable kind has its own menu**: a volume, a shape and particles get their row's actions (from the viewer's table, scene-rows D1; `scene.pick` must
then return what is not an atom); the band gets its residue's and
"Show the whole sequence". The canvas's menu is for nothing under the pointer.

**D5. The menus are places** a host adds to: `canvas-menu`, `sequence-menu`, beside the three there are.

**D6. The mode is told**: a line over the canvas on entering Select; the folded toolbar wears the mode's icon; a key; while something is
selected in Interact, the selection bar offers "Select mode". A menu's Select never changes the mode: a row must not change what clicks mean.

**D7. A focus ends** by Escape, its button, a click on nothing (with nothing focused, it resets the camera) and a click on what is focused. Its end
returns the sequence (Seq\*'s `focus.cleared`) and the camera, each unless a person moved it since (the author, 2026-12-25: by one gesture); the focus's camera
move goes through the camera feature, so Previous view returns it.

- **It can be taken back**: "Focus cleared · Restore" in the status line, as a cleared selection has.
- Two commands: `focus.leave` (on nothing: clears; with nothing focused, resets the camera once) and `focus.toggle` (on a target, the first click of a double-click only).
  A spec with no Focus feature keeps `camera.reset` on nothing.
- A focus lost with its structure, or by a switch of model, returns nothing; one that moves to another structure ends in the first's sequence.

**D8. Escape has one order on every surface**: a tool, the focus, the selection. Seq\*'s own Escape is not composed in the band.

**D9. A press that changed nothing says so**, briefly, in the status line ("No earlier camera").

**D10. One name an action**:

| Action | Name |
|---|---|
| end a focus | Clear focus |
| the camera before | Previous view |
| the camera's start | Reset camera |
| an image | Export image… |
| the mode | Select mode, Interact mode |
| a color | Color… |
| a component of the selection | Make a component |
| what enters the scene | Load … |
| what leaves | Export … |

## Defaults

**Mock**: `Design/Mocks/Menus`: a canvas, a residue, a volume and the band, in both modes, with and without a selection.

Dark, small: ui's menu. Touch: a hold opens the same menu.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| the mode's key | `S` on the canvas, once checked against the extensions' | the menus' second letter | any |

## Rejected alternatives

- **Hide Select all in Interact**: selecting is allowed there; what is missing is the way to go on.
- **Select from a menu switches the mode**: the next click would mean something else, unasked.
- **A general "held view" class now**: one user, the sequence, whose model has what it needs. Written when the camera asks for it.

## Consequences

Amended: `viewer/_spec/selection.md` › Menus, `plugin/_spec/scene.md` › Focus; `ux-principles.md` §2 ("Focusing what is focused changes nothing" stays the
command's, not the click's) and its matrix ("the camera is never reset by a stray click", already untrue).

## Tensions

- A click on nothing does one thing or another by whether something is focused. Carried: it is what "leave" means to most, and Restore undoes it.

## In the specs

| Decision | Where |
|---|---|
| D1 to D6, D10 | viewer › Selection |
| D7 | plugin › Focus |
| D8, D9 | viewer › Command menu, Stage |
