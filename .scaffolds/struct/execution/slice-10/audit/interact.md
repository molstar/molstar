# INTERACT: canvas, modes, menus, focus, keys, and how the surfaces stay in step

Evidence marks: `seen` = a headless run of the real plugin, bundled from `src` with a stand-in canvas
(`interact/probe.ts`, output `out.txt`; 1TUP, band 900 px); `read` = the code at the line; `guess`.
No browser was used: nothing here is a claim about pixels. Paths: `P/` = `packages/struct/plugin/src/`, `V/` =
`packages/struct/viewer/src/`, `S/` = `packages/seq/viewer/src/`.

## 1. Findings

### Item 9: views moved by a focus, and coming back

**INTERACT-1. Clearing a focus leaves the sequence zoomed.** `seen`, confusing, normal; seq-viewer (port, view) and struct-plugin.
Run: start `0..699`; `focus.set A:120` → `54.7..82.3`; `focus.clear` → still `54.7..82.3`.
Chain: `focus.set` → `models.focus.current` → `P/features/sequence/structure-side.ts` `onFocus` → `S/link-host.ts:259-267` →
`addresses.focusLocation` (`S/models/address.ts:572`) → `view.jump(..., true, 'focus', loc)`.
Why nothing restores it, at each layer:
- the adapter drops the clear: `if (!f || ...) return;` (`structure-side.ts` `onFocus`);
- the port cannot say it: `onFocus?(fn: (target: T) => void)` has no `null`, while `onHover` and `onSelect` have (`link-host.ts:44-46`);
- nobody goes back, though the jump did record a step. In the run one `view.back()` after the clear gave `0..699` again.

**INTERACT-2. The camera move of a focus is not in the camera's history.** `seen` (stand-in canvas), failure, small; struct-plugin.
Run: `focus.set` moved the camera, camera history stayed 0, and `camera.back` answered "No earlier camera".
Cause: `P/features/focus/index.ts:180-181` calls `engine.managers.camera.focusLoci` directly, not the camera feature's `move()`
(`P/features/camera/index.ts`, the only caller of `model.remember`). It also passes no duration or easing, so it skips
`config.camera.transition` and the reduced-motion cut (`read`). So B, Alt+← and the canvas menu's Back do nothing after the
most common camera move. Breaks `plugin/_spec/events-and-canvas.md` › Camera, "every finished move keeps the camera it left".

**INTERACT-3. A click on empty canvas (Interact) resets the camera but keeps the focus.** `read`, confusing, small; struct-plugin.
`P/events/bindings.ts:32-47`: `canvas.click-empty@interact: 'camera.reset'`. The surroundings and the sequence zoom stay. v5 also cleared the
focus (`packages/engine/core/src/behavior/dynamic/representation.ts:327-397`, `state/manager/structure/focus.ts:119-128`), and the
spec says "A click on nothing is v5's".

**INTERACT-4. Clicking the focused residue again does nothing.** `read`, confusing, small; struct-plugin.
`Unchanged('Already focused')` in `focus/index.ts`; v5 toggled the focus off. With 3, no canvas click ends a focus.

**INTERACT-5. No visible way to reset the sequence, and the keys that exist are not told.** Keys `seen` at Seq*'s input, the rest `read`; confusing, normal; struct-plugin and struct-viewer.
- Seq* has `view.fit` (key `0`), `view.back` (Alt+←, Backspace), `view.zoom-in/out` (`=` `-`), `view.forward` (`S/config.ts:383-393`),
  and a back/forward toolbar. Struct* composes the commands (they are in its viewer), and `0` fits once the band has the keyboard focus.
- Struct* wraps none as `sequence.*` (`P/features/sequence/index.ts`), so Help, the command menu and a host do not list them.
  Known: `plugin/_spec/loading.md` › Sequence, "Not built: … Seq*'s commands under `sequence.*`".
- The band mounts only the rail (`V/views/sequence/band-view.ts:55-62`); its fit is an unlabelled double-click.
- The sequence row's menu has no such row (`V/views/sequence/sequence-menu.ts:138-268`).

**INTERACT-6. The focused residue is not marked in the sequence.** `read`, confusing, normal; struct-plugin.
Only hover, selection and the highlight marks cross (`structure-side.ts` `onChannel` sends `highlight.marks`, not the focus). The zoom is the only
sign of the focus there; pan away, or return the view, and there is none. This matters more once the view returns.

**INTERACT-7. Escape in the band clears the selection before the focus.** `seen`, confusing, small; struct-plugin (composition).
Run with both: first Escape took the selection, the focus stayed. Seq*'s own `selection.clear` has shortcut Escape (`S/behaviors/select.ts:245`)
and prevents the key, so the viewer's ladder never sees it. By the same path it runs before an active tool's rung (`read`).
Breaks `viewer/_spec/frame.md` › Command menu, "the focus cleared, else the selection".

### Item 8: menus and modes

**INTERACT-8. The canvas menu ignores the mode and the state.** `read`, confusing, normal; struct-viewer. `V/views/selection/selection-bar.ts:415-456`; table below.

**INTERACT-9. Select from a menu in Interact mode makes a selection the next click does not extend.** `seen` that the mode is unchanged, `read` for the click; confusing, small.
`selection.set/add/all` leave `mode=interact`; the next plain click focuses. No menu names the mode; the only switches are the toolbar, the
Selection panel's empty hint (`selection-model.ts:232-246`), Help, and the command menu, where it is called "Set click mode".

**INTERACT-10. The mode is hard to tell.** `read`, confusing, normal; struct-viewer.
- It shows only as the pressed one of two icons in the toolbar pill (`V/views.tsx:288-345`), and the pill folds to one button below 560 px (`frame.md`), which hides it.
- `ux-principles.md` §2 promises "in Select mode a one-line hint over the canvas says so". I found none: the stage's hint is only a tool's chip. No cursor differs by mode either.
- No key switches it (`P/features/keys/keymap.ts:23-32`).

**INTERACT-11. The same click means two things on two surfaces.** `read`, confusing, normal.
In Interact a canvas click focuses and a band click selects (`bindings.ts`, `sequence.click`). Agreed in `ux-principles.md` ("always on the band"), but
the toolbar's mode then does not describe the band. See question 3.

**INTERACT-12. Dead or misleading rows.** `read`, confusing, small each; struct-viewer and struct-plugin.
- Canvas menu **Back**: `camera.back`'s `when` asks only for a view; never greyed without history, and it says nothing.
- Canvas menu **Screenshot** opens the Export panel (`view.export`); no image is taken.
- Atom menu **Add to selection** with nothing selected equals Select.
- Atom menu **Focus** on the focused residue does nothing (4).
- Scene component menu **Include / Subtract / Intersect the selection** are not greyed with an empty selection (`V/views/scene/scene-menus.ts:107-121`).
- Scene **Focus** acts on the selection, not the row, when the node holds part of it (`scene-menus.ts:20-34`); the label does not say so.

**INTERACT-13. A right-click on a volume, a shape or particles opens the empty-canvas menu.** `read`, confusing, normal; struct-plugin and struct-viewer.
`scene.pick` returns nothing unless the hit is atoms (`P/features/scene/pick.ts`, the `StructureElement.Loci.is` test), and no hit routes to `CanvasTarget`
(`V/views/selection/selection-bar-view.tsx:311-323`). Yet those kinds have selection levels and Scene menus.

**INTERACT-14. The band has no context menu.** `read`, confusing, normal; struct-viewer.
Seq*'s `contextmenu` listener comes with its headers behavior (`S/behaviors/headers.ts:367`), which Struct* does not compose (`P/features/sequence/runtime.ts:134-150`), so
the browser's menu should open. The interaction matrix says "track menu".

**INTERACT-15. A host cannot add canvas or sequence rows.** `read`, polish, small; struct-viewer.
Menu places are only `atom-menu | summary-menu | node-menu` (`V/spec.ts:213`).

### The rest

**INTERACT-16. Actions with an off-screen result say nothing.** `read`, confusing, normal; struct-viewer.
The status line posts commits, outputs, undo/redo, failures and refusals (`V/status.ts`, `Recorded = {commit, output}`). A `view` run that changed nothing
("No earlier camera", "Already focused", "Nothing there") is silent, and so is Select mode.

**INTERACT-17. The Scene tree does not follow the canvas.** `read`, polish, normal; struct-viewer.
Hovering a row lights the canvas; I found nothing the other way (no reveal, no lit row in `V/views/scene`). `ux-principles.md` §2 says a hover "lights the same atoms on every surface".

**INTERACT-18. One action, several names.** `read`, polish, small; struct-plugin titles, struct-viewer labels.

| Action | Names now | Proposed |
|---|---|---|
| clear the focus | Clear focus, Unfocus, "Clear the focus, else the selection"; icons `locate-off`, `x` | **Clear focus**, `locate-off` |
| camera back | Back, Previous camera | **Previous view** |
| reset | Reset, Reset camera, Reset the camera | **Reset camera** |
| image | Screenshot, Export image, Export | **Export image…** |
| mode | Interact/Select, "Set click mode", Switch to Select, Select mode | **Select mode**, **Interact mode** |
| color | Color…, Color, Set coloring | **Color…** |
| component | Make a component, Make a component…, Add a component of the selection, New component | **Make a component** (… when it opens a form) |

`ux-principles.md` §11 already asks for "one name per thing".

**INTERACT-19. Missing keys.** `read`, polish, small: switching the mode, fitting the sequence, focusing the selection. Fold into 5 and 10.

### Every context menu now (`read`)

"More…" and extension rows left out. The mode changes no menu anywhere.

| Under the pointer | Selection | Rows now | Dead or misleading | Missing |
|---|---|---|---|---|
| empty canvas, Interact | none | Reset camera, Back, Select all, Clear selection (greyed), legends, Screenshot | Clear selection; Back without history; Screenshot | Select mode; Clear focus while focused |
| empty canvas, Interact | some | same, Clear live | Back, Screenshot | Focus the selection; Select mode |
| empty canvas, Select | none / some | same | same | Interact mode |
| atom, not selected, Interact | none | Select, Add to selection, Focus, Show surroundings, Color…, Show as…, Measure from here, Make a component, Copy address | Add equals Select | Select mode; Clear focus on the focused one; Hide |
| atom, not selected, Interact | some | same | — | Select mode |
| atom, not selected, Select | any | same | Add equals Select when none | — |
| atom in the selection, either mode | some | Focus, Color…, Show as…, Hide, Make a component…, Measure…, Clip…, More in Selection | — | Remove this from the selection; Clear selection |
| volume, shape, particles | any | the empty-canvas rows | all: they are not about the thing | the thing's own (its Scene row's) |
| band: residue or empty | any | none of ours (14) | — | the residue's menu; Show the whole sequence |
| tree: structure, component | none | Focus, Select, … | the three selection set rows | — |
| tree: structure, component | some | same | Focus may act on the selection | — |
| tree: representation, entity, chain, residue | any | Select, Focus (not on a representation), Clip…, Remove, … | — | — |

## 2. The patterns

### A. A held view: what a transient state moved goes back when it ends

**Rule.** A view moved by a transient state returns when that state ends, unless the person moved the view meanwhile.

A small DOM-free class, one per view and cause, in `@molstar/core/reactive` (both Seq* and Struct* need it):

```ts
interface HeldViewPort<S> {
  read(): S;                 // where it is going, not mid-animation
  hands(): number;           // counts the person's own moves; programmatic moves and resizes do not count
  go(s: S): void;            // animated, a cut under reduced motion
}
class HeldView<S> {
  readonly held: ReadonlyState<boolean>;   // drives "Back to where you were"
  move(run: () => void): void;             // the state began, or moved on
  end(): 'returned' | 'kept' | 'none';
  drop(): void;
}
```

| Event | Behaviour |
|---|---|
| focus begins | remember `home = read()` and `hands()`, then move |
| focus goes residue to residue | `home` kept, so the clear returns to before the first focus. If a hand moved it in between, `home` becomes where the hand left it |
| the focus moves nothing | nothing held |
| focus cleared (Escape, button, empty click, command) | `hands()` unchanged: `go(home)`; else kept |
| pan, zoom or rail drag | the hold ends as `kept` at the clear |
| fit, back or a chosen address | the person's own: `drop()` |
| focus lost because its structure was removed or switched, or a new sequence document | `drop()`; the old view may not exist |
| the band hidden and shown | kept: the view model outlives the mount |
| undo, redo | not involved: focus and views are never steps. If an undo removes the structure, the row above applies |
| the return itself | one jump, so Back and Forward still work. Focuses inside one hold make one history step, not one each |

Two traps the run showed:
- **Do not test "unmoved" by comparing ranges.** Resizing the band 900 → 700 px changed `54.7..82.3` to `57.8..79.2` (`onResize: keep-zoom`), so opening a panel
  would read as a hand's move. Count hands instead.
- **A bare `view.back()` is not the return.** After two focuses it went to the first residue and *focused it again* in 3D, moving the camera (the link sends back's Location
  out). The return must run inside the link's inbound guard (`apply()` in `link-host.ts`) and go to `home`.

Seq* reuse: `view.snapshot()`, `record`, `jump`, the `_landed` bookkeeping. New: restoring a given snapshot, and `hands`. The port gains
`onFocus?(fn: (target: T | null) => void)`, as hover and select have; `null` means the focus ended.

Where it applies:

| View | Moved by | On end | Now |
|---|---|---|---|
| sequence window | focus | return | stays (1) |
| sequence window | a selection's reveal | keep: the selection is what the person built, and the reveal keeps the zoom | stays, right |
| camera | focus | remember it so Previous view works; returning by itself is question 1 | neither (2) |
| Scene tree's Focus section | focus | goes with it | right already (`scene-tree.ts:197-199`, `scene-pick.ts:58-77`) |
| Scene tree scroll and folds | a future reveal from the canvas (17) | return | not built |
| a panel opened by the toolbar or bar | a press | keep: the person asked for it | right |
| a panel opened by a tool | the tool | close if the tool opened it and it was not used | not checked |

### B. Resetting the sequence: one command, five faces

`sequence.fit` "Show the whole sequence" and `sequence.back` "Previous sequence view", thin over `viewer.execute('view.fit' | 'view.back')`, with `when` from a new Seq*
`fitted` state (today a private helper, `S/behaviors/navigator.ts:253`) and from `view.history`. Then:
1. a small button at the rail's end, **only while zoomed** (nothing at the fit, so the band stays clean);
2. key `0` in a `sequence` scope, listed in Help; the band's element carries `data-msui-scope`;
3. a row in the band's new context menu;
4. a row in the Sequence row's menu;
5. the command menu.

The button belongs to Seq*'s navigator as an option, so the genome ring and others get it too; Struct* turns it on.

### C. Rules for a menu's content

1. **Order**: the thing, then the selection, then the mode, then the view, then output; a divider between groups.
2. **Hide** a row that cannot apply to this kind of thing. **Grey with a reason** one that applies after an easy step.
3. **At most one greyed row in a group**: with nothing selected, the selection group is the mode switch and Select all, with no Clear.
4. **Every row names a command**, so key, state and reason come from one place. `canvasMenu`'s Clear and `selectionMenu`'s Focus use `run` today and lose their key.
5. **A row says what happens**: "…" when it opens something; "Focus the selection" when it is not the row's thing.
6. **A row whose state is already on offers the way out**: Focus on the focused thing reads Clear focus.
7. **Every pickable kind has its own menu**; the canvas menu is for nothing only.
8. Menus are places: add `canvas-menu` and `sequence-menu` to `MenuRowPart.place`.

The canvas menu by these rules:

| State | Rows |
|---|---|
| Interact, nothing selected | Clear focus (while focused) · Select mode, Select all · Reset camera, Previous view (greyed without one) · Hide legends · Export image… |
| Interact, something selected | Clear focus (while focused) · Focus the selection, Clear selection, Select mode · Reset camera, … |
| Select | the same with Interact mode in place of Select mode |

**Select in Interact mode.** Keep the mode (a menu row must not change what clicks mean), and make it visible: the selection bar, which appears then, gets a small
"Select mode" action while the mode is Interact. **Showing the mode**: the promised one-line hint on entering Select, the folded toolbar's button wearing the mode's icon, and one key.

### D. An unchanged run a person asked for is said

In `status.ts`: a person's `view` run with `changed: false` and a message posts it as a brief info line. A key or menu press then always answers.

### Order of work

1. Small, no decision needed: 2, 4, 7, 12, 18, D.
2. `HeldView` and the link's `null`: 1, 3, with 6 in the same slice.
3. Sequence commands and button: 5, 14, 19.
4. Menu rules and the mode: 8, 9, 10, 13, 15.
5. Later: 17.

## 3. Rules and designs this changes

| Where | Its words | Change |
|---|---|---|
| `viewer/_spec/scene.md` › Sequence | "no head and no controls of its own… Why no controls: the canvas stays clean" | one control, only while zoomed |
| `.scaffolds/seq/design/structure-syncing.md` › Wiring | `onFocus?(fn: (target: StructureTarget) => void)`; "its focus as `addresses.focusLocation` (one jump)" | `\| null`; the return; one step a hold |
| `.scaffolds/struct/design/interaction.md` › A press or a drag; `viewer/_spec/selection.md` › Menus | the canvas menu's fixed row list | rows by state |
| `ux-principles.md` §2 | "Focusing what is focused changes nothing" | a click on it clears; the command stays idempotent |
| `ux-principles.md` › interaction matrix | "the camera is never reset by a stray click" | contradicts `interaction.md` and the built v5 binding already; correct the principle |
| `plugin/_spec/scene.md` › Focus | silent on the views it moved | add the return |

Unaffected: "Escape … never the camera". Already in `packages/struct/TODO.md`: Measure's bar, Illumination and the pane toggles are no commands; the scene search's Escape; a scene node's Focus oddities.

## 4. Questions for the author

1. **Should clearing a focus also move the camera back?** Recommend no: people usually turn the camera after focusing, and Escape never moves the camera. Fix Previous view (2) and make it
   a setting, off (`config.focus.return: { sequence: true, camera: false }`).
2. **Should an empty click in Interact clear the focus as well as reset the camera, as v5 did?** Recommend yes, and a click on the focused residue clears it too.
3. **Should a plain click in the band follow the mode?** Recommend leaving it (your "additive by default"), but naming it in the hint: "Click the sequence to select in either mode".
4. **Is one button in the band acceptable, shown only while zoomed?** Recommend yes; the alternative is the key and the menus alone.
5. **Which key switches the mode?** Recommend `S` on the canvas; I did not check it against extensions' keys.

## Not verified

- Nothing was looked at in a browser: how visible the mode is, whether the browser's menu really opens over the band (14), whether a click gives the band the keyboard focus, and the narrow toolbar.
- The camera findings ran on the stand-in canvas, not WebGL.
- 3, 4 and the click half of 9 are read from the bindings, not run as gestures.
- Whether tools leave panels open that they opened.
