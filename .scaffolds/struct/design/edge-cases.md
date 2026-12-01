# Edge cases

## Intent

The behaviors the viewer must survive: one item per situation, each with what the viewer does, so a design names the
cases it covers and a test names the case it checks. The features are in [features.md](features.md).

## Rules

- **Invariant.** An item says what the viewer does, never which viewer did it before.
- **Ids** are `EC-<n>`, stable once agreed; a dropped item keeps its id with the reason.
- **Tested by name.** A test of an item names its id; a feature is done when every item it covers has a test or an
  outcome.
- **Plugin first.** Where an item has a headless part (a result code, a model state), the test checks it there; the
  view's test checks only what is drawn.
- The author's emphasis: custom parameter UI in commands, the scene panel's rows, empty, failed and partial states.

Columns: the id; the area; the situation; what the viewer does; the features it covers.

## Commands and their forms

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-1 | commands | A command whose params need their own UI (a type with options, a theme with a painted preview and legend) | The command supplies its own form under the sentence; the input keeps focus and keys; Tab moves into the form and back; a click on a theme or swatch applies, Enter or double click adds a type; its hidden params are offered nowhere else | F-CMD-4, F-REPR-1, F-REPR-4 |
| EC-2 | commands | A command whose params are not flat (a group, a mapped union, a list) | It opens as a full form (the palette's fold or a dialog) and never runs silently at defaults; "+ N more options" names how many are left at their defaults | F-CMD-5, F-CMD-3 |
| EC-3 | commands | A select whose default is the empty choice | It is asked for, not prefilled, so Tab does not skip it | F-CMD-3 |
| EC-4 | commands | A file parameter | A file picker in the sentence and the form; the run receives the files | F-CMD-3 |
| EC-5 | commands | A target text field | Completes keywords, addresses and queries; shows the language field only while the text reads as a query; explains a broken query; an example fills the field for editing instead of running | F-CMD-8, F-SEL-9 |
| EC-6 | commands | A command that cannot run (nothing loaded, no canvas, a run in flight) | Its row greyed with the reason; picking it says why above the list; its key is not swallowed; its toolbar button greyed with the reason as tooltip | F-CMD-2, F-CMD-12 |
| EC-7 | commands | A command opened from a button, a key or a row menu, not from the list | The palette opens on that command alone; Esc closes it (no list to go back to) | F-CMD-3, F-COMP-3 |
| EC-8 | commands | A run fails from the palette | The sentence stays open with its values; the failed field is marked; the error and its hint go to the status line, never under the sentence | F-CMD-3, F-CMD-15 |
| EC-9 | commands | The same call twice; a switch already in the wanted state | Nothing changes, no step is made, the result says "already so" | F-CMD-15 |
| EC-10 | commands | Generated commands (per entity, chain, residue, element) before anything is loaded | A key or override bound to such an id is accepted; the list appears when structures load and refreshes when they change | F-CMD-11 |
| EC-11 | commands | A command removed from the composition | Its keys, toolbar buttons and menu items go with it; a part that names it fails at creation | F-COMPOSE-4 |
| EC-12 | commands | Two prefixes, parts or areas with the same id | Activation fails naming both owners; nothing of the loser is kept | F-COMPOSE-4, F-CMD-9 |
| EC-13 | commands | A row highlighted in the palette | After a short rest, its atoms light in 3D and its count shows; moving on or closing clears the preview | F-CMD-7 |

## Keys

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-20 | keys | The same key in the same scope for two commands | A conflict, listed in Help and flagged when remapping; a scoped key over a global one is not a conflict (nearest scope wins; one that cannot run never swallows the global) | F-CMD-12, F-CMD-13 |
| EC-21 | keys | Typing in a text field, composing with an IME, a repeat | Only Cmd/Ctrl chords without Alt run; IME composition, repeats and handled events are ignored; Alt-letters that make symbols match by physical key | F-CMD-12 |
| EC-22 | keys | The keymap store throws or holds something else | It is ignored and nothing is kept | F-CMD-13, F-STORE-1 |
| EC-23 | keys | Remapping: a modifier alone, Tab, the platform key | A modifier alone waits; Tab and the platform key are never keys; Esc cancels | F-CMD-13 |

## Scene panel

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-30 | scene | Nothing loaded | The tree says how to load; nothing matching a search says that instead | F-SCENE-1, F-SCENE-4 |
| EC-31 | scene | A long label (a structure, component or entity name) | One line, cut with a fade; the full label in the tooltip and the inspector title; the row keeps its height | F-SCENE-1 |
| EC-32 | scene | Two structures with the same name | Menus and commands from a row target it by its ref, so the target is unique; labels stay as they are | F-SCENE-1, F-STRUCT-7 |
| EC-33 | scene | Several components with the same label | A command prefilled from a row uses the ref, not the label | F-COMP-3 |
| EC-34 | scene | Preset components (polymer, ligand, water, ion, branched, nucleic) | "Set coloring…" is prefilled with a keyword target; a person's components leave the target to type | F-COMP-3 |
| EC-35 | scene | Thousands of chains or entities (mesoscale) | Contents computed only on expand; the first few then "Show all (N)"; rows recycled; flattening once per burst; a one-node change in a thousand-component tree within a frame | F-SCENE-2, F-SCENE-3, F-SCENE-7 |
| EC-36 | scene | Lazy children expanded | A Loading row until computed; a search reaches into them | F-SCENE-3, F-SCENE-4 |
| EC-37 | scene | The picked node disappears (removed, undone, replaced) | Its inspector closes; the pick moves to nothing | F-SCENE-5 |
| EC-38 | scene | A representation changes type | Its params form changes shape to the new type's (defaults, opacity kept); the focus stays on the type control; quick settings hide the sliders the type does not have; the row's facts follow | F-REPR-1, F-REPR-3, F-VOL-1 |
| EC-39 | scene | A theme list where only some themes apply | A theme that applies to none is absent; those that apply to some are listed under "Applies to some (N)", marked; "Color by theme" has no "none" | F-REPR-4, F-REPR-9 |
| EC-40 | scene | An extension row whose view draws nothing | It is not shown (its `when` is false); a row that depends on outside state (a fetched file) is asked again when it changes | F-SCENE-8 |
| EC-41 | scene | The selection filter on | Asked per row and cached until the selection changes; cleared when the selection clears | F-SCENE-4 |
| EC-42 | scene | An inspector form edited while the node changes elsewhere (undo, a command, a session) | The form follows, except while the person edits it | F-SCENE-5, F-TREE-1 |
| EC-43 | scene | A component emptied by hiding all its entities | It stays as an empty node and comes back when one is shown | F-COMP-5 |
| EC-44 | scene | A structure with no polymers | No Sequence node, tracks or sequence inspector | F-SEQ-3 |
| EC-45 | scene | The Other group's eye | There is none: showing all would start fetches | F-SCENE-2 |
| EC-46 | scene | Overrides of the scene look | Read from the parameters; an override equal to a later default follows the default; marks on rows, fainter on ancestors | F-LOOK-2 |

## Loading

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-50 | load | An entry, URL or component already loaded | Says so in the status line with "Load a copy" (the same run with `copy: true`); nothing loaded, no step, unless a copy is asked | F-LOAD-1, F-LOAD-2, F-COMP-1 |
| EC-51 | load | A load fails or is aborted | The run restores its checkpoint (nothing half-built); the result has a code and a hint | F-LOAD-1, F-HIST-1 |
| EC-52 | load | An unknown format | Fails listing the known formats | F-LOAD-3 |
| EC-53 | load | Several ids in one field | Comma or space separated; ids under 4 characters dropped unless numeric | F-LOAD-1 |
| EC-54 | load | A file owned by an extension not loaded yet | The extension loads first (a status task), then the file; a file whose extension does not name its owner is sniffed | F-LOAD-10 |
| EC-55 | load | A drop of files whose format is unknown | The error lists the known formats; the overlay reacts only to drags carrying files | F-LOAD-4 |
| EC-56 | load | Several session files dropped; a session with data files | Only the first session opens, with a warning that a session replaces the scene; data files load too | F-LOAD-4, F-SESS-3 |
| EC-57 | load | The format list changes after the viewer starts (a lazy extension) | The drop overlay and Home show the formats known now | F-LOAD-4, F-HOME-1 |
| EC-58 | load | A MolViewSpec with snapshots | They replace the list (or append, when asked) and the chosen one applies; the story card opens when there are two or more or one has a description | F-LOAD-7, F-SNAP-4 |
| EC-59 | load | A SeqViewSpec whose structures do not match a loaded one | It loads, says which structure it could not link, and links when the structure loads | F-LOAD-8, F-SEQ-1 |
| EC-60 | load | A lazy volume | Only what the view needs is read; moving the view reads more | F-LOAD-6 |

## Selection and focus

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-70 | selection | Nothing selected | Modify-by-selection icons and "from the selection" disabled; Measure and Superpose say what to select; the panel says how to select | F-COMP-2, F-MEAS-1, F-SUP-1, F-SEL-11 |
| EC-71 | selection | `selection.set` finds nothing | Fails not-found; the selection is unchanged | F-SEL-4 |
| EC-72 | selection | A selection across several structures | The summary names up to three structures with their counts and "and N more structures" for the rest (`viewerSpec.selection.summary.namedStructures`, 3); focusing it focuses one part with a warning | F-SEL-11, F-FOCUS-1 |
| EC-73 | selection | Several structures and an operation that names none | Structure-scoped operations apply to every one; one-structure operations fail as ambiguous (`invalid` on the target, `struct.target.ambiguous`, naming them); a typed target resolving in two structures completes as one row per structure, and run as typed fails the same way with a hint naming them; removing always needs a name | F-STRUCT-8, F-CMD-3 |
| EC-74 | selection | A structure changes (a frame, a transform) under a selection | The selection is remapped; removed with the structure | F-SEL-12 |
| EC-75 | selection | Focusing what is already focused | Nothing changes | F-FOCUS-1 |
| EC-76 | selection | The selection cleared from the sequence by a pointer or a key | The camera resets once; cleared from 3D, the bar or a command, it does not | F-SEQ-1 |
| EC-77 | selection | Select mode turned off | The selection is kept; the next click focuses | F-SEL-1 |
| EC-78 | selection | A tool's own handles under the pointer | They claim the click; hover still lights | F-SEL-3, F-CLIP-3, F-MOVE-1 |
| EC-79 | selection | A commit running (a load) | Hover, clicks, selection and the camera keep working (view and read runs go beside a commit); only another commit queues, its control showing it waits | F-FOCUS-6, F-CMD-15 |
| EC-80 | selection | A long hover label (Markdown, long names) | Cut at a width with a fade; takes no pointer | F-FOCUS-6 |

## Measurements, superposition, clipping, move

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-90 | measure | Fewer atoms than a measurement needs, or a selection of ranges or residues | Said in place, nothing run: "A distance needs 2 atoms" (the count it needs and has); the Measure tool picks point by point | F-MEAS-1 |
| EC-91 | measure | The same kind on the same targets in the same order | Not made again; the existing one is returned | F-MEAS-2 |
| EC-92 | measure | Measurement options | Restored by undo and sessions | F-MEAS-3 |
| EC-93 | superpose | A method with a selection it cannot use | That structure's row says why; Superpose is disabled with the reason | F-SUP-1 |
| EC-94 | superpose | Removing a result | The structure goes back where it was loaded | F-SUP-2 |
| EC-95 | clipping | A cut made outside the section (a MolViewSpec, a state update) | It is listed like the others | F-CLIP-2 |
| EC-96 | clipping | Removing a cut by a quick double action | Cuts are identified so a remove never hits another cut | F-CLIP-1 |
| EC-97 | clipping | A cut applied to no representation | Refused: a cut keeps at least one | F-CLIP-1 |
| EC-98 | clipping | A zero-length direction; a refused edit | Refused; the form reloads the cut's values | F-CLIP-1 |
| EC-99 | clipping | Keep whole with an everything target; more than six cuts on one representation | A warning that nothing was kept; only the first six cuts keep atoms | F-CLIP-4 |
| EC-100 | clipping | The ghost look with no canvas | Refused; the ghost settings kept while off | F-CLIP-2 |
| EC-101 | move | The model changes during a drag (a frame, a removal) | The drag is cancelled | F-MOVE-1 |
| EC-102 | move | Streamed density | Cannot be moved on its own; the refusal names the structure's move | F-VOL-7 |

## Trajectories, volumes, particles, sequence

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-110 | trajectory | A structure with one frame | No frame row; play fails "no frames to play" | F-TRAJ-1, F-TRAJ-2 |
| EC-111 | trajectory | Dragging the scrubber fast | One frame request in flight; the latest wins | F-TRAJ-1 |
| EC-112 | trajectory | The frame row off screen (another tab, a closed panel, an expanded canvas) | The canvas bar shows the full controls | F-TRAJ-3 |
| EC-113 | trajectory | Several periodic boxes | An operation without a name fails as ambiguous (`invalid`, `struct.target.ambiguous`), naming them | F-TRAJ-4 |
| EC-114 | trajectory | Frames and the sequence | Each frame rebinds the link; the document is not rebuilt; hover is not cleared | F-SEQ-7 |
| EC-115 | volume | Negative levels (Fo-Fc) | They enclose below their value | F-VOL-3 |
| EC-116 | volume | Streamed density before it arrives | The histogram waits on the server's statistics; a changed request (view, radius, detail) keeps the old density drawn until the new arrives | F-VOL-3, F-VOL-5 |
| EC-117 | volume | A level removed mid-drag | The drag ends; the rows follow | F-VOL-3 |
| EC-118 | volume | A transfer curve with two points | Points cannot go below two; stops stay in the theme's domain and in order | F-VOL-4 |
| EC-119 | volume | Density streaming for a structure with several models or no density | The row is not offered; when offered and the server has no entry, the row says so | F-VOL-5 |
| EC-120 | particles | A list without radii | The size is half the typical nearest-neighbor distance | F-PART-3 |
| EC-121 | particles | A list with frames | A frame row and the canvas bar follow it | F-PART-4 |
| EC-373 | particles | A target that fails to load (an entry not found, a URL the policy refuses, a file no format reads) | The list stays and its other targets load; that target's line in the list's inspector says failed and why, the list's row and its Target representation's row carry a warning mark, its particles are drawn as spheres; the failure is posted once to the status line with Retry and Show | F-PART-2, F-PART-5 |
| EC-374 | particles | A list of millions (a pack read by range, always tiled, or a plain list past `config.particles.tiles.fromCount`) | Drawn by tiles that follow the camera within the budget and the cap, coarse first, finer as tiles load; the row says what is drawn of how many ("1.2 M drawn of 48 M"; the tile count is in the inspector); its facts come from the tile catalog; its targets are the pack's (`particles.set-targets` is `blocked`) | F-PART-10, F-PART-8 |
| EC-375 | particles | Orientation asked for a list without orientations (plain points, a list read by tiles), Fibers for a list without fibers | Not offered: Orientation is not listed (neither the strip's segment nor the "…" row; not greyed); Fibers' segment and "…" row are disabled with why ("No fibers in this list"); `particles.add-representation` fails `invalid` with the same words | F-PART-5 |
| EC-376 | particles | Frames with different counts of particles | Each frame draws its own count; the row's facts and the hover label follow the shown frame; a color by index colors each frame's own order; tiles over frames need one count, refused `invalid` otherwise | F-PART-4, F-PART-8 |
| EC-377 | particles | A target that is a list whose target is a list again | Two levels are drawn; a third is refused at load as `invalid` naming the target; a nested particle is labeled by its path ("Particle 2 › Particle 7") | F-PART-11, F-PART-12 |
| EC-378 | particles | A source form change that keeps no particles (no tomogram matches) | The list is read again with 0 particles: the row says so, its representations stay (drawing nothing), the form stays to change back; one undo step | F-PART-7 |
| EC-379 | particles | A list without units loaded with no pixel size (NDJSON) | Read at 1 Å per pixel; the load's result says so once ("No pixel size: 1 Å per pixel assumed") with Set, which picks the list and opens its source form | F-PART-7, F-PART-3 |
| EC-380 | particles | Two lists with frames, or a list and a structure's trajectory | One plays at a time: Play on one stops the other; the canvas bar follows the one that plays | F-PART-4, F-TRAJ-2 |
| EC-381 | particles | A list removed while its targets load or its tiles stream | The reads are cancelled and post nothing; the remove is one undo step, and Undo reads the list again | F-PART-1, F-PART-2, F-PART-10 |
| EC-122 | sequence | A followed structure removed | Following goes back to automatic | F-SEQ-2 |
| EC-123 | sequence | A track provider that throws | The track is left out with a warning; the document is kept | F-SEQ-4 |
| EC-124 | sequence | Chains set to none | No band until a chain is shown | F-SEQ-3 |
| EC-125 | sequence | Past the size gate (residues, items) | Whole chains are linked instead of residues, past Seq\*'s `DefaultSyncLimits` (hover: 2,000 runs or 20,000 positions; select: 20,000 runs or 200,000 positions; `config.sequence.syncLimits`); the Sequence node and the band say "whole chains", muted | F-SEQ-1, F-SEQ-3 |

## History

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-130 | history | Undo while a run is in flight or an animation plays | Disabled with the reason; never queued | F-HIST-1, F-ANIM-2 |
| EC-131 | history | A step older than the undo window | Shown "Too old to undo" | F-HIST-3 |
| EC-132 | history | The checkpoints past `config.history.maxCheckpointBytes` | The oldest checkpoints are dropped, said once; the newest steps stay undoable | F-HIST-4 |
| EC-133 | history | Plugin changes outside the commands | Earlier steps marked unsafe in History | F-HIST-5 |
| EC-134 | history | A drag (a slider, a handle, a level) | One step at release | F-REPR-3, F-VOL-3, F-MOVE-1 |
| EC-135 | history | Undo after snapshots were applied | Restores the scene only; the current snapshot step (viewing) and the list (its own Restore) are untouched | F-SNAP-2, F-HIST-1 |

## Sessions

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-140 | session | A session names an extension that is not loaded | The lazy extension owning its nodes loads first; when none owns them, those nodes are reported and the rest opens | F-SESS-3, F-COMPOSE-5 |
| EC-141 | session | Some nodes of a session cannot be made | It opens with a warning (the count and the first error) | F-SESS-5 |
| EC-142 | session | Nothing of a session can be made | It fails, with the hint that data opened from local files lives only in a session archive | F-SESS-5 |
| EC-143 | session | Content that is not a session | Fails "not a session"; the scene is unchanged | F-SESS-3 |
| EC-144 | session | Save with nothing loaded | Unavailable: "Nothing is loaded." | F-SESS-2 |
| EC-145 | session | A session archive past the host's limit | Fails naming the largest files and their sizes, pointing at the state; the state still saves | F-SESS-7 |
| EC-146 | session | A state of locally opened files | It saves; opening it without the files says what is missing | F-SESS-2, F-SESS-5 |
| EC-147 | session | A file name with path or reserved characters | Replaced by "-"; the extension added; an empty name taken from the loaded entries | F-SESS-2, F-EXPORT-6 |
| EC-148 | session | A session from a newer version | Read leniently within its major version (unknown kinds warn); a newer major fails naming the version | F-SESS-1 |
| EC-149 | session | Clearing the scene | Data, representations and the current state go, in one step ("Cleared · Undo" in the status line, no confirm); snapshots and kept files stay; per-step undo turns back on | F-SESS-6, F-HOME-1 |

## v5 session translation

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-160 | v5 | A node type the translator does not know (an extension's, a removed one) | Kept out, listed in the report with its count; its subtree too; the rest opens | F-SESS-4 |
| EC-161 | v5 | A representation, theme or bond provider name not registered | The registry's default replaces it, with one warning per name | F-SESS-4 |
| EC-162 | v5 | A download whose URL is a plain string, not an asset | Read as a URL | F-SESS-4 |
| EC-163 | v5 | A download from before response data existed | Read as the file's text or bytes by its binary flag | F-SESS-4 |
| EC-164 | v5 | A camera with missing fields | Missing fields from the defaults | F-SESS-4 |
| EC-165 | v5 | Saved selections and focus as atom-index bundles | Translated only when the structure rebuilds identically (the same hash and units); otherwise dropped with a warning | F-SESS-4 |
| EC-166 | v5 | References between parts (focus, selection, camera targets, transition frames, description links, theme parameters) | Remapped consistently to the new ids | F-SESS-4 |
| EC-167 | v5 | Three outer shapes (a list of entries, a wrapper around it, one bare scene) | All three read | F-SESS-4 |
| EC-168 | v5 | Archives with held files | The files are registered before the scene is made | F-SESS-4 |
| EC-169 | v5 | Per-node version hashes | Not trusted; recomputed | F-SESS-4 |
| EC-170 | v5 | An unregistered animation name | Warned and skipped | F-SESS-4 |
| EC-171 | v5 | The behaviors tree, when saved | Translated into the plugin's settings where they map; the rest reported | F-SESS-4 |

## Snapshots

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-180 | snapshots | No snapshots | The list explains how to add one; the story card says there are none; no playback chrome | F-SNAP-1, F-SNAP-4 |
| EC-181 | snapshots | A duplicate key | Refused: keys are unique | F-SNAP-1 |
| EC-182 | snapshots | Removing or replacing a snapshot | Its picture, when it has one, goes with it | F-SNAP-1 |
| EC-183 | snapshots | A snapshot with a transition during playback | The transition plays first; the per-snapshot time beats the list's | F-SNAP-3, F-SNAP-5 |
| EC-184 | snapshots | Scrubbing a transition | Frames apply without timing logs; settings settle once after the scrub stops | F-SNAP-5 |
| EC-185 | snapshots | On-load commands | Run once when the snapshot applies, never on a scrub | F-SNAP-6 |
| EC-186 | snapshots | A snapshot step taken while focused, or one whose selection or focus names a node that is gone | Focus is not saved: the step keeps the camera, and "Keep this view" (a component) is offered once before taking it; a gone node is skipped without an error | F-SNAP-1, F-FOCUS-8 |
| EC-187 | snapshots | Saving while the camera moves | The camera's destination is stored | F-SNAP-1, F-SESS-2 |

## Export

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-190 | export | An image larger than the canvas | Rendered offscreen at that size, tiled past the device's render-target limit, up to `config.export.image.maxPixels`; the card's preview is a small render of the whole frame with the crop on it | F-EXPORT-3 |
| EC-191 | export | A size or crop out of range (past `config.export.image.maxPixels`, under 32 px a side) | Fails invalid with what is allowed | F-EXPORT-3, F-EXPORT-5 |
| EC-192 | export | No canvas (headless without rendering), no clipboard | No canvas: `blocked` (`struct.command.needs-missing`) with a hint; no clipboard: the image shown in the card to copy by hand, with Download | F-EXPORT-6, F-API-1 |
| EC-193 | export | The canvas's context was released | Restored first; the render holds it | F-EXPORT-7, F-API-7 |
| EC-194 | export | Exports and previews overlap | One at a time; each uses its own settings; helpers restored after each, failures too; a newer preview aborts an older one not started; stale answers dropped | F-EXPORT-7, F-EXPORT-2 |
| EC-195 | export | Settings change during a preview | The preview is marked not settled; auto-crop claims a crop only when settled; Download with Auto-crop waits for the settle up to `viewerSpec.export.frame.maxWaitMs`, then crops from the render; a folded section previews nothing | F-EXPORT-2, F-EXPORT-5 |
| EC-196 | export | Nothing shown (geometry), no selection (models), a coarse model | Clear errors ("Nothing is shown to export", "Select atoms first", "cannot export coarse models") | F-EXT-GEO-1, F-EXT-MODEL-1 |
| EC-197 | export | A video the browser cannot encode; a second export while one runs | A hint to try the other format; with no encoder on the platform (no WebCodecs), Animation's Render greyed "This browser cannot encode video" (a host composes the WASM encoder); a second export waits for the first (`config.export.queue`: `wait`) or is refused (`refuse`) | F-EXT-VIDEO-1 |

## Shell and layout

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-200 | shell | The viewer narrower than 720 px | The panel becomes a bottom sheet with a compact tab bar; cards open in the sheet; status and the selection bar stay on the canvas; the toolbar folds into one button; targets grow | F-SHELL-9, F-CANVAS-2 |
| EC-201 | shell | The rail taller than the viewer | Density steps down; the lowest-priority buttons go under More | F-SHELL-4 |
| EC-202 | shell | A kept layout naming a tab not registered yet (a lazy tab) | Kept; the tab lands where it was left when it registers; a hidden tab never opens at start | F-STORE-2 |
| EC-203 | shell | Fullscreen in a frame that forbids it | The button greyed with the reason; the browser's own exit written back | F-SHELL-8 |
| EC-204 | shell | Toolbar menus taller than the room above | Bounded and scrolled, focus kept in view | F-CANVAS-1 |
| EC-205 | shell | Long lists (log, tree, state tree, palette, segments) | Virtualized, a screenful at a time | F-LOG-1, F-SCENE-1, F-TREE-1, F-EXT-VOLSEG-1 |
| EC-206 | shell | Empty states everywhere | Home: no session line, the load actions are the empty state; History "Nothing has happened yet"; Storage "Nothing is kept"; Scene, Selection and Snapshots stay on the rail with their empty states; the selection bar, camera tools and playback hidden until relevant | F-SHELL-1, F-SHELL-4, F-HOME-1 |
| EC-207 | shell | The empty mark during a load | Never shown: any work restarts its wait | F-SHELL-13 |
| EC-208 | shell | A canvas scrolled back into view after its context was released | Restored; until then the last frame, not a dark box | F-API-7 |
| EC-209 | shell | A conditional tab (an extension's) whose data goes away | The tab hides; if open, the panel shows the previous tab | F-SHELL-16, F-EXT-KIN-1 |

## Extensions and composition

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-220 | extensions | A lazy extension fails to load (network, throws, brings something undeclared, disposed meanwhile) | All or nothing: the stub is put back, a status error says why, the placeholder offers Retry, a later call retries; a chunk missing after a deploy says to reload | F-COMPOSE-5 |
| EC-221 | extensions | An override, a key or a `tabs`/`cards`/`toolbar` id for a part nobody registers | Creation fails naming it; lazy parts are checked against their stubs; a listed id an override removes (`null` wins) or a page-only part when headless is skipped, no error | F-COMPOSE-4 |
| EC-222 | extensions | An extension row that does not apply (no protein, not a PDB entry, no annotation) | Not shown | F-SCENE-8, F-EXT-ANVIL-1, F-EXT-SYMM-1 |
| EC-223 | extensions | A network fetch an extension needs (symmetry, PAE, tunnels, Zenodo) | A busy state on its row, then the result; a failure in the status line naming the service, with Retry, the row's offer as it was; a fetch the policy refuses disables the action with the reason; the structure removed meanwhile says so | F-EXT-SYMM-1, F-EXT-MA-3, F-EXT-MA-4, F-EXT-SBNCBR-2, F-EXT-ZENODO-1 |
| EC-224 | extensions | A debounced control edit pending when its structure goes or its row folds | The pending call is cancelled | F-EXT-ANVIL-1 |
| EC-225 | extensions | A large matrix (PAE) | Drawn as an image, not an element per cell; pointer events once per frame | F-EXT-MA-3 |
| EC-226 | extensions | A plot's click, hover and drag | A click on a cell selects the pair (an act: "Selection replaced · Restore"); hover and a drag only light and mark, never change the selection | F-EXT-MA-3 |
| EC-227 | extensions | Thousands of segments, long or missing names | A virtualized list; names cut with a tooltip; placeholders for unnamed ones | F-EXT-VOLSEG-1 |
| EC-228 | extensions | A script submission with a failing line | The whole submission rolls back, the failing line explained | F-EXT-CMDL-1 |
| EC-229 | extensions | An untrusted text (a record's title, an uploader's note) | Shown quoted, never as Markdown or HTML | F-EXT-ZENODO-1 |

## Hosts and pages

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-240 | host | Two viewers on one page | Keys go to the focused one; each has its own languages, preferences and persistence key; a second with a key in use is refused; fullscreen follows its own element; live canvases bounded, out-of-view ones released | F-API-7 |
| EC-241 | host | Creation fails half way | Everything made is undone (the persistence key freed, the shell removed) before the error | F-API-8 |
| EC-242 | host | Headless | Operations that need a canvas, a page or storage fail `blocked` (`struct.command.needs-missing`) with the reason; page-only parts in overrides do not fail; saving skips the camera | F-API-1 |
| EC-243 | host | Storage blocked, throwing, of another version or past its budget | Nothing breaks; values of another version or too large are dropped; a private window keeps nothing | F-STORE-1 |
| EC-244 | host | URL parameters given twice, both MolViewSpec URL and data, invalid values | The first wins; both MolViewSpec forms is an error; invalid values ignored; `all-models` or `assembly` alone load nothing | F-URL-1, F-URL-2 |
| EC-245 | host | The custom element's attributes changed after creation | A load's attribute loads what it names now (once); theme and the panel follow their attributes, the other options read at creation only; a new spec remakes the viewer; moving the element keeps the viewer | F-API-6 |
| EC-246 | host | A settings patch with unknown keys or values out of range | Fails with the allowed keys or range; a form being typed is not overwritten | F-SET-2 |
| EC-247 | host | The graphics context lost | Rendering continues on a fallback or restores; a representation that cannot draw is reported by its node | F-CANVAS-6 |

## Parameter forms and editors

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-248 | forms | A param type no editor claims (a matrix, an unknown type from an extension) | Its value is shown read-only with "Edit in …" when a command or node edits it elsewhere; never "unsupported"; the rest of the form works | F-CMD-17, F-CMD-18 |
| EC-249 | forms | A mapped param switched (a representation type, a color theme) while its params are open, or its provider removed while its editor is open | The new choice's params render in place, keeping what carries over (opacity, color theme: a param both choices have with one default; a type's own scale such as `sizeFactor` takes the new default) and the focus on the switch; a removed provider: the form follows the node's new value with a note, the editor closes | F-REPR-1, F-REPR-4, F-CMD-17 |
| EC-250 | forms | A provider with no quick view or editor, or an editor that throws | The generic form of its params and its name as the quick view; a throwing editor is replaced by the generic form with one warning in the log | F-CMD-17, F-REPR-3 |
| EC-251 | forms | Params nested three or more levels deep, at the narrow width | Folds indent one step and no further; past two levels a group opens as a page within the fold with a back row; the fold's head says what differs from the defaults | F-CMD-18, F-CMD-5 |

## Presets

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-252 | presets | A preset applied to a structure with the person's own components | `keep-mine` by default: the person's components stay, the preset's are replaced; the menu says so with a toggle | F-STRUCT-5 |
| EC-253 | presets | A preset that does not apply to this structure (no ligand, no confidence score, not mesoscale) | Listed greyed with its reason; applying it by command fails `blocked` with the reason | F-STRUCT-5 |
| EC-254 | presets | A session whose applied preset is not composed | The nodes draw; "Apply again" is greyed with the preset's id; one info line at open | F-STRUCT-5, F-SESS-2 |
| EC-255 | presets | A preset applied to several structures at once | One patch, one undo step; each structure gets its own result; one that does not apply is skipped and named in the result | F-STRUCT-5 |

## Views

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-256 | views | A second canvas attached while one is attached (v6) | Fails with `struct.view.unsupported` naming `views.max`; the first view is untouched | F-CANVAS-9 |
| EC-257 | views | A session with cameras for views that are not attached (saved by a host with another view id, or before any canvas) | The cameras are kept; each is applied when a view of its id attaches; a step's camera for a missing view is skipped silently | F-CANVAS-9, F-SESS-2 |
| EC-258 | views | A camera command naming a view that does not exist | Fails `not-found` naming the view; with no `view`, the focused view, else `'main'`, else `blocked` (no canvas, `struct.command.needs-missing`) | F-CANVAS-9 |

## Scene model

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-260 | scene | A component's target resolves to nothing after an assembly or model switch | The component stays and says "empty" (or is removed when `nullIfEmpty`); its representations draw nothing; switching back restores it | F-SCENE-12, F-SCENE-13 |
| EC-261 | scene | A measurement's atoms are not in the structure after a switch | Re-mapped by atom identity (chain, residue, insertion code, atom name, operator) where they exist; else removed with one issue naming it; undo of the switch restores it | F-SCENE-13, F-MEAS-1 |
| EC-262 | scene | A fetched property fails on open (offline, the service down) | Its consumer draws without it (a theme falls back with a note on its tile); one issue per property; Retry in the inspector | F-SCENE-14 |
| EC-263 | scene | A property's consumer removed while it computes | The attach is cancelled (`aborted`, never a failure); a second consumer waiting on it keeps it running | F-SCENE-14 |
| EC-264 | scene | The selection made into a component holds thousands of scattered atoms | Written as an address list up to `component.fromSelection.maxRanges` ranges; past it, kept as a bundle with the structure's hash, said in its facts | F-SCENE-12 |
| EC-265 | scene | A cell of an extension not composed (a session from a richer composition) | Hidden from the scene (no kind matches) unless it is a placeholder (session.md), shown as "Not available: <extension>"; its children stay hidden with it | F-SCENE-11 |
| EC-266 | scene | Two components with the same target added from different surfaces | The second is the first (`changed: false`), its label kept; a person's later rename applies to the one component | F-SCENE-12 |
| EC-267 | scene | A structure hidden while one of its components is shown | Nothing of the structure draws; the component's own eye is unchanged and applies again when the structure is shown | F-SCENE-10 |
| EC-268 | scene | Facts of a huge structure (millions of atoms) asked for by many rows at once | Computed once per structure version off the frame; rows show their counts as they arrive | F-SCENE-10 |
| EC-269 | scene | A trajectory frame changes while a component's target depends on positions (a "within 5 Å" query) | The component re-resolves per frame only when `component.reresolveOnFrame` is on; else it keeps the atoms of the frame it was made on, said in its facts | F-SCENE-12 |

## Selection

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-270 | selection | An address with author numbering where two residues share a number (insertion codes, alternate numbering) | Both match unless the insertion code is given; the result says how many and the hint shows the insertion-code form | F-SEL-16 |
| EC-271 | selection | A named selection whose query resolves to nothing in the current structure | Applying it is `not-found` with its name and query; it is kept, not removed | F-SEL-14 |
| EC-272 | selection | A target keyword owned by an extension not composed | `not-found` naming the extension when known (from the session's requires), else the keyword | F-SEL-15 |
| EC-273 | selection | The selection made of picks in two structures, then one structure removed | The removed structure's part leaves the selection and the additions; the rest stays; one model write | F-SEL-12 |
| EC-274 | selection | `asTarget()` on a selection of 200,000 scattered atoms | Written as bundles with the structure hash past the range limit; an event carrying it costs only when observed | F-SEL-13 |
| EC-275 | selection | A target in label numbering typed while the hover label shows author numbering | It resolves as asked; the target field shows which numbering it read | F-SEL-16 |
| EC-276 | selection | Focus set on a target that later resolves to nothing (its structure switched or removed) | Focus clears; its history entry stays and says "not found" when picked again | F-FOCUS-1, F-FOCUS-2 |
| EC-277 | selection | A query that is slow to resolve (a large `around` on a huge structure) | Resolved off the frame with a task after `tasks.showAfterMs`; cancellable; the previous selection stays until it resolves | F-SEL-5 |
| EC-278 | selection | A session from v5 with a focus and bundle selections | Focus dropped (one info line); selections translated late to address lists when the structure's hash matches, else dropped with an issue | F-SEL-14 |
| EC-279 | selection | A target given as `{ live: 'selection' }` in a saved place (a component, a named selection) | Resolved at save into the selection's `asTarget()`; a live reference is never stored | F-SEL-13 |

## Security

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-280 | security | An archive that is a zip bomb, has traversal or duplicate names, or too many entries | Refused before inflating with `bound-exceeded` naming the entry and the bound; nothing changes | F-SEC-3 |
| EC-281 | security | A session, MVS or URL parameter naming a private-network address or `file:` | The read is refused (`location-refused`, the rule named); the rest opens with a placeholder | F-SEC-1 |
| EC-282 | security | A file naming hosts outside the list | App: one prompt for the file before anything changes; Cancel opens nothing; embedded and headless: refused per read, the file opens with placeholders | F-SEC-2 |
| EC-283 | security | A redirect to another host or a private address | Judged again as a new read; refused by the same rules | F-SEC-1 |
| EC-284 | security | A description link to an unsafe command (a load, a removal, a save) | Shown as text naming the command; never runs; other links work | F-SEC-4 |
| EC-285 | security | A description with HTML, a script, or an image from an unknown host | HTML shown as text; the image read through the policy (origin `file`) or left out with a note | F-SEC-4, F-SEC-5 |
| EC-286 | security | A label with control or bidi override characters, or a megabyte long | Stripped of them, cut at the configured length with the full text on hover | F-SEC-5 |
| EC-287 | security | A session or MVS tree past a bound (depth, nodes, a string, snapshots) | Refused before allocating with `bound-exceeded`; nothing changes | F-SEC-3 |
| EC-288 | security | A URL with credentials in it (`https://user:pass@…`) | Refused (`credentials-refused`); never sent, never kept in recents | F-SEC-1 |
| EC-289 | security | A dropped script file | Opens in the console's composer; runs only on Enter | F-SEC-1, F-EXT-CMDL-1 |

## Storage

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-290 | storage | A stored value of a newer or unknown version | Dropped with one info line; the defaults used; never an error | F-STORE-1 |
| EC-291 | storage | Saving a session or preset past its store's budget | Fails `struct.storage.full` naming what is taken and the budget, with the hint to download or forget something | F-STORE-5 |
| EC-292 | storage | Two tabs with the same key change the same store | Last write wins per key; the other tab re-reads and shows the change | F-STORE-7 |
| EC-293 | storage | `storage.clear` while a save to storage runs | The save completes or fails first; then everything is cleared; nothing half-written remains | F-STORE-6 |
| EC-294 | storage | A recent local file reopened | Deferred with F-STORE-4: asks the person to pick the file again, naming it; nothing is read without it | F-STORE-4 |
| EC-295 | storage | The light restore larger than its budget | Not kept, said once; the previous restore is removed so a stale scene never comes back | F-SESS-9 |

## Canvas

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-300 | canvas | A session saved on a machine with a high pixel scale and WebGPU, opened on one without | The look is applied; the device settings stay this machine's; nothing reports a difference | F-CANVAS-12 |
| EC-301 | canvas | A look edit and a device edit in one settings form | Two effects: the look edit is one undo step, the device edit none; the form says which rows are "This device" | F-CANVAS-12, F-CANVAS-5 |
| EC-302 | camera | A load into an empty scene, then a second load | The first frames the scene; the second leaves the camera (`camera.behavior.frame-on-load`) | F-CANVAS-13 |
| EC-303 | camera | A gesture during a camera transition | The transition stops where it is; the gesture continues from there; no jump | F-CANVAS-13 |
| EC-304 | camera | Reset with nothing visible | The camera goes to the default view of an empty scene; no error | F-CANVAS-13 |
| EC-305 | export | An image larger than the device's render-target limit | Rendered in tiles with overlap and stitched; an effect that cannot tile is off for this render, said in the result | F-EXPORT-11 |
| EC-306 | export | An image past `config.export.image.maxPixels` | Refused before rendering, naming the bound and the request's pixel count | F-EXPORT-11 |
| EC-307 | export | The graphics context lost during an export | The export waits for the restore up to its timeout, then fails `struct.view.context-lost`; the scene is untouched | F-EXPORT-11, F-CANVAS-6 |
| EC-308 | animation | A commit while an animation plays | The animation stops first (`animation.stopOnCommit`); the commit is one step as usual | F-ANIM-3, F-ANIM-2 |
| EC-309 | animation | A video export of an animation | Frames rendered by stepping the clock at the video's frame rate, not in real time; identical frames run to run | F-ANIM-3, F-EXPORT-11 |

## Themes

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-310 | themes | A theme applied to a target spanning structures where it applies to some | Colored where it applies; the result names the structures skipped; the picker lists it under "Applies to some (N)" | F-REPR-4, F-REPR-9 |
| EC-311 | themes | A theme that needs fetched data, applied | The previous colors stay until the data is in; the row says "Loading <theme>"; a failed fetch keeps the previous theme and reports the error | F-REPR-9 |
| EC-312 | themes | The picker opened on a large structure, or on a theme that needs data | Tiles fill in within the frame budget, placeholders until then; a theme needing data shows "needs <property>" without fetching | F-REPR-10 |
| EC-313 | layers | A layer whose target matches nothing after a structure change (another assembly, a model switch) | The layer stays, marked "matches nothing"; it applies again when its target matches | F-REPR-11 |
| EC-314 | layers | A representation added to a structure with layers | The existing layers in scope apply to it at once, in order | F-REPR-11 |
| EC-315 | layers | Two layers of one kind over overlapping targets, then the later one removed | The earlier one shows again on the overlap; one undo step restores the removed layer | F-REPR-11 |
| EC-316 | palette | A v5 session or a session without a palette | Opens with `standard`; the palette control shows it; switching is one step | F-REPR-6 |
| EC-317 | palette | A representation whose theme has its own palette, then the scene palette changes | That representation keeps its own (an override, marked); the others re-color | F-REPR-6, F-LOOK-2 |
| EC-318 | dark | The UI switched to dark with a light canvas background | The canvas, its background and the theme colors are unchanged; chrome over the canvas keeps the canvas's ink | F-THEME-1, F-CANVAS-12 |
| EC-319 | themes | A lazy extension's theme picked before the extension loaded | The extension loads, then the theme applies; a load failure leaves the colors and offers Retry | F-REPR-9 |

## Interaction

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-320 | hover | The pointer sweeps fast over a large structure | One pick per frame; the label lags by at most a frame; nothing is allocated | F-HOVER-1 |
| EC-321 | hover | A label provider throws or overruns its budget | Its line is skipped for that hover; three in a row disable it for the session with one warning | F-HOVER-2 |
| EC-322 | hover | A hover on a surface whose target is not drawn in 3D (a hidden component, a residue missing from the model) | The surface lights; 3D marks nothing; the label says "not shown" or "not in the model" | F-HOVER-1 |
| EC-323 | hover | Hover from the sequence band and a host's preview at once | The hover lights in `hover`, the preview in `preview`; both visible, hover on top | F-HOVER-4 |
| EC-324 | hover | A coarse representation picked at residue granularity | The pick is the representation's own unit; the label says its level | F-HOVER-3 |
| EC-325 | hover | Touch: a tap on an atom, a press and hold | The tap runs the click binding; the hold shows the label until release and selects nothing | F-HOVER-5 |
| EC-326 | hover | The hovered target is removed (its structure unloaded) mid-hover | The hover clears, every surface unlights, the label hides | F-HOVER-1 |
| EC-327 | hover | Auth and label numbering differ | The label shows auth with label in brackets; a target written by the label is the same residue | F-HOVER-2 |

## Reporting

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-330 | reporting | A run cancelled after part of its effect landed | The checkpoint is restored; the result is `aborted`; the status line says "Cancelled <task>"; nothing is logged | F-LOG-3 |
| EC-331 | reporting | A command that cannot be cancelled is running | Its task shows no Cancel; aborting its signal is ignored until it ends, then the result is ok | F-LOG-3 |
| EC-332 | reporting | The same warning a hundred times in one run (a missing residue per frame) | One log entry with its count (`config.reporting.log.mergeRepeats`); one toast | F-LOG-5 |
| EC-333 | reporting | An open with many issues, then another open | The first open's issues stay in the Log; "Show issues" shows the second's | F-LOG-5 |
| EC-334 | reporting | A failure the engine raises with no code | Wrapped as `failed` with `struct.engine.error`, the engine's message as detail | F-LOG-4 |
| EC-335 | reporting | Many quick tasks in a row | None drawn (each under the delay); the status column does not flicker | F-LOG-3 |

## Review 1

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-340 | views | A canvas attached after a load, before the engine change lands | Refused with `struct.view.attach-after-load`; the viewer always attaches before the first load | F-CANVAS-9 |
| EC-341 | history | The checkpoints reach their byte bound mid-session | The oldest are dropped, said once in the status; History marks where undo now stops | F-HIST-4 |
| EC-342 | settle | `settle()` times out | Rejects (or resolves with `onTimeout: 'resolve'`) naming each pending source (a task's label, a lazy part, an engine update) | F-API-1 |
| EC-343 | presets | A wrapped (engine) preset hovered in the menu | No preview; its thumbnail and description only; applying it is one undo step | F-STRUCT-5 |
| EC-344 | security | A `url` or `file` origin load whose feature still reads outside the asset manager | That read is refused with the reason ("this source is not checked yet"), a warning of the load; the rest of the load proceeds | F-SEC-1 |
| EC-345 | tools | A tool mode active (measure, a mask) | Its clicks add points, never change the selection; Escape ends the tool first, before any clear | F-MEAS-4 |
| EC-346 | reporting | A failure message naming a location with a token or credentials | The location is written without credentials, query or fragment | F-SEC-6 |
| EC-347 | structure | Alternate locations | The first location is shown by default, the others selectable by `altloc` in a target; the hover label names the location; a component made from a selection keeps its altloc | F-SEL-13 |
| EC-348 | structure | A structure with no polymer (a small molecule, a solvent box) | The auto preset shows ball-and-stick; residue-level picking falls back to the element so atoms stay reachable; the sequence band hides | F-STRUCT-5, F-SEQ-1 |
| EC-349 | trajectory | All models of an NMR ensemble shown at once | "Show all models" makes one structure per model under one group row (collapsed past `viewerSpec.scene.showAllAfter`); selection and coloring apply per model or to all; the group has one Sequence node, a band hover lighting every shown model (`config.sequence.ensemble`: `group`); a trajectory's band lights the shown model only | F-TRAJ-1, F-SEQ-3 |
| EC-350 | sequence | The sequence band at mesoscale (thousands of chains) | The band lists chains lazily by entity, never draws all residues at once; the Sequence node's chains are a checklist with a search by chain id (and a pick on the canvas); past `config.sequence.maxChains` it shows the entity list with "Open a chain" | F-SEQ-1, F-SEQ-3 |
| EC-351 | loading | Offline or a slow network | A fetch past `config.data.fetch.slowMs` shows a task with Cancel; offline fails at once with "offline" and Retry; nothing half-loads | F-LOAD-1 |
| EC-352 | volume | A very large map (past `config.data.volume.maxBytes`) | Offered as streamed (a region around the view) or downsampled, never loaded whole silently; the choice is said | F-VOL-1 |
| EC-353 | shell | A landscape phone (short and wide) | Compact by height too: a side sheet instead of a bottom sheet, the canvas keeps the larger side | F-SHELL-9 |
| EC-354 | touch | Selecting on touch with no modifier keys | A tap selects in Select mode and a second tap toggles off; a long press opens the atom menu with Select and Add to selection | F-SEL-3, F-SEL-18 |
| EC-355 | interaction | A pick that is not an atom (a volume segment, a mesh, a shape) | The hover label and target name the object (segment id, mesh name); selection commands that need atoms say so; extensions' label lines apply | F-HOVER-1 |
| EC-356 | canvas | No graphics context at start (blocked, unsupported) | The viewer opens without a canvas: panels, loads and the scene work; the stage says why and offers the image export's headless path where available | F-CANVAS-6 |
| EC-357 | selection | A rotate drag that ends on empty canvas, or Escape with a selection | The drag (past the click slop) clears nothing; Escape clears with "Selection cleared · Restore" | F-SEL-3, F-SEL-17 |
| EC-358 | camera | Right-click on empty canvas, or Escape | Never resets the camera: right-click opens the canvas menu (Reset, Back), Escape clears inside out; `camera.back` undoes a Reset | F-CANVAS-14 |
| EC-359 | views | A floating stage pane moved or resized past the stage, or the stage shrinking under it | It stays inside the stage (moved in, shrunk to its minimum, `viewerSpec.stagePane.floating`); below the compact width it becomes a sheet; docked, it takes the panel's place and the canvas keeps its width | F-SHELL-17 |
| EC-360 | sessions | A share link asked for a scene not reproducible from public ids (local files, edits) | Says what cannot be shared and offers the session file; the link never carries data | F-SESS-10 |
| EC-361 | export | A print size whose pixels pass `config.export.image.maxPixels` | Refused with the largest DPI that fits, offered as the fix | F-EXPORT-12 |
| EC-362 | markdown | A link's refs resolve to nothing in this scene, or a `#key` names no snapshot | The link is inert and muted, its tooltip saying nothing by that name is here; a link with some refs resolving acts on those | F-SNAP-6, F-SNAP-7 |
| EC-363 | markdown | A link to an engine extension with no entry in the link table | Shown as text with its key; never run through the engine | F-SNAP-6, F-SEC-4 |
| EC-364 | markdown | A highlight-only link on touch | A tap shows the highlight until the next tap elsewhere; nothing else runs | F-SNAP-7 |
| EC-365 | markdown | An inline renderer no extension provides (an engine React renderer) | Its alt text is shown | F-SNAP-8 |
| EC-366 | markdown | Audio from an unlisted host, a failing source, or no media headless | Refused with an issue, or the bar says it failed; headless `audio.*` reports unsupported | F-SNAP-9, F-SEC-1 |
| EC-367 | markdown | The description is replaced (a step) while a link is hovered | The `link` highlight clears; playing audio continues | F-SNAP-7, F-SNAP-9 |

## From the mocks

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-368 | superpose | More than five structures, or a reference the person wants other than the first | The section lists five rows then "Show all (N)"; every usable structure is superposed onto the reference, the first loaded unless the section's Reference picks another | F-SUP-1 |
| EC-369 | state tree | A cell that failed to build (a session's node, a representation in a run that completed) | It stays a failed cell, marked on its row and posted once to the status line; Retry is `state.update { ref, force: true }`, not a step; an Update of a failed cell is refused and the cell keeps its values; the state tree's toolbar counts failed cells | F-HIST-1, F-TREE-1 |
| EC-370 | layers | A second color on the same atoms (from the selection bar, the Selection section or a command) | It replaces the color layer of the same place and kind (one undo step); layers of other kinds stack on it | F-REPR-5, F-REPR-11 |
| EC-371 | selection | A named selection saved under a name already in use | It replaces the earlier one: one commit, undoable | F-SEL-14 |
| EC-372 | views | A stage pane with marks closed, or its tabs switched | Closing it clears its marks (its owner's); switching its tabs keeps them | F-SHELL-17, F-FOCUS-5 |

## Behaviors

| Id | Area | Situation | Behavior (invariant) | Features |
|---|---|---|---|---|
| EC-382 | behaviors | A behavior that throws (in `register`, `update` or a handler) | It is unregistered and listed `failed` with the issue (`struct.behavior.threw`, naming it); the trigger's other behaviors and listeners still run, and the plugin goes on; switching it on registers it again | F-COMPOSE-9 |
| EC-383 | behaviors | Two behaviors on one trigger | Both run, in registration order (the composition's, then run time's); a gesture both take runs both commands and reports the conflict once, naming both; a key: the first taker in the nearest scope wins, the shadowed one reported once | F-COMPOSE-9 |
| EC-384 | behaviors | A behavior's effect refused (`when`, `blocked`, `invalid`) or failed | The run's outcome is logged as any run's and kept as the behavior's `last`; no retry; the behavior stays on | F-COMPOSE-9 |
| EC-385 | behaviors | A behavior registered, or switched on, while its trigger's state has a value | A `state` trigger runs once now with the current value; an `event`, `gesture` or `key` trigger waits for the next occurrence | F-COMPOSE-9 |
| EC-386 | behaviors | A behavior unregistered, or switched off, during its effect | Its runs still queued or running are aborted through its signal (`aborted`, a commit rolled back; a run that cannot stop completes); nothing it opened calls it after `unregister` returns | F-COMPOSE-9 |
| EC-387 | behaviors | A behavior whose runs trigger behaviors again, itself included, through events or states | The depth travels in the run's scope; the chain runs at most `config.behaviors.maxDepth` (8) deep from one occurrence; past it, it stops with one issue naming the behaviors | F-COMPOSE-9 |
| EC-388 | behaviors | An override, an update or a kept preference for a behavior: an unknown or duplicate id, params its params refuse | Creation fails naming an unknown id (EC-221; a lazy extension's checked against its stub) or a duplicate (EC-12); at run time a duplicate is `struct.behavior.duplicate-id`, an update `invalid` naming the field, nothing changed; a kept preference no longer valid is dropped (`struct.settings.dropped`) and the default used | F-COMPOSE-9, F-COMPOSE-4 |
| EC-389 | behaviors | A behavior opening a trigger it did not declare | `struct.behavior.undeclared-trigger` at register; listed `failed` as EC-382 | F-COMPOSE-9 |
| EC-390 | behaviors | A binding or a key naming a command the composition lacks (a minimal plugin) | A lazy extension's stub command binds (the press loads it, F-COMPOSE-5); any other runs nothing (a less specific key never takes over); a default binding silently, a host's or a person's with one info issue at register naming them | F-COMPOSE-9, F-COMPOSE-2 |
| EC-391 | behaviors | Occurrences of runs inside a `group` (a preset, a load composing commands) | Held from the behaviors until the group commits, then delivered in order with the group's origin; a group that rolls back delivers them to no behavior; host listeners hear the events as they come | F-COMPOSE-9, F-HIST-1 |
| EC-392 | video | An animation that cannot play now (no story, one frame, Unwind with nothing to unwind) | Greyed in the select with its reason; `video.export` `blocked` naming it | F-EXT-VIDEO-1 |
| EC-393 | video | An animation with no length (a looping transition, a story of zero duration, a provider of unknown length) | The Length field shown and required; without it `invalid` ("This animation has no length of its own: give one") | F-EXT-VIDEO-1 |
| EC-394 | video | A size the encoder refuses (odd sides, past its level, past `maxFrames`) | Odd sides rounded down for H.264 and H.265, said in the line; past the codec's limit Render greyed with the codec's reason and "try a smaller size or another codec"; past `maxFrames` `invalid` with the bound | F-EXT-VIDEO-1, F-EXPORT-3 |
| EC-395 | video | Transparent asked where the codec has no alpha | Rendered opaque on the look's background; the Transparent row offered only for VP9 in WebM or MKV | F-EXT-VIDEO-1 |
| EC-396 | video | Auto-crop with an animation | The whole frame; a drawn crop is fixed for every frame; the line says which | F-EXT-VIDEO-1, F-EXPORT-5 |
| EC-397 | video | Cancel, a failure or a lost context mid-run | The encoder disposed, nothing saved; the scene, camera, step and frames restored; "Cancelled · nothing saved" or the failure (`struct.video.failed`, `struct.video.context-lost`) | F-EXT-VIDEO-1, F-EXPORT-7 |
| EC-398 | video | The scene changed during the run (a host's command, streamed data) | Recorded as it comes (the person cannot: the app is held); a story step that fails to apply fails the run naming the step | F-EXT-VIDEO-1 |
| EC-399 | video | A hidden page or a paused clock during the run | The held clock steps without the screen's frames: rendering goes on (slower in a background tab); settle never waits for a frame | F-EXT-VIDEO-1, EC-309 |
| EC-400 | video | A download that fails or is blocked; a large file | The file kept with Save again until ✕, the next Render or the tab closes; its size in the line | F-EXT-VIDEO-1 |
| EC-401 | video | A story with narration (audio links) | Recorded silent; the line says "Narration is not recorded" | F-EXT-VIDEO-1 |
