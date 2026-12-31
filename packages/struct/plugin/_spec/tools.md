# Struct\* plugin: tools and interaction

Part of the specification indexed in [README.md](README.md).

## Tools

The default spec's tool features: `shape`, `clipping`, `superposition`, `state-tree` and `move` (the Selection panel's
Move and Scene's Move… need it). None is in the minimal spec (its size bound), and each command is in the conformance
suite (its own test lists the cases). Amendments to the command table, each a small one the features need:
`shape.transform` and `shape.reset-transform` (F-MOVE-1 moves a shape: the table had `volume.transform` and
`particles.transform` only), `clipping.keep-whole { target? }` (the atoms kept: the selection by default),
`superposition.*` take `targets` (what each structure contributes) and answer a `SuperposeResult`, `state.*` accept a
selector where a ref goes.

### Tool mode

A **tool** claims the canvas's clicks while it is on (`src/features/tools/`, the `tools` feature's:
`plugin.models.tool`, `ActiveTool`: id, title, hint, level, args). A part declares its tools (`StructFeature.tools`,
`StructTool`: id, title, `hint(args)`, `status(args)` (what it has so far, live: the active tool's chip), `modes` (an
arg's values, chosen on the chip: `tool.set` again with that arg), `granularity`, and the commands it runs:
`start(args)`, `pick(target, args)`, `end(args)`); a lazy extension's are not applied at run time (said, as its labels).
Why one feature: one tool at a time whoever declares it. Why the default spec's, not the core's: the minimal plugin
declares no tool, so it carries none of this (the minimal bundle's bound); the pointer input, the bindings and the
dispose read `models.tool` as optional, and `measurement` depends on `tools`. The `tool.*` runs are a lazy chunk
(`tool-runs.ts`, plugin › Commands › Lazy).

- `tool.set { tool?, args? }` turns one on: none named, the last one on (else the first declared), its args the tool's
  last (`measurement.tool`; "Measure from here" keeps the kind); on already as asked, `changed: false`; the one on ends
  first (its `end`), then its `start` (a start that fails leaves no tool on); the tool on in another mode starts over
  without going off (its `end` is told `again`), so its chip keeps the focus, and a start that then fails or is stopped
  runs the `end` whole, whatever stopped it; a tool no part declares is `struct.tool.unknown` (`data.tools`: those
  composed). `tool.clear` ends it (nothing on: `changed: false`). `tool.pick { target }` runs its `pick` (no tool on:
  `blocked`). All `view`, unrecorded, no step; `set` and `pick` declare `queues` (a pick may make what the tool makes: a
  measurement, its own step). A tool's command runs as the tool's run does (origin, signal: inside a group, the
  group's); its failure is the run's, with its code, else `struct.tool.failed`.
- **The canvas is the tool's** while it is on (`tools.behavior.canvas`): a canvas click on something runs `tool.pick`
  with its target, whatever the modifiers, and never a double click's (the pointer input counts each click alone); the
  pointer bindings yield every canvas gesture (plugin › Events › Bindings), so a tool's clicks never change the
  selection or the focus (EC-345); a click on nothing does nothing. The target is made at the tool's level
  (`config.interaction.granularity.<granularity>`; the selection's when it names none). Escape on the canvas runs
  `tool.escape`: what the tool is doing cancelled first (its `escape`: a drag), else `tool.clear` (the first rung of the
  viewer's ladder); other surfaces keep their bindings.
- **The measure tool** (`measure`, the measurement feature's): `tool.set { tool: 'measure', args: { kind } }` (distance
  by default) starts the kind (`measurement.start`); a pick is `measurement.pick`, or after a measurement was made a
  `measurement.start { kind, from }` of the next; picks at `config.interaction.granularity.measure` (element); its modes
  are its kinds (distance, angle, dihedral, label: the chip's strip and the toolbar's menu, another kind starting
  again), its picks counting to the kind's need; its end cancels the picks made (`measurement.cancel`); a
  `measurement.cancel` from elsewhere turns the tool off too.
- **Origins**: the `tool.*` commands are not `safe`: a link never runs one (a refused run); a person, a host or a script
  (an agent) does. **Disposal**: a tool on ends first (its `end` runs), before the runner stops. Its hint: "Click two
  atoms for a distance"; its `status` the picks so far ("1 of 2 picked").

### Shapes

`shape.*` act on the `shape` nodes: a representation of a shape provider (a mesh loaded on its own, MolViewSpec
primitives) or a structure's unit cell. `set-visibility` is the eye, `update` a shallow merge into the representation's
params (an unknown key is `struct.shape.no-param`; a drag coalesces), `remove` takes the cell and the plumbing up to the
first ancestor that holds anything else (a unit cell leaves its model). `transform` and `reset-transform` write the
engine's `TransformShapeProvider` decorator under the provider, made the first time and updated after (so the
representations under the provider keep their refs); a shape with no provider (the unit cell) is
`struct.shape.not-movable`. Why: the engine's own decorator is the record, as a structure's conformation transform.

### Move

The `move` feature (in the default spec; none of it in the minimal): a model moved by hand or by numbers, through its
own transform decorator: a structure's conformation transform (`structure.transform`), a component's
(`component.transform`, `component.reset-transform`: the same decorator between the component and its representations,
v5's transform on any structure node; a representation added to a moved component goes under it: the engine's builder
applies under a node's last decorator), a shape's `TransformShapeProvider` (`shape.transform`), a volume's
`VolumeTransform` (`volume.transform`), a particle list's `TransformParticleList` (`particles.transform`). The move area
adds no state of its own: the engine's decorator is the record. Why: one record for a move by hand, by v5's transform,
by a file or a session. The definitions load at start; the runs (`area-run.ts`) and the handles (`handles.ts`, the
gizmo's transform handles) are chunks loaded by the first run and the first model shown with a canvas (plugin › Commands
› Lazy).

- **Pose** (`pose.ts`): a rigid move is a turn about the model's center as loaded, then a move,
  `M = T(position) R T(−center)`: `position` is where the center is now (Å), `rotation` the turn about it (an axis and
  degrees, read as 0–180°; no turn: about +Z, 0). What a matrix has beyond a rigid move (a scale or shear given as v5's
  matrix) is kept under a new pose. The center: a structure's boundary, a volume's grid, a list's particles; a shape's
  is known once drawn (its representation's bounds, its matrix taken back).
- **Placement** (`engine/decorators.ts`, `placementOfNode`, `writePlacement`): where a structure, a component or a
  volume is, is all its transform cells one after the other, whatever decorators stand between them, a turn about a
  point or the centroid included. The cells a MolViewSpec document made (one per `transform`) are where it was
  **loaded**; a move or a superposition writes one cell of its own after them and never theirs. So a reset or a removed
  superposition puts the model where its document has it (without one, the file's coordinates), and the document said
  again keeps the move: said elsewhere, the move goes on from there. A matrix given or read is from the file's
  coordinates; a component's from the structure as placed (its transform acts after the structure's). A document's cell
  counts as loaded whatever is in it: a move that an older build wrote into one stays, until the document says that
  transform differently. A shape's document has its transforms in the shape itself: its matrix is from there, its
  position in the scene. Why one reader: three that each looked at the first child or at matrices only took a placed
  model for one not moved.
- **What can be moved** (`move.list`: `ref`, `kind`, `label`, `pose`; read): the structures, each followed by its
  components ("Ligand of 1TQN": each moves apart from it), the shapes with a provider of their own, the volumes loaded
  on their own, the particle lists not read in tiles. Refused, said why (`struct.move.not-movable`): a kind whose
  transform command is not composed, a volume streamed for a structure (`volume.transform`'s own refusal, found by a
  structure or model above the volume; its structure named: "move the structure"; a streamed density's `density` and
  `density-channel` nodes alike, EC-102), a shape without its provider (a unit cell), a list read in tiles, a shape not
  drawn yet. Why the streamed volume: streamed density is fetched for the structure in its frame, a region at a time;
  moved apart it no longer fits, and what is fetched next is placed by the structure.
- `move.pose { ref }` (read): the pose, the center, the matrix (16 numbers, column-major: v5's).
- `move.closest { target? }` (read; the selection by default): the closest movable node holding every atom of the target
  in one structure, the smallest component holding them all, else the structure; none past one structure. Why: a ligand
  selected moves its component, not the protein (decided by the author, 2026-11-30).
- `move.set { ref, position?, rotation?, matrix? }`: a pose (what is not given stays) or v5's matrix from as loaded (not
  beside a pose); `move.nudge { ref, by?, turn? }`: a move by `by` (the scene's axes) and a turn about the center as
  placed now; `move.reset { ref }`: back to as loaded (Placement; the kind's reset, a volume's that matrix). Each writes
  through the kind's command in a group joined by the run's signal: one step; `set` and `nudge` coalesce (a drag of a
  number with a `gesture`: one step); the same place again is `changed: false`. Numbers that are not a pose (not three
  finite numbers, a zero axis, an angle not finite, a matrix not 16 numbers or beside a pose) are refused before
  anything runs (`invalid`, its `field`, `struct.move.bad-pose`).
- **The handles** (`handles.ts`, on the gizmo library as the clip handles are): Blender's move and rotate gizmo
  (`transformHandles`, no scale: the center moves in the screen's plane, an arrow slides along its axis, a square in its
  plane, a ring turns about its axis, the grey circle rolls, the area inside turns freely) at a fixed size on screen (90
  CSS px an arrow: a large model's are not off screen, a small one's not too small to grab), in the model's frame (its
  center as placed, turned as now). A drag's preview moves the model's own representations as drawn (their transient
  `previewTransform`: on the GPU, nothing rebuilt; not another kind's under it, a volume streamed for a structure), its
  release one `move.set { ref, matrix }` (one step), the canvas's frames held until the state has it (rebuilt still
  carrying the preview it would show moved twice). What the drag is on changing in the state (an undo, another edit)
  cancels it. `plugin.models.move.active` is the node they are on (`MoveTarget`: its `kind` and the commands that write
  its matrix), `dragging` while a handle is dragged; `move.start { ref }` (what `move.pose` would refuse is refused) and
  `move.end` set it, the last asked winning while the start loads its code (Loading › Lazy shows; `view`; headless the
  tool is on and nothing is drawn, as the clip tool's); a node removed clears it and ends the move tool.
- **The move tool** (`move`, plugin › Tools › Tool mode): `tool.set { tool: 'move', args: { ref } }` starts
  (`move.start`) and shows the handles while it is on; its canvas clicks are its own and do nothing, so a click on a
  handle never focuses nor selects; Escape cancels a drag first (`move.cancel-drag`), then ends it; Done or another tool
  ends it (`move.end`). Its hint: "Drag an arrow or a ring to move or turn the model".

### Clipping

A cut is a clip object (`@molstar/core/util/clip`) written into the `clip` params of the representations it cuts; the
engine's tree is the record, so a clip set by code or a file lists too. Equal objects on several representations are one
cut, addressed by its `tag` (`clip-<id>`: the `ref` of every `clipping.*` command; an untagged one is `cut-<n>`). The
engine's own "clip everything" objects are no cuts. The code (`features/clipping/`): the commands and the feature in
`index.ts`, the placement (`clipping.add`) in `add.ts`, the kept-whole part in `keep-whole.ts` (over `kept.ts`'s
layers), what they share (the cuts, the representations, the one commit a step writes) in `context.ts`.

- **Shapes**: a plane, a sphere (an ellipsoid: its three sizes the scale's, turned by its rotation; round when placed),
  a box, a cylinder (elliptic: its diameters the scale's x and z, its height y; round when placed), a cone (round: its
  half angle alone). Why: the shaders cut so, so a scale set by code or a file cut another volume than was drawn.
- `clipping.add { target?, node?, everything?, types?, keepWhole?, params? }`: placed from the target's atoms (`node`:
  the representations under a node, a volume's too; `everything` or no target: every one; `types` narrows them) seen
  from the camera (`config.clipping.placement`): a sphere or a box around a small target with room, a window toward the
  viewer into a large one, a plane through the center facing the camera, a cylinder a shaft along the view. The same cut
  again (within `config.clipping.sameWithin`) returns the existing, `changed: false`. `keepWhole` keeps the target's
  atoms whole against it (a node or everything: nothing kept, said). A representation at the engine's 16 clip objects is
  `struct.clipping.full`. `place` makes a cut that keeps a part (inverted: what is outside is cut away): `slab` a box
  through the target's center facing the viewer, as deep as a small target and its room (else `placement.slab`), as wide
  as everything drawn from there; `around` a sphere on the target reaching `placement.around` past it (a ligand's
  pocket; `params.shape` another closed shape there, a box, a cylinder or a cone, sized as the sphere; a plane has no
  inside: `struct.clipping.bad-params`). A slab's `params.shape` other than a box is `struct.clipping.bad-params`; the
  other params apply over the placed cut (`invert: false` makes a slab cut its slice away). `drawn { from, to }` (the
  press and the release of a view's draw gesture, CSS px of the canvas; `draw.ts`) places a cut of `params.shape` drawn
  on the view: its depth the engine's depth pick under the press (`asyncIdentify`'s position: the nearest drawn surface
  there, what `scene.pick` reports), else a camera-facing plane through the middle of what is drawn; in the camera's
  frame there a box is the rectangle extruded along the view `placement.slab` deep, a sphere the press and the drag's
  radius, a cylinder a shaft along the view through everything, a cone opening toward the viewer from the press (each
  keeping its inside, as the gesture's outline shows), a plane the dragged line with the view direction (the side its
  normal points to cut away); the other params apply over it; one step. No view attached: `struct.view.none`. `around`
  with `everything`, or with no target nor node, is refused (`invalid`, why: it would keep everything). The commands
  need something loaded, a structure or a volume (their own `when`, not `loaded-structure`: a map loaded alone is cut,
  Clip this… on its row); nothing loaded, `blocked` (`struct.command.nothing-loaded`). Why one box for a slab: one cut,
  one row, its depth one knob; two planes would be two rows that move apart.
- `params` (`CutParams`, also `.update`'s, only what is given changes): `shape`, `invert`, `position`, `normal` (turned
  there by the shortest turn from where the axis points, so the other axes turn little; `direction` its older name),
  `rotation` (axis and degrees), `twist` (about the axis, after `normal`, measured on the local +X), `scale` (three
  sizes), `size` (every size at once), `angle` (a cone's, 1–89°), `representations`. Vectors are three finite numbers (a
  size positive, a direction not of length 0), angles finite: else `struct.clipping.bad-params` with its `field`.
  Another shape keeps place, direction, twist, the three sizes and the flip; from a plane or a cone it is sized from
  what it cuts.
- `.apply { ref, representations, on }`: the cut on or off those representations, one step; never off every one
  (`struct.clipping.last-representation`: remove it instead). `.update`'s `representations` is the whole set at once.
- `.representations { target? }` (a read): what a cut can be on, each its ref, type, name ("Cartoon of Polymer"; a
  measurement named once with its value, "Distance 3.81 Å", never "Distance of Distance") and its type's name as the
  registry gives it (`typeLabel`, "Cartoon": a view lists types by it, never by the id), of the target's structures
  (none: every one). `.get-settings` (a read) answers the settings: a view refreshing after each step never closes a
  gesture, as a commit would.
- `.list` (`CutInfo`: ref, its number, label, shape, flip, position, normal, twist, scale, a cone's angle, its
  representations, drawn, the atoms kept); `.remove`, `.clear`.
- `.settings` and `.show-cut` declare `coalesce`: a slider's drag (a gesture) is one step.
- `.settings { variant?, solidSurface?, fadeNormal?, ghost?, ghostColor?, ghostOpacity?, ghostEdgeOpacity?, ghostResolution? }`
  answers the settings (`ClipSettings`; nothing new: `changed: false`). The variant (pixel: through, pixel by pixel;
  instance: whole copies left out by their center) is one for the scene: the look's component options and every cut
  representation's own clip, which the options leave; a cut written takes it. Why: the engine keeps it per
  representation, so a per-cut choice would change the other cuts on the same representations. The solid surface is the
  look's default (a representation with its own keeps it). The ghost (what the cuts remove as a faint tint and its
  edges) is the canvas look's `clipping.ghost`: its look kept while it is off, with the look's undo and session. The
  arrow's fade (`fadeNormal`, off: the handles' arrow always drawn) is the area's own state (`models.clipping`): a
  checkpoint level and the engine's custom state `struct:clipping`, so Undo and a snapshot keep it.
- `.keep-whole { ref, on, target? }`: the target's atoms are written into the representation's clipping layer with the
  cut's bit (the object's index; the engine has six groups: past them `struct.clipping.cannot-keep`); `.release` clears
  the cut's bit. A removed cut moves the later bits down (`afterRemoval`), so a layer keeps meaning its own cut.
- `.show-cut { ref, on, options? }` draws the cut as the engine's clip volumes shape (translucent walls and solid edges;
  `options`: walls, edges, their colors, the walls' opacity, the edges' width, a plane's and a cone's extent 0.25–4×,
  checked as the shape's params; `CutInfo.drawing`) under its first representation, one drawing a cut (by its tag: drawn
  again, its options change in place); a `clipping.*` run that takes the cut off that representation draws it again
  under the next with its options, in the same step (redrawn outside a step, an undo would leave two). It is a `shape`
  node, never cut.

- **Handles** (`handles.ts`, `handles-geometry.ts`): the active cut's, on the gizmo library
  (`@molstar/graphics/util/gizmo`): its controller draws, hovers, drags, previews, commits and cancels; the clipping
  binding makes a cut a pose (position, rotation, scale; a cone's angle its own gesture on its base rim), previews on
  the live representations outside the state, and commits a release as one `clipping.update` of the cut by its tag with
  only what the drag changed (`dragParams`): one step, one undo back. What a drag is on changing in the state (an undo,
  another edit) cancels it. Each handle says what a drag does (move, slide, plane, rotate, roll, turn, scale, faces);
  the shape's handles at the scene's scale (a box's edges, corners and face knobs; an ellipsoid's sections, tips and
  octant knobs; a cylinder's rims, side and cap knobs; a cone's base rim), the move and turn handles at 90 CSS pixels,
  by shape (a plane: its normal's slide, its two rings; a round cylinder and a cone no ring about their axis). The arrow
  fades toward the viewer only with `fadeNormal`.
- **The draw tool** (`clip-draw`, plugin › Tools › Tool mode): armed by a view's Draw with `{ shape, add }` (what
  `clipping.add` takes besides `drawn`); the view draws the gesture over the canvas and its release runs `clipping.add`
  with `drawn`; its canvas clicks are its own and do nothing; Escape ends it. Its hint names the drag for the shape.
- **The clip tool** (`clip`, plugin › Tools › Tool mode): `tool.set { tool: 'clip', args: { ref } }` makes the cut
  active (`clipping.handles { ref }`, a view: `models.clipping.active`) and shows its handles while it is on; its canvas
  clicks are its own and do nothing, so a drag's click never focuses nor selects; Esc, Done or another tool hides them;
  Escape during a drag cancels the drag only (the tool's `escape`: `clipping.cancel-drag`), a second ends the tool. A
  release that changes nothing (`clipping.update` Unchanged) is not taken: the handles put the cut back; a cone's rim is
  its `angle`. Without a canvas (headless) the tool is on and nothing is drawn; a canvas attached later draws them. A
  cut removed (an undo) takes its handles and the clip tool with it (`tool.clear`); a redo leaves the tool off (a tool
  coming back on its own would claim the canvas unasked). Why a tool: the handles claim the canvas's clicks the way
  every tool does, and the active tool's chip says so. The handles' body (the cut's translucent walls) and a drag's
  ghosts are the controller's: they go with the handles. A view ends the tool when its editor hides (the viewer's
  Clipping section: the handles live with it); the cut stays.

### Superposition

Each method superposes structures onto the reference (the first loaded, or `reference`) with the engine's algorithms
(`alignAndSuperpose`, `tmAlign`, `superposeLigandsByMccs`, the SIFTS mapping, `superpose`: with the runs in `run.ts`, a
chunk loaded at the first run; `superposition.list` and what reads the record, `record.ts`, are not in it: the panel
reads the list after every step, offline too) and writes one conformation transform per structure in one step, tagged
with what it was superposed onto, how and the RMSD (the tree is the record: undo, sessions). The positions are the
structures as in their files, so the result is the reference's own transform composed with it, and the same inputs give
the same transform: "already so", `changed: false`. What a structure contributes is its `targets` entry, else its
selection, else all of its polymer (a selection with no polymer, a ligand picked for something else, is passed over by
chains and TM-align and `warnings` says so; a `targets` entry is refused). **Of several chains the pair that aligns best
is taken** (`chains.ts`: each sequence once, by its chain with the most residues seen, the first of those alike;
proteins with proteins, nucleic acids with nucleic acids), said in the result's `chains` and the message: by the first
of each file, 1TUP's DNA was laid on 2OCJ's protein. A selection of several is refused, as it names them; a target that
names one is that one. Why it cannot is `struct.superposition.unusable` (no polymer, not one chain, fewer than
`config.superposition.minAtoms`, no mapping, unequal counts). `by-atoms` takes `atoms`, each structure's targets in the
order given (the picks: v5's one-atom history entries, paired in that order, never merged), else `target` in every
structure it selects in; the first of `atoms` leads unless `reference` names one. `by-database` leaves out the
structures with no SIFTS mapping and says so in `warnings`. `superposition.list` is the structures a superposition
moved, known by their own transform and its tags, so none is lost when a document or a person moves it on. `fits` says
whether each still lies on its reference as it was put: the record holds where both were, and what the reference moved
since is carried on, so the two moved alike still fit; false, its RMSD is of then. `superposition.measure` (a read, `by`
a method) is the same measuring with nothing written: each structure's matrix onto the reference, both as loaded, with
the RMSD, the count and the TM-score. It reads its arguments alone, never the selection: a structure without a target
gives all of its polymer. The five that move are it, then written. **Two RMSDs**: over all pairs, and `pruned` by
ChimeraX's rule (`prune.ts`: in rounds the fewer of 10 % of all pairs or half of those over 2 Å dropped and the fit made
again, until none is over 2 Å): the one a paper quotes. `fit` says which places the structure, `all` by default,
`pruned` for ChimeraX's `matchmaker` and a page's `superpose`; `rmsd` is over all pairs as they lie then. Both are said
wherever one is (`rmsdWords`: "RMSD 0.42 Å over 193 of 196, 0.97 Å over all") and kept in the record (a tag of its own;
a session without it has the one number). A TM-score is by the reference's length, `tmScoreOwn` by the moved one's.
Pairs that lie on one point or line are refused: any turn about it fits as well. A target's text that names no structure
is of the one it is given for, whichever are current. `.remove` puts one (or every) structure back where it was loaded
(Move › Placement), a later move of it too, and drops the record. One put back by `move.reset` is not listed. A run's
message ends with its first warning and how many more there are: nobody sees what only a result holds.

### State tree

`plugin.models.stateTree` is the engine's whole node tree as rows in tree order (`StateNode`: ref, parent, depth, kind,
label, description, typeClass, transformer, tags, status, error, hidden, collapsed, ghost, children), read on demand and
cached by the engine's write (`get(ref)` a map read; `has(ref)` off the engine's cells, no list made); `failed` counts
failed cells. Why one model and not `models.cells`: the selectors and the page read the same rows. A selector selects
over it: a list by `,`; a space (any ancestor) or `>` (the parent, decorators looked through) chain simple selectors; a
simple selector is a kind (`structure`, `representation`, …, `cell` for plumbing), `*`, `#ref`,
`[label|transformer|ref|kind|tag = *= ^= $= value]` (`=` exact, the others ignoring case) and `:hidden`, `:visible`,
`:failed`, `:decorator`. A malformed one is `struct.state.bad-selector` naming where.

`state.get` reads a node with its params and the actions it offers (or every node); `.update { ref, path?, params }`
writes at the dotted `path` (the value whole there) or merges into the params, coalescing a slider by `ref` + `path`; a
failed cell is never updated (`struct.state.failed-cell`, the cell keeps its values), and an update whose values make
the cell fail is put back. `force: true` retries a failed cell and is no step (`changed: false`: a `changed` run is a
step, and a retry is nothing the person edited; the message says whether it ran or failed again): the cell and what hung
from it are added again with a new version. `.apply`, `.run-action` (by the action's name), `.remove`. A `ref` is a ref
or a selector that matches one node: none is `struct.state.not-found`, several `struct.state.ambiguous` listing them in
`data.matches`. `.set-visibility { selector }` acts on every match as one step. `root` is the tree's root where a node
is applied to. The fields that name nodes say what they take (`Node`: a ref or a selector of one; `Nodes`: a selector;
`Parent`: `root` too), so the command menu's forms and a program read the same rule.

What the state tree page reads besides: `state.applicable { parent }` (the actions and the transformers that apply under
a node or `root`, each `{ id, name, description? }`, by name), `state.read-params { ref, transformer? | action? }` (a
form's `definition` and `values`: the node's own, or what applying or running under it would take, at their defaults),
`state.set-collapsed { ref, collapsed }` (the cell's `cell:collapsed`, saved with the session; `view`, no step: a fold
is not an edit, and a flag write keeps the tree's identity, so the runner's revision does not see it; the conformance
suite's document leaves it out too). **Actions** are v5's (Download Structure, Download Density, Download File, Open
Files, Load Trajectory, Custom Model and Structure Properties, the volume streaming's Init and Boxify, Assign Volume
Colors: `v5-actions.ts`), registered on the engine's state with the lazy part (`parts.ts`: what applies, the forms, the
lookups of `.apply` and `.run-action`), loaded at the first run that needs it; a failed load is not kept. Why: v5's
state tree offered them, and they stay usable there. **Origins**: `.run-action` runs for the person, the host and a
script only (`struct.data.origin-refused`, as `data.run-action`: an action reads around the read policy and
`config.data`); for other origins `.applicable` lists no actions and `.read-params { action }` is refused.
`state.apply`'s reads are judged by its run's origin (the engine's assets). **Params**: `.apply`'s and `.run-action`'s
`params` are checked against the definition (`invalid`, `struct.state.bad-params`: an unknown key, a wrong type) and
normalized over its defaults.

## Interaction

One hover target for every surface (`src/models/hover.ts`, the `hover` feature: `plugin.models.hover`,
`plugin.models.highlight`, the label registry, the `hover.*` and `highlight.*` commands, all `transient`, `safe`, never
a step). The canvas's hover reaches it through the pointer input (plugin › Events › Pointer); a surface without a canvas
pointer (a scene row, the sequence band, a plot's crosshair) or a host sets it with
`hover.set { target | null, surface? }` (`surface` default `command`); `hover.clear { surface? }` leaves one or all. A
given target is lit in every structure it reads in, as a channel's (its label and place are the first's). Headless the
pipeline is the same below the pick, so it is tested in Node. The minimal spec has no `hover` feature: no hover model,
no hover events. Why: every surface reads one state; a surface never lights another directly.

- **Per surface and view, written in place**: `on(surface, viewId?)` is that surface's state, `current` the last
  surface's (none once it leaves). A hover is one object per surface, its `target`, `lines` and `label` made when read
  and kept until the next change; the state is told on each change with the same object. A canvas move is compared with
  the current one at the hover level by indices (structure, unit or model, residue or atom index), so a move within the
  residue changes nothing. A bond is keyed by its first bond's two atoms and, once it changed, taken as its atoms (v5's
  conversion; a click's too). A pick's target is exact atoms (`bundle`, `structureHash`) of its structure's scene ref.
- **Other picks**: a pick that is not atoms (a volume, an isosurface, a cell, a shape, a particle, any other kind) is
  the hover's `engineLoci`, as the engine gave it (compared by the engine's equality): no target; lit on the canvas as
  it is; labelled in the engine's words for any loci (v5's label manager's default, `lociLabel`), its parts a line each
  (every non-atom label is its maker's markup, v5's HTML: its breaks are parts, its tags dropped, plain text after), a
  volume's value at the point under the pointer beside them (in the picked instance's frame; a move over the same loci
  is a new hover for a volume, its value moved, and nothing for any other kind). A click on one runs no binding (v5's:
  nothing, or its link), never a click on nothing. Why: the author's "no hover label on volumes".
- **Order**: the state first, then `current`, then the `hover` channel, then the event (plugin › Events).
- **One set of lines a hover**: the event and the state share the slot's lines while it holds that hover, so a provider
  runs once a hover, however many read it (the budget counts hovers, not reads).
- **The scene's structures**: after each engine update, a hover of a structure no longer in the scene leaves (a pick by
  its structure, a given target by its refs), and so do the channels' and marks' targets naming a ref no longer there;
  the pointer input forgets its last click (no double click across a removal). Why: nothing lights or labels atoms that
  are gone; an undo that removes a structure clears what named it.
- **One hover sink**: the feature registers with the pointer input (`ctx.input.registerHover(sink, owner)`: its hover
  and a target's label; a registration's `dispose` removes only its own); a second is refused, said
  (`struct.pointer.hover-taken`).
- **Particles** (`HoverState.particle`, a provider's `particleLine`): not built (the particle lists' lane).

### Pick

`scene.pick { point | ray, granularity?, view? }` (the scene feature's lazy command, its code `pick.ts`; a `read`, safe,
unrecorded; the label the hover's registry's when composed, else empty): what is under a point (CSS px from the view's
top-left) or along a ray, read through the attached canvas's pick pass (`asyncIdentify`, every backend), as exact atoms
at the level (`config.interaction.granularity.hover` by default; a bond's are its two), or as the `part` of a volume, a
shape or a particle list with its `kind` (what `selection.set { part }` takes), with its label as text and where it hit;
`null` for empty space, for a part of no scene node, for what a hidden representation still holds in the pick buffer,
and for atoms its transparency layers make fully transparent (a hide; the last layer over them wins). Exactly one of
`point` and `ray` (`invalid`); no view `blocked` (`struct.view.none`); another view `struct.view.not-found`. Why a
command: a view's own pick (the measure tool's, a plot's) and a host's ask the same pass the pointer does, headless in a
test.

### Channels

`plugin.models.highlight`: `channels` (a map by channel; `hover` read live from the hover model, the others set by
`highlight.set { channel, target }`, cleared by `highlight.clear { channel? }`) and `marks` (by owner:
`highlight.mark { owner, target, tone?, dim?, name? }` (`name`: what the owner calls the range, "Aligned range"), one
mark per tone, a new one of a tone replacing it; `highlight.unmark { owner, target? }`). A channel is written only when
its target changes (`changed: false` otherwise). 2D surfaces light rows from both, each channel's color the theme's.
**Marks are their own channel in 3D**, drawn always while their owner has them, under the one highlight: each tone a
marker bit of its own (the engine's bits 8 primary and 4 secondary, `MarkerAction.MarkPrimary`, `MarkSecondary`;
`LociHighlightManager.markTone`, cleared by `clearMarkTones` and `Clear`), so a hover (bit 1) comes and goes over them
and a selection (bit 2) is drawn as today; precedence hover > select > primary > secondary, and where both tones share a
residue the primary wins (one color a residue, as the plot's outline is the primary's). Why: the author kept the box's
ranges visible while pointing at the plot or a residue ("Yes, keep them"). The tones are one source, the look's (Canvas
› Look and device: `marking.markPrimaryColor` and `markSecondaryColor`, beside the highlight and select colors, in the
same settings form, saved with the look and undone with it; the engine's defaults `#c026d3` fuchsia and `#8d6e63` brown
(the app's secondary `#e5001a`: the brown read olive over pLDDT's bands), a host's through `config.canvas.lookDefaults`;
a look saved before them reads the defaults, `markTonesOf`; why the look: the author asked for the colors to be
configurable as the highlight's are; defaults: apart from what they are drawn over and beside, pLDDT's four bands, the
highlight's pink, the select's green and the PAE heat map's greens, by at least 47 ΔE76, each 3.5:1 or more against both
themes' backgrounds; why: a yellow and an orange read as pLDDT's low and very low bands on an AlphaFold model; in 3D a
tone is mixed in at the highlight's strength, 0.3, so over pLDDT's blues the secondary reads a muted grey-green, the
primary a violet): the canvas feature writes them to the renderer (`markPrimaryColor`, `markSecondaryColor`, look props)
with the rest of the look; the PAE plot (its outline, diagonal segments, bars and swatches) and the band (its marks'
channels, Sequence › Link) read `CanvasModel.markTones(view?)`, told only when a tone changes, so they follow a look
change. **In 3D one highlight**: the channel of the highest priority (`config.interaction.channels.<name>.priority`:
hover 50, link 45, preview 40, measurement 35, search 30) draws it, written to the engine's highlight manager (drawn on
the attached canvas through the bridge's mark provider, plugin › Engine bridge; on a view attached again every highlight
on the canvas is cleared and what wins written, as a hover cleared while detached reached no canvas) once a microtask
(however many changes came; a settle source while pending) and only when what wins changed: its kind, name and version,
or the scene (an engine update redraws, an undo and a redo too); the marks likewise when they or the scene changed. The
comparison reads numbers and names; a hover's pick goes to the engine as it gave it, with the hover level as the
highlight's granularity (the engine makes the level's atoms). Selection is not a channel (plugin › Selection).

### Granularity

The level a pick is made a target at, per gesture: `config.interaction.granularity.hover`, `select` (the selection
model's level when composed, its toolbar's), `focus`, `measure` (residue, residue, residue, element). **The picking
level is one** (v5's): the hover and the canvas's clicks take the selection model's level when composed (the toolbar's
menu, `selection.set-granularity`), and so does the context menu's pick (`scene.pick` without a `granularity`);
`granularity.hover` is the hover's (and the menu's) level without a Selection feature. Decided over a host switch
(`levelSets`): one level, as v5's; a host wanting another hover level composes no Selection or passes `granularity`.
Why: a chosen Chain that highlights a residue tells the person a click selects a residue. **All instances**
(`element-instances`, `residue-instances`, `chain-instances`: v5's) are the level in every instance (symmetry operator)
of the structure, the engine's instance levels. Secondary structure is a residue until the engine has the level. A
coarse level the hover compares by its unit or model (a move inside it can count as a new target: a label more, never a
wrong one).

- **A pick is of the scene's structure**: the canvas picks what a representation draws, a component's substructure (or
  the structure under its conformation transform); its target names the topmost structure cell (the engine's
  substructure-parent map) and its atoms are remapped onto that structure before the level is applied, as the engine
  normalizes (`onScene`); the hover's atoms and its label's too, so a structure or model level counts the whole
  structure. Why: a target of the component's own structure resolves to nothing in the scene (the click's `not-found`).

### Labels

One registry (`src/models/hover-labels.ts`): each composed part's `StructFeature.labels` in the composed order, highest
`priority` first (`config.interaction.labels.priority` by id over a provider's own), the engine's label manager as one
provider below them (`engine.labels`, `text`: the engine puts names in its markup unescaped, so its own tags are dropped
and the rest shown as written) until its providers are ported. The core's (`src/features/hover/labels.ts`):
`core.element` (an atom: its name, alt id, element), `core.residue` (its name and number in `config.targets.numbering`,
where the author's number and the place in the sequence differ, which it is and the other, each named ("MET 23 author ·
1 sequence"), else one number: EC-327; the words `NumberingWords`, the lens's and the band's screen-reader words' too,
never mmCIF's "label", which says nothing to who does not know the format; several in the selection's words, "A 23–34 ·
12 residues"), `core.chain` (the chain in the numbering and its other id where they differ, "Chain A · C in the file",
"Chain C · A by the author": a chain is in no sequence, so not the numbers' words; the entity's description),
`core.structure` (entry, model, operator; muted).

- **Two names on a row** (`residueNames`, `chainNames`, `inRow`, `selection/words.ts`, the one place both are put in
  words): Measure's points, Scene's entities and a focus have the same words short, the other in brackets: "ARG 111 [108
  sequence]", "HEM 508 | A [B in the file]". The sequence inspector's chains go by the id on their strip: "C [A by the
  author]". The engine's `lociLabel` (the classic UI) keeps v5's.
- **A line says its format**: `text` (default), `html` (inline markup: `b`, `strong`, `i`, `em`, `sub`, `sup`, `small`,
  `br` only, the data escaped with `escapeHtml`), `markdown`. The viewer shows every line as its text. A format left out
  of `config.interaction.labels.formats` is shown as its text (`lineText`: tags dropped, references decoded). `label` is
  the lines as text, one a line.
- **A group's lines merge** into one ("Validation: clash; outlier"), at the first's place, a warning when one is.
- **Bounded**: lines are made for the hovered target only, when read; a provider past
  `config.interaction.labels.budgetMs` (2, timed on the clock port's `now`: a test's `manualClock({ now: 'frame' })`
  times nothing) three hovers in a row is off for the session (`struct.label.slow`, once), one marked `core` never. A
  line that was made is shown, however late: its time is spent, and dropping it lost the residue's name from a page's
  first click on a busy machine; one that throws is left out (`struct.label.threw`, once). A provider marked `core` is
  read at once; a view reads the others after `config.interaction.labels.delayMs.extensions` (120 ms) of rest and cuts
  as it lays out. The core's take under 0.1 ms for a residue (heavy lane, `features/hover/_test/hover.test.ts`).
- **Shared with Seq\***: a residue's lines come from this registry (the structure link asks it), so the card and the 3D
  label never disagree.
