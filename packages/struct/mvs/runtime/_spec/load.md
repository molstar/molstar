# Load: MVS tree → state snapshot

Each snapshot, and each frame of its animation ([animation.md](animation.md)), becomes a `State.Snapshot` that is never
committed: the snapshot manager applies it later.

## 1. Pipeline

1. **Convert** (`convertMvsToMolstar`): defaults added, URIs resolved, MVS nodes split into Molstar nodes
   (`download`/`parse`, `trajectory`/`model`/`structure`), twins condensed (`download`, `parse`, `trajectory`, `model`).
   A pure function of the MVS tree.
2. **Load** (`loadTreeVirtual`): a DFS over the Molstar tree runs the loading action of each node kind
   (`MolstarLoadingActions`) and the loading extensions, which add transforms through `UpdateTarget`; then serialize.
3. **Entry** (`molstarTreeToEntry`): camera (from `camera`/`focus` nodes), canvas props, duration. A frame keeps only
   its state tree, plus camera and canvas with `include_camera` / `include_canvas`. With no canvas attached the entry
   holds them all the same, for a canvas attached later: the camera over the default one, and only the groups of canvas
   props a document writes. The runtime does not apply them at the attach (a step shown after it does).

**Selectors** (`selectors.ts`) are checked first, in a file, a story and a document: one with a field MolViewSpec has
not selects nothing, and is told (`MVSLoadOptions.onSelectorIssue`, the document's `selectors`) with the field it means
(`chain` → `auth_asym_id`), or to take out where it is like none. In a list the other selectors stay; a primitive at
such a place is left out. A selector or place whose MolQL has a pattern that is not taken (a look ahead) is treated the
same; the page's own document (`isOwn`) may have any (`trustPatterns`). Why: the query leaves an unknown field out, so
`{ chain: 'A', residue: 132 }` was the whole structure; its known fields alone would select more than was said. A
document also says which selectors matched no atom (`empty`), of components and colors.

An animated snapshot and its frames go through the memos of §4; a snapshot without an animation does not.

## 2. Refs

`!mvs:<stringHash(parent ref without "!mvs:" + ":" + transformer id[":" + repr type])>:<n>` (`TargetManager`): the same
node gets the same ref in every snapshot and frame, so applying one updates cells instead of rebuilding them. `n` counts
refs with the same hash, in DFS order. Hashes are cached per load (`refHashCache`). `stringHash` must keep its output:
refs are in saved sessions.

**A document of an app** (§7) has refs of its own, `!mvs-document:<stringHash(name)>:<hash>:<n>` (`DocumentRefs`; the
default ones stay as they are). Why: counted refs change for every later twin when a node is put in front, and an app
puts nodes in front all the time. The hash is of the node's id and the transformer. The id is given before the load
(`document/identity.ts`), by pairing the document's nodes with those of its last load, parent by parent; a new one gets
`stringHash(parent id:key#number)`, a number no twin of the last load has.

- The **key** says what a node is, not how it looks: what the conversion condenses (`download`, `parse`, `trajectory`,
  …), its params (one node may stand for several, so no `ref`); else its `ref`, whatever it holds; without one a
  component's selector, a representation's type, a structure's params. A `model` has none: structures that show the same
  one share it, so what they are called is not its name.
- **Twins** (equal keys under one parent) are paired by what they hold: those with a child of the same `ref`; equal
  ones; the most in common (each node below counts by its digest alone and by that with all below it; one more than
  eight hold is skipped); then order. Of equal choices the one that holds what others made, then one that is there, then
  one that was removed; equal ones that all stay are paired in order, whatever they hold. Why: a twin put in front must
  not take the next one's cells, nor a removed one come back because the other changed.
- A pair made by order alone, or a twin left out so, is a **guess** of the result when it holds what others made; one
  made equal to its twin too (which of the two it was, only the order says). Without that the picture is the same
  whichever is taken, and nothing is said.

A node that makes nothing (a color, a transform) has its place under the one that does; a decorator keeps its parent's
id, so adding or removing one leaves the refs below as they are.

## 3. The virtual builder

`UpdateTarget` builds on a `VirtualStateBuilder` (nodes with ordered children, nothing to commit) that reproduces the
part of `StateBuilder` the loader uses:

- a decorator transformer is inserted between its parent and the parent's children; any other goes under the parent's
  decorator root (the end of a chain of single decorator children);
- `tag` and `dependsOn` are sorted unions; `updateState` merges;
- serialized in pre-order, children in insertion order.

`_test/virtual-state-builder.test.ts` checks it against `StateBuilder`.

**Versions** (`setParamsVersion`, `jsonHash`): a hash of the params' JSON, so equal params have equal versions and
applying a frame updates only what changed. Params of up to 256 JSON entries hash their JSON text (= `hashMurmur128o`);
larger ones hash from the hashes of their parts, cached per object for the load (`jsonHashCache`), so parts shared
between frames are hashed once. Which way is decided by the JSON content alone.

**Reuse**: a frame is serialized with `reuse = [previous frame, snapshot]`. A transform equal to the one with its ref
there (transformer, parent, tags, dependsOn, state, params as JSON) **is that object**, version included:

1. the previous frame's is compared and its equal parts shared in one walk (`shareEqualParts`);
2. otherwise the version is computed (on the shared params), and the snapshot's transform is a candidate only with the
   same version, confirmed by `jsonEqual`;
3. otherwise the transform is new, with the shared params.

Rules:

- Serialized transforms are shared between snapshots and frames: never mutate them.
- Equality is JSON equality (`jsonEqual`), not `deepEqual`: the version hashes JSON, so key order, `undefined` and
  non-finite numbers matter. Transformers with `customSerialization` are never reused (their version hashes the raw
  params, which a serialized transform does not keep).
- `shareEqualParts` takes distinct `CanonicalValues` ([animation.md](animation.md) §5) as different without walking
  them: it can only miss sharing.

## 4. Replay of unchanged subtrees

The update plan keeps unchanged MVS subtrees the same objects from frame to frame ([animation.md](animation.md) §2). Two
memos per animated snapshot (`createFrameMemos`), shared by the snapshot and its frames, use that.

**Conversion** (`convertMvsToMolstarMemo`, `MolstarConversionMemo`):

- Top nodes (`root`, `download`, `parse`, the children of `download` and `parse`) go through the rules. Below them, and
  for the root's children other than `download`, a node converts on its own (no rule or condensing applies), so it is
  memoized by MVS node, and its converted `params`/`custom` by the MVS objects.
- Each `download` under the root is converted on its own and memoized, unless it has a twin to condense with or does not
  convert to exactly one Molstar download; then the whole top part converts as one.
- The **units** are the converted subtrees memoized this way (downloads, the subtrees right below top nodes).

**Loading** (`SubtreeMemo`): loading each node inside a unit is recorded: its own inputs, the transforms its action and
the extensions added (and what each serialized to), the ref counters taken, the MVS refs mapped, the target returned,
its children's records. A record is found by position (child indices from the root; the same in every frame) and, under
the same parent target:

- the same node object → the whole subtree is replayed: refs taken again, transforms placed by the builder's rules,
  serialized as recorded;
- the same own inputs (`isOwnReplayable` kinds only) → its own transforms are replayed and its target restored; its
  children are visited one by one;
- otherwise it is loaded and recorded.

**Own inputs**: a loading action, and an extension, read only their node (kind, params, custom, ref), its children that
have no action (colors, opacity, clips, transforms, instances, primitives, tooltips, labels) and the children's kinds;
never children with an action. A new loading action must keep to this, or its kind be excluded below.

Excluded:

- `model` and `structure` (`DeepKinds`) read their whole subtree, and `model` writes the annotation ids its descendants
  read: replayed only within a whole unchanged subtree, never own-only.
- `label_from_uri` / `label_from_source` read the nearest representation, possibly a sibling's: never replayed
  (`isReusableNode`), nor a subtree containing one.
- With `include_camera` / `include_canvas`, the nodes that write the camera or canvas into the context (`focus`,
  `camera`, `canvas`, `transition`) load every frame (`isReusableNodeWithContext`).
- A node whose loading changes a transform it did not add, and the node that added it, are not replayable.
- The memo is used only with `local` extensions and a `resetContext`.

A replay that does not fit (a ref counter, a moved or changed replayed transform) throws `SubtreeReuseMismatch`; the
context is cleared (`resetContext`: `MolstarLoadingContext.reset`) and the tree loaded again without the memo.

## 5. What top nodes read from units

Top nodes load every frame; some read their whole subtree, through caches:

- `model` (`collectAnnotationReferences`) and `structure` (`collectAnnotationTooltips`, `collectInlineTooltips`,
  `collectInlineLabels`): `collectSubtree` takes the items of a unit (`context.units`) from a cache keyed by the unit
  object. An item depends only on its node, its parent (inside the unit) and annotation ids (a function of params), and
  converted subtrees are never changed. Without `context.units`, nothing is cached.
- `root`: `context.nearestReprMap` is computed on its first `get`.

## 6. Mol\*-specific `custom` keys

Mol\* reads some keys of a node's `custom` that MVS does not define, prefixed `molstar_`: on a representation
`molstar_representation_params` (merged into its type params), `molstar_color_theme_name` and
`molstar_use_default_coloring`; on the root `molstar_on_load_markdown_commands`; on a shape `molstar_mesh_params`; on a
measurement `molstar_label_digits` (exactly so many decimals; MolViewSpec's own text has up to two); on `primitives`
`molstar_measurement` (`{ kind: 'distance' | 'angle' | 'dihedral', points }`, the points as a primitive's positions):
what its children draw together where MolViewSpec has no primitive for it, read by `readPrimitives` (`primitives.ts`:
each primitive's kind, value and atoms, the text drawn there if another, and which of the node's shapes draw it, for
words about a picture) and measured there, never taken from its text; one that does not read is none; on a structure
`molstar_bond_provider` (`{ name, params? }`, `structureProps`): the structure's bond provider, a name the plugin lacks
falling back to the built-in bonds with a warning when the snapshot is applied (bond-providers plan §4.2). On a
structure also `molstar_periodic` (`periodicModelProps`): a simulation's periodic box,
`'whole' | 'box' | 'nojump' | 'off'` or `{ mode, center? }` with center `'box'`, `'polymers'` or
`{ expression, language? }`; the conversion carries it to the structure's shown `model` node (not a topology's), whose
`ModelFromTrajectory` takes it as `periodic` and `periodicCenter`. Absent: molecules whole (the plugin's default); an
unknown mode is skipped with a warning. On a `coordinates` node `molstar_boxes` (`{ url }`): a NAMD `.xsc`/`.xst` file
giving the frames their periodic boxes with origins, by step; `CoordinatesWithBoxes` fetches it behind the coordinates
and carries the node's ref. On a `canvas` node `molstar_postprocessing`, its `background` with images by address. The
conversion resolves the addresses of both against the view's as `url` params are (`mapCustomUrls`), so an `.mvsx`'s own
images are read from the archive. A key is the way in for a Mol\* feature before (or instead of) a schema field.

**Primitives between structures follow one moved after.** A place with `structure_ref` depends on the cell the
document's node became (`dependsOn`, by the document's refs), and the shapes' transform says `followsDecorators` (core ›
dependencies.md §2): what moves a structure later is a decorator under that cell, and the shape is made again of where
it is. Nothing is written in the cells, so a document written again (`dependsOn` compared: §3), an undo and a session
have nothing to point back. The places found are kept per node and per the structures they were found in
(`positionsIn`): the node's data cell, which does not follow, keeps none of its own.

A layer of a `mvs-multilayer` theme gets the data its own theme reads (`ensureCustomProperties`, given the theme's
props): a theme by name may stand among a representation's colors. One layer's data that cannot be read is a warning;
that layer draws nothing over the ones below.

## 7. A document of an app

`loadMVSDocument(plugin, data, { document })` (`load-document.ts`): one scene that an app writes again as it changes,
beside what others put into the plugin. A file and a story go through `loadMVS`, which replaces everything. Laws: a
mount of `b` is a mount of `a` and an update to `b`; the same document again changes nothing.

- **The rule: what the document says differently from its record is written, and nothing else.** Only those two are
  compared, never what is there. Why: what a person or the app changed meanwhile is theirs until the document speaks of
  it. A new color takes the place of a person's color, not of their size (Params) or their hiding.
- **The record** (`document/record.ts`) is what the document said last: its nodes with their digests, its cells (parent,
  transformer, version, flags, tags, `dependsOn`), its camera. It is a ghost cell under the root (`<prefix>said`,
  `mvs.document-said`), so history, a session and a rollback carry it with the cells it is about. It is written in an
  update's last part. Entries said again are the same objects, shared by the steps of a history. A session has it by
  index, not by ref (`customSerialization`): a third of the size. One that has not its shape is none: the document is
  written as at its first load.
- **Trust**: what is read for a document is only what it says. A cell is **as said** when its transformer is the
  document's and its params are too, both completed by the cell's own definition; of a picture, numbers and switches of
  its type may be a person's. `MVSDocumentOptions.reading` gets this test and runs the writing: a caller that reads for
  the document asks it of the cell being evaluated, and reads for any other as if there were no document. A record not
  written in this plugin (a session's) is believed about nothing that could read: a cell of it that is not as said takes
  the document's transformer, params, tags and dependencies, but for a picture's params, which a person may have
  changed. Why by content: a file writes refs, versions and records as it likes, and an update would read them with its
  own rights.
- **What a session may still do under a document's name**: nothing that reads, but its cells are there. It can put a
  structure elsewhere (a transform of its own, which stays through updates as a person's), hold the camera back (its
  record says it was said), hide cells and leave some out. An app that opens sessions of others and wants its document
  as it wrote it loads it under a new name, or empties the plugin first (`session.clear`).
- **Params** are written whole, but for a picture's, by **branch**: `colorTheme`, `sizeTheme`, any other key, each key
  of `type.params`. A branch the document says differently is written, the others are left. `type` is written whole when
  its name changed, or when somebody chose another and the document says something of it differently. A picture nobody
  touched is written whole, as all other cells: the record has a digest a branch, for the ones somebody did. Why
  pictures only: elsewhere params mean something together (a file and its format, a selection and its label).
- **It owns its cells only**, known by their refs (§2). What others added stays under its nodes: a component of the app,
  a person's transform, a measurement. What hangs on a node that goes, or depends on one, goes with it.
- **Removed by somebody**: it stays away while the document says it as before. What one removal took is one thing, with
  what hung on it and what depended on it: anything of it said differently brings all of it back. A decorator (a
  `transform`) that comes or goes above it is no difference of it.
- **Hidden by somebody**: it stays hidden, with what the document puts in it later.
- **A node is evaluated again** without a change of its params when its parent, what it depends on or its tags (the MVS
  `ref`s its dependents find it by) changed: its version gets, or loses, a `~`. So does one that failed, when its caller
  says so (`again`: its reads are another's now); one that did not goes first, with what hangs on it, and is made anew.
  Why: a download evaluated where it stands keeps what it read.
- **Structures of one load** are colored as in v5, all as the first (`State.UpdateOptions.isPublished`), so a published
  look stays; `structuresApart` tells them apart, for a scene that has none to keep.
- **No moment without a picture**: when something comes and something goes, new files are read while the old picture
  stands, the new is drawn beside it, then the old goes.
- **A node that fails** is in every result while it fails, `isNew` once, and the rest is there
  (`State.UpdateOptions.keepErrors`). It waits until the document says it differently, or `retry`. One that failed
  outside an update (an undo's read, a session's) is tried by the next: a session's open leaves a document's failed cell
  in place, for what is not there was removed by somebody.
- **A stop, or a throw**, puts its tree back; inside a transaction (`State.withinTransaction`) that does it. The canvas
  is its keeper's to take back (Struct\*'s look, with the step). An invalid document, and a story, throw before anything
  changes. Updates of one plugin run one after another.
- **The canvas** (`document/canvas.ts`): only what a `canvas` node names (the background color; the effects, fog and
  background its `custom` has). One record for all documents, `!mvs-document:canvas`: per item the value before any of
  them, and who says what, in the order said; the last shows. What nobody names any more gets the value before, unless
  somebody changed it meanwhile. A record not written in this page (a session's) is as none: what the canvas shows then
  is the value before. Its background may name an image, which no cell reads: whose it is (`MVSDocumentOptions.owners`,
  the caller's) is kept with a document's node and with the value before, and given back, with the background, as either
  is written again, by another document's update or outside any. Why: else the one who writes it back reads it. An app
  that shows a background over its own (a page's color) says its own (`MVSDocumentOptions.background`): that is what
  comes back.
- **A primitive's drawing** (`MVSShapeRepresentation3D`) takes the defaults of the node as it is now: params filled with
  the last ones' are not somebody's. Why: a text kept the edge and the place of the document before.
- **The camera** (`document/camera.ts`) moves when the document says it differently from its last load, or with
  `camera: 'apply'`. Why: a recolor must not take the view from who is looking. What comes into an empty scene is seen
  from it too. It waits for a canvas, for something drawn (a canvas keeps no camera over an empty scene) and for what it
  focuses. What was said last is kept by plugin and name, beside the tree: history does not restore the camera. The
  record's copy is for a session, whose camera is the saved one.
- **A canvas that comes later**: `applyDueMVSDocuments(plugin, owners)` writes what waits, each image as its document's.
  What waited in a session is written when its document is said again: one saved without a canvas opens without that
  color until then, for a session's record is not believed.
- **Not touched**: the snapshot list, the animation and audio, the focus, the selection. On-load markdown commands do
  not run.
