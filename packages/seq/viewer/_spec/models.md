# @molstar/seq-viewer: models and search

Part of the specification indexed in [README.md](README.md).

## Models

DOM-free `ReactiveModel`s on `@molstar/core/reactive`, tested in Node. Session state (the view shown, viewports, hover)
lives in them, never in the spec or its history. Time and frames are `@molstar/ui/dom`'s `DomHost`, patched in tests.

### SpecModel

`models/spec.ts`: revisions are the truth, patches derived. It holds the head commit (`SpecCommit`: the spec's immutable
`root`, its `revision`, `revisionOf(root)` (both hashes: a remark-only edit is a revision), and its parents' revisions),
a `preview` (a patch), the story `step` shown, `shown` and `model`, the static model of what is shown, by a resolver
that keeps its entries by node hash, so a patch recompiles the entries whose nodes (or the nodes they read) it changed
and a view edit keeps every data entry.

- **A source-backed system's length** (the `lengths` state the viewer passes `SpecModel`, set from `sourceLengths` over
  `StoreModel.openedCoverage` after each sync and store change): the model is derived from what is shown and the
  lengths, resolved again with the lengths the opened sources' coverages give, so such a system is laid out, its rows
  wrapped over a cyclic origin and its grids read as over inline letters (the core's `ResolveOptions.lengths`). Why the
  model, not the view: what reads a length (an item across the origin, a codon map, a grid, a block) is the model's.
- **Issues of a pending address** (`viewer.modelIssues`, a state; `model-issues.ts`, `shownModelIssues`): the model's
  issues as the viewer says them, again when the model, the store's reports or the picture's rest move; an issue of a
  pending address is not shown. `seq.resolve.length.unknown` at an annotation or a map over a system read from a source
  is held back until the source's opening settles (opened from the model's own entry, `openedCoverage`, or reported by
  the store: failed); every other issue of the model is shown as it is, `seq.resolve.system.unnamed` too. The stories'
  status line reads it beside the export's issues. Why: the code is transient while a source opens (its length arrives,
  the model is resolved again, it goes), so said then it only flashes.

- **Patches** (`applyPatch(patch, options)`): `repr/patch`'s `applyPatch` with `SeqLanguage`, its slots
  (`SeqValidateOptions`) and the checks of a change (`SeqPatchValidator`, the core's `seq.lang` checks of what the
  patch's `Changes` reach): all or nothing, one commit when it changed something (its parent the old head), nothing for
  no change. `requireBase`, `allowDangling` and `allowRebind` pass through; agents and remote channels set
  `requireBase`. Why commits: a recorded root is exact by construction, and an undo restores it.
- **A stale patch** (its `base` not the head's revision, and its `result` not the head's either) is refused
  (`repr.patch.stale`, EC-81), or, when the host opts in (`rebase`, or `edit.rebaseStale`), rebased as
  `merge3(base, current, applyPatch(base, p))` with the same options on both, the base root from `rootOf`. Conflicts
  refuse it with the conflicts and the partial merge (`seq.viewer.rebase.conflict`); an unknown base is
  `seq.viewer.rebase.base`. Why opt-in: a merge the writer did not see is a decision, not a default.
- **Recent roots**: `rootOf(revision)` is the last `revisions.keepRecent` (64) roots made or restored, then the
  history's `root(revision)`.
- **The session follows**: `beforeCommit(f)` is told each commit's `Changes` before its root is set; `AddressModel`
  rewrites the session's addresses through `changes.moved` there.
- **Whole roots** (`apply(change, { against, context })`): a document loaded or a host's own setting, one commit whose
  changes are the whole root; an equal tree is no change; another revision than `against` is `stale-revision`.
  `viewer.load` sets a new document (the view's history and what the legends held go); `viewer.update` a new version of
  the one shown (a host's description made again): the view, its zoom and history, and the legends stay; what is past a
  shorter system's end leaves the hover (`HoverModel.cut`) as the selection; a shown view it lacks is
  `seq.viewer.view.missing` until a root has it. It replaces the whole root, a person's edits included. Why: Seq\*
  cannot tell a host's change from theirs; a host that keeps them applies them to its new root itself, checked by
  `SeqPatchOptions` (repr's `applyPatch` options for a spec: the language, its slots, the `seq.lang` checks). The
  history hears it as a change outside: the earlier steps stay listed, their undo refused with the reason (`unsafe`).
  Why not kept: a step is a whole root, so an undo would bring back the host's description before; why not dropped: a
  host's stack may hold others' steps, and a refusal says why. A host whose own steps bring its description back says so
  by `isActive` (Struct\*'s port), and its undo stays.
- **Previews are patches**: `setPreview(p)` applies `p` over the root with the language's normalization and validation,
  not its own checks (interactive rates); a later call replaces it (made from the root). When the root changes it is
  applied again over the new one (a preview survives an agent's patch mid-drag), and dropped when it no longer applies
  (`seq.viewer.preview.dropped` in `issues`, or quietly: `preview.dropped`); the gesture then ends in nothing.
  `cancelPreview` (Esc) drops it; `commitPreview` applies it in full, in one batch with the preview's end: one commit or
  nothing. A move applies the patch once: what is shown is reused from `setPreview`'s result until the root or the
  preview changes. Never in the history but by its commit.
- **Story steps** (`enterStep(id)`, `leaveStep()`): navigation, no commit and no history step. What is shown is
  `step(applyPatch(root, preview))`: the core's `stateOf` over the root and the preview (a full state, the step's patch
  over it, or a delta from the step it starts `from`; the language, refs followed), cached by the revision shown and the
  step; `step` carries its `form` and its `state` (view, timing). Edits patch the root under the step and the step is
  applied again over it; one naming a node only the step makes is refused (`repr.patch.target`, its hint naming the step
  only when the step makes the target); one that sets a key the step sets too lands in the root and is reported masked
  (`seq.viewer.edit.masked`, an info in the result and `issues`). A step that no longer applies whole is shown as not
  applying (`step.applies` false, `seq.viewer.step.stale`): the ops that still apply are shown (the design: a step's
  state is what still applies, flagged), and a start it cannot reach is the core's `seq.story.step.from`; an unknown id
  is `seq.viewer.step.unknown`; a spec model with no story part (its `story` option, `StoryPart`, what the viewer gives
  when its spec lists `story`) enters none, `seq.viewer.step.none`. **While a full-state step is shown, an edit is
  refused** (`seq.viewer.step.frozen`, its hint to edit the step), a patch, a preview and a whole root alike (`apply`:
  `frozen-step`): the step does not follow the spec, so the edit would show nothing. `load` leaves the step first: a new
  document. A `view` it is asked for that the spec lacks draws nothing and is a `seq.viewer.view.missing` issue
  (`behaviorIssues`), taken back by the next load.
- **The frame slot** (`setFrame(root)`, `frame`): an animation's frame shown over what is composed, `frame(step(...))`:
  no patch, no revision, no history step; the spec's hash never moves during an animation. `undefined` leaves it. The
  viewer ends a frame that changes the spec when the head moves under it (an edit, an undo, a load): the frame was made
  from the old root and would hide the change. An agent reads `root`, with `step` beside it.
- **The history** (Ports, History): `attachHistory(port)` binds the host's history with the model as its participant (a
  history bound before is detached first) (`checkpoint()` the head, `restore(c)` a move of the head that drops a preview
  and keeps the step, `changed` the last commit an edit made, told once the edit ends well: never one it took back).
  `edit(label, work, { origin, within })` runs `work` as one host step: every patch it applies (`apply`,
  `commitPreview`) is part of it, a refusal fails it and the host restores its checkpoint; without a history it runs at
  once and a refusal moves the head back. `within`, a host's run in progress (its work runs a Seq* command), makes the
  edit part of that run: no step and no wait of its own (else the two would wait on each other). `patch(label, patches)`
  is an edit of patches in order; `patches` may be a function of the root and revision the edit runs on, so a command's
  patch is made when it runs and commands issued together each apply. `beginTurn(label, origin)` opens an agent's turn:
  its edits join one step. A patch applied outside an edit's context, with a history bound, is reported to the host
  (`outside`). Why the port: the host keeps one stack for everything, and the spec knows nothing of it.
- **The session follows every move of the head**: `beforeCommit(f)` is told a commit's changes, and on an undo, a redo,
  a restore or a rollback the moves between the two commits along the recent lineage (each recent commit's parent and
  moves: forward going to a child, inverted going back); a rebase tells theirs' moves, which `merge3` does not infer.
  Why: a session address renamed by an edit must come back with its undo.

### ViewModel

`models/view.ts`, `models/axis.ts`: the view shown (`show(address)`, the first view by default) and its resolved view; a
viewport per section, told per section (`viewport(section)`, a keyed state). Every change is written in one batch,
leaders before followers, so a listener of one section reads the others consistent; a viewport equal to the last makes
nothing and tells nothing. Beside `models/view.ts` (the moves and the publish): the scroll groups across updates
(`view-groups.ts`), the bands (`view-bands.ts`), the follows' arithmetic (`view-follow.ts`) and the history's steps
(`view-history.ts`).

- **The model it resolves over** (`model`): the spec's, or for a spec with a section of a source's complex
  (`opensComplexes`) the opened model over the store's overlay (`StoreModel.overlayOf`, the frame's one a node version;
  core's Overlay, Opened sources), keyed as the frame's overlay is: the node version and the runtimes
  (`StoreModel.runtimes`, the context's; a late extension's set them again). The view, the frame's renderer, the store's
  sync (a held unit's inline letters attached), the hover, the highlights, the describer (hover card, live region) and
  copy read it, so an update reflows the section once a version and a frame or a hover resolves nothing.
- **A viewport** is `{ start, end, top, width, pending, leader?, pieces?, scale?, y? }` (`y`: a grid's own y window):
  `[start, end)` in offsets along the axis in display order (0 at the first position shown), fractional. Why offsets: a
  section's `range`, a cyclic range over the origin, a reversed axis and collapsed pieces read like a whole system; the
  core's `positionAt`, `offsetOf`, `cellOffset` and `elementAt` convert through the pieces and the direction
  (`models/axis.ts` re-exports them: one implementation, the renderer's too). A saved session (`session()`, to come)
  stores positions, never offsets: offsets change meaning when the axis does. Navigation is in display order (a drag,
  the wheel, the pan keys, the cursor's arrows move what is on screen the way the hand or key goes, whatever the
  direction).
- **Grids**: a grid whose y moves apart from x (`movesY`: its own window, `follow_y: none`, or a section it follows)
  takes a vertical pan (`panPx`'s dy, px of its plot's height) and a zoom (about `anchorY`, an offset down y) on y too.
  A fit of a grid that follows (its moves leading) fits its leaders, x's and y's (`0` over the plot shows all of it). A
  pan stops at an axis's end, the window's width kept (a follower's pan too, when its window fits its axis): carried to
  a leader past its end, it narrowed the leader instead. Following a section, the move is carried to y's leader as a
  follower's is (`_lead`, through y's follow); its own window is kept on the section apart from x's group (`y`, absent
  when all of y shows), clamped within y, cleared by a fit, and passed to the frame (`viewports[section].y`, a
  follower's entry too); a history step (`snapshot`, `record`, `jump`) keeps it beside the groups (`ys`, by section) and
  restores it, so a y-only move is a step and back undoes it (a y that follows is kept by its leader's group). With
  `follow_y: x` y moves with x. Why: the PAE's cyclin A is a section of its own, so a scroll over the plot must move it,
  not CDK2.
- **Layouts** (the core's "Section layouts", Navigation): each move asked of a section is its layout's arithmetic
  (`SectionNav`: `pan` by a scroll's px deltas, `zoom` about a unit, `fit`, `reveal` the least move, `focus`, `step`,
  `clamp`) over its placement in the last frame (`setLayoutSource`: the viewer's frames, and the one map of layouts the
  frames draw with, so a layout navigates as it is drawn; `placed()` after each frame reads its estimates again). The
  record is read the layout's way: tracks a window; text `start` its anchor (the unit at the box's top, fractional
  within its line), `scale` its letter size (none: the preset's), `end` the lines in view's estimate; `setRange` is a
  focus (a text brings the range's first line to the top, its size kept). Before a width or a length a move is the
  intent, a window of offsets. Why the layout's: the viewer's own arithmetic was the tracks layout's, wrong in text and
  on rings. A leader's window passes a cyclic origin only where its layout `wraps` (draws a window there: a ring's;
  `NavContext.cyclic`); tracks and text keep it within the axis (their transform ends at the total). A ring no section
  follows has no window: `zoom` and `pan` on it are idle (false, the viewport kept), whether the wheel is taken staying
  the binding table's (`_idleRing`).
- **Scroll groups** (EC-113): sections on equal axes (system, length, pieces, direction) of one layout share one range;
  each keeps its own `top` and width (`viewport.groupEqualAxes`, true). Why one layout: a range is read its layout's way
  (a window, an anchor); across layouts, follow. An axis whose length is pending has no pieces: its group key holds the
  section's own `range`, so only equal ranges group.
- **Follow** (EC-113, EC-114): a follower's window is the image of its leader's window edges in display order
  (`followWindow`, the core's, the renderer's too): the leader's offsets read as positions (a break's sides as a
  window's start and end), carried along the follow path, read as offsets along the follower's own pieces in its
  direction. Each end is the continuous image of the leader's (`point` at the start; at a whole end, `projectEnd`, the
  far edge of the last place), place by place (each nucleotide of a split codon its own edge), so it moves smoothly and
  is exact at element edges; on a coding axis (`pieces: coding`, no `pad`, no `range` cutting the coding sequence) the
  follower's offsets are exactly three times the leader's positions; where an end maps nowhere (a UTR) it is the end of
  the hull of the whole positions' image (`followRange`); ends that pass each other on a linear follower (a leader range
  over the coding sequence's origin) give the hull. On a cyclic follower a range over the origin wraps: `end` passes the
  total and `pieces` is `[start, total, 0, end − total]` (`follow.cyclicArc`: `wrap`; `hull` takes the image's hull). A
  follower is clamped by `maxPxPerPosition` as a leader is. Follows chain.
- **A follower leads** (`follow.followerMoves`: `lead`): a pan, a zoom or a pinch asked of an attached follower moves
  its leader through the inverse of the forward map (each end to the leader place whose `point` image it is), so the
  follower shows what was asked and every section moves in step; the ends are read in positions (on a reversed axis an
  end moved right moved down), so with `follow` a pan of the gene moves the protein the same way on screen, and with an
  explicit `genomic` on a minus strand the other way. Where an end is in no place's image (an intron, a UTR) it takes
  the nearest image the way it moved, so a pan steps over a gap and never sticks. A pan moves the follower's image of
  the leader's window before its own clamp, so the leader keeps its width (the window a clamp widened, carried back,
  would zoom it out); one whose other end lies past every image moves the leader by the one end's step. A zoom or a
  range with an end moved outward past every image takes the leader's axis edge on that side, so a zoom out never
  stalls; inward, the leader's end stays. A zoom or a pinch acts on the window shown: past the follower's clamp, the
  leader re-centers on what the follower shows, as a leader's own zoom does. A chain leads up to its first leader,
  bounded as `canMove` is (16 follows: a cycle moves nothing). `canMove` is the leader's. Why the inverse of the forward
  map, not of the path: what the follower shows is the forward map's, so only its inverse brings back the range asked.
  `ignore` drops the move; `detach` gives the follower its own range until a fit or `attach`; a move with invalid
  arguments moves and detaches nothing. Focus and reveal by address move the leading sections as before, and the cursor
  on a follower reveals nothing unless it may detach (`reveal.cursor`).
- **Bands** (`bands`, `band(track)`, `setBand(track, band)`, `bandsOf(section)`): a band's own viewport by its track's
  address, a rows band's scroll (`bandTop`, the band's top in display rows below its pinned band, fractional, as a
  step's view declares it; the layout turns it into px), row zoom (`rowScale`, px a row) and folded clades (`folds`, by
  name: session state, the layer's `collapsed` when absent; `folds: undefined` drops them). One map, replaced on each
  change (compared by identity: a frame's key), read into each leading section's frame viewport (`viewports[s].bands`),
  so the export draws the viewer's folds and scroll. **During a story's motion** the shown frame's `bandTop` and
  `rowScale` are merged over the model's bands, the session's folds kept (`_bandsFor`); a step's bands are placed in the
  model when it is entered (top and zoom; never its folds), and the model's are where a step's motion starts. A step of
  the history keeps each band by its top row's key (`KeptBand`: the key and the fraction past it, with its zoom and
  folds), the snapshot's own field beside the groups, restored under its folds and zoom and clamped (a folded key at its
  summary row, a hidden one at the nearest row shown) through `BandRows`, what names the rows (the `rows` behavior gives
  it, `setBandRows`); with none, a band is kept as its `bandTop`. A lanes band is kept by the item at its top lane (its
  id and the fraction into the lane), restored at the lane the layer holds the item in now, clamped to its lanes; an
  item the layer no longer holds leaves the band at its `bandTop`. Why keys: a step back after rows were hidden, folded
  or reordered, or lanes packed again, lands on the same rows and items. `rowsAxis(system)`: a rows system as an axis in
  its layer's display order (Shift+click extends along it).
- **Groups** (`view-folds.ts`; `groupFolds`, `foldedGroups(section)`, `isFolded(group)`,
  `setFoldedGroups(section, ids)`): each section's folded track groups by id, session state as a band's clade folds are
  (one model of folding): absent, each group's `collapsed` (the opening state, `openingFolds`);
  `setFoldedGroups(section, undefined)` drops the session's set. One map replaced on each change, a section's set
  published in its viewport (`Viewport.groups`, compared by identity) and kept by a step of the history
  (`Snapshot.folds`), so back after a bulk fold or a reveal restores the folds with the window. Why the section's and
  not a band's: a group is a section's. A setter is a hand's move (no step); a bulk fold runs it inside `jump`. A focus
  or a reveal of items only folded groups' tracks draw (`foldedHolding`: none drawn by a track open, an authored summary
  track standing for its group) opens those groups inside its own jump; a selection or a highlight opens nothing (their
  marks show in the summary).
- **A section's fold** (`view-folds.ts`, `ViewSectionFolds`; `sectionFolds`, `isSectionFolded(section)`,
  `setSectionFolded(section, folded)`): each section folded to its line (core's "Render", Track groups, A folded
  section) or opened by the reader, session state as a group's: absent, its `folded` (the opening state);
  `setSectionFolded(section, undefined)` drops the session's. A fold set while render's groups chunk is not loaded (a
  spec with no group and no `folded`; `groupsLoaded`) loads it first (`loadGroups`) and is set when it lands, unless a
  later call for the section came between; `isSectionFolded` says so from then. Why: the frame draws a section as its
  line only with the chunk, and a frame published before it would draw the section open with nothing to redraw it.
  Published in its viewport (`Viewport.folded`, a follower's entry too: the frame reads its fold, its window its
  leader's), kept by a step of the history (`Snapshot.sectionFolds`); a setter is a hand's move. A new resolved view
  whose section's `folded` changed (a patch, an undo), or that lost the section, drops the session's fold of it; other
  edits keep it. Why session: the host owns no part of it, and a reader opens and folds as often as they scroll. **Its
  lit item** (`section-lit.ts`, lazy: loaded at the first folded section, the frame drawn again once it lands): the
  hover card's title of the item hovered, else of the item the selection was made on (a selection changed otherwise
  drops it), given to the frame (`FrameInput.lit`) for each folded section on that item's system, one record while the
  words hold.
- **History** (`jump`, `back`, `forward`, `history`): a jump (a focus, a fit, a reveal, a bookmark's or a link's move,
  the cursor's Enter) runs through `jump(move)`, which pushes the viewports it left (every group's range, a detached
  follower's among them) when it moved the view, and drops the steps forward; `same` when the view already showed it,
  `none` when nothing moved. A pan or a zoom by hand pushes nothing, so a jump after it pushes where the hand left the
  view; a step zoom (`jump(move, false)`) animates without a step and, like a move by hand, keeps the steps forward. A
  step keeps each group's offsets with its signature (its axis's system, pieces and direction, and its layout), its
  centre as a position, its letter size and its members; steps compare by offsets on equal signatures only; onto a
  changed axis or layout (a reverse, a collapse, a layout patch since) a step is restored by position, the centre and
  the zoom (a window's middle; a text's lines in view, so its anchor lands on the window's first position and a window
  on the text's lines), the letter size within one layout, the centre clamped to what is drawn (one now hidden goes to
  its break), never dropped. On a section of blocks a step keeps its ends as `{ system, position }` (core's
  `placeOfUnit`) and its signature gains the blocks' systems, directions, scales and offsets: a step over a changed
  block list (an `include`, an order, a scale) is restored by those ends (`unitOfPlace`), an end on a block no longer
  shown at the nearest shown edge; never in units. `back` returns to the last viewports left, every leading section's
  range together (followers follow; one detached since is attached again, one attached since is detached again at its
  range then; a section gone since is left out), `forward` goes again; a step to where the view is now is skipped. A new
  document (`load`) clears the history; an edit of the same spec keeps it. Bounded (`view.historyLimit`, 50; the oldest
  goes). Session state: never the spec's history (view state is not history), so undo leaves it. `jumps` moves on each
  jump, back and forward. `snapshot()` gives every group's range and band now, as a jump keeps them, and
  `record(snapshot)` pushes one taken earlier as a step (unless the view is there now): a gesture's one step, pushed
  when it ends (a navigator's far drag, of its window or its rows); `jump` pushes through it.
  `snapshot({ includes: true })` also keeps each section of blocks's `include`: a step recorded from it is never skipped
  for looking like the view now (the blocks shown differ), and a step back or forward writes the `include` again
  (`setIncludeWriter`: the viewer's `section.include`, an undo step of its own). The navigator's writes of `include` (a
  switch's click, the square's click, drag on release, resize, keys) record one such step each once they land.
  `restore(snapshot)` shows one again, no hand's move and no step: a host that brings back what it showed (an undo).
- **Home** (`hostFocus`, `focusCleared`, `dropHome`): the view before a host's focus, the first of a row, with the count
  of the hands' moves and of the steps pushed then. The focus cleared (the host link's `null`; `focus.cleared`), the
  view is restored as a step back is and the steps since go with it: Back would focus them in the host again. A move by
  hand since (a pan, a zoom, a drag, a fold, `view.fit`, back, forward, a story step) keeps the view, and the next focus
  begins a new row from there. Hands are **counted where their moves are published** (`_publish(true)`, a band's set, a
  gesture's `record`), only when something moved (by more than a rounding, 1e-6 of the window: a zoom at its closest is
  none), never read from the ranges: a resize changes a range too. No hand, though it moves the view, is what runs in
  `automatic`: a host's focus and reveal, `reveal.linked`, a scroll clamped after a layout, a motion stopped where it is
  drawn (a press during a focus's motion); so a reveal between the focus and its clear lets the home stand. A new
  document drops it (`clearHistory`). It is the ViewModel's, not the link's: a link made again over the same view still
  returns (`leaveHome`).
- **Fitted** (`fitted(section)`, a keyed state): whether the section shows all it can, so `fit` would move nothing: what
  a control showing the whole reads (Composition, The fit control). A follower's is its leaders'; a detached follower, a
  grid with a y window of its own and a ring opened by a cut are not fitted; under `navigate.acrossBlocks: stop` the
  whole of its block is. A fit of an opened ring shows every block again (`section.include`), one step of the history,
  as the ring's zoom out does.
- **The last jump** (`lastJump`, set before `jumps` moves, so a listener of `jumps` reads it):
  `{ n, kind, location?, durationMs }`, `n` the count `jumps` moves to, `kind` `focus` (an address's or a Location's,
  the cursor's Enter, a double-click on an element or a cell), `reveal`, `fit`, `zoom` (a step zoom, a grid cell's
  double-click), `move` (a navigator's or a rows rail's move, a bulk fold; a jump that names no kind), `back` or
  `forward`; `location` the Location a focus or a reveal named (`AddressModel`'s, an address resolved; a double-click's
  element extent or position), and on a step back or forward the one the jump that left the view at that step named,
  kept with the step while no hand moved the view since (a step pushed after a hand's move names none); `durationMs` is
  `view.jumpMs`. Why: `jumps` counts but says neither where nor how long; a link to a structure viewer, a story's camera
  and an analytics host read the same record.
- **A source-backed system's length** is the model's once its source opened (SpecModel, its `lengths`): the resolved
  view's axes get their pieces then, so a section on a streamed sequence is placed and its kept intent applies.
- **Placed** only with a width and a known axis length, else `pending`: a move then is kept as the intent and placed
  when it can be (EC-112). Placing clamps the range within the axis and at most `viewport.maxPxPerPosition` px a
  position. A viewport that shows the whole axis is fitted and stays so across resizes and updates. **A cyclic axis's
  viewport wraps**, leader or follower, in tracks and rings (their layouts' `wraps`; a text's anchor does not): its
  start goes round the origin and its end may pass the total, never clamped there, so a ring's window and a linear view
  pan across the origin; a follower of it shows the window over the origin as two pieces. One rule,
  `view.wraps(section)`, for the navigation, the window's drags and the input; `view.arcs(section)` reads two ends as
  the shorter arc (a ring, or a linear window over the origin now).
- **A viewport as given** (`setViewport(section, { start, end, top?, scale? })`): a leading section takes the window,
  the letter size and the top exactly, clamped as any move; no history step. What a story step's view and a motion
  stopped where it is drawn use; a follower follows and takes none.
- **Resizes** keep the zoom about the center (`viewport.onResize`: `keep-zoom`; `keep-range`); a width of 0 (hidden)
  keeps everything, so a section shown again comes back as it was (EC-112).
- **Updates** (EC-111): axes are compared by value. An equal axis keeps its range; a changed one keeps its center (as a
  position) and zoom when the new axis shows the center (a center a collapse now hides goes to its break), else fits; an
  axis that was pending carries its intent when the length arrives and the new axis starts at 0 (its offsets were
  positions from 0); a new section fits; a detached follower stays detached while its axis is equal.

### NavigatorModel

`navigator.ts` (`NavigatorModel`, `viewer.navigatorModel(id)`, `viewer.navigator(def)`): DOM-free, one a navigator (a
declared node by its id or address, or a host's definition of the same shape, never saved; its picture's own params in
`def.params`). **The contract of a navigator a host draws itself** (DOM, WebGL; public, so a rename is a recorded
break): `frame.windows` (each window's true and drawn ends, axes, positions and rows, after `draw`), `values`,
`readout`, `focused`, `cursor`, `version`, `issues`, the picture's geometry for the host's own marks
(`xRange(start, end)`, a range's x in display order whatever the direction, pieces or collapsed introns;
`positionAt(x)`; `ReadoutLinePx`, the readout's line above the picture), and the input methods `resize`, `hit`, `move`,
`down`, `up`, `click`, `doubleClick`, `wheel`, `key`, `cancel`, `leave`, `setFocus`, `focusNext`: the host maps its
events to them and draws what the frame says; every rule (geometry, floor, gestures, keys, idle, announcements) stays
the model's. Why: the model already holds every rule, tested headless; a host replacing the canvas keeps them by calling
it. Its picture is the composition's (`context.pictures`, resolved with `context.kinds`: core's "Render", Navigators,
Pictures); a host's `content` the composition lacks is the axis, said in `issues` (`seq.view.navigator.picture`, as a
declared one's is in the view's); the readout at a position is the picture's `readout` when it gives one. It holds its
picture (a core `NavigatorRenderer` over the viewer's store, theme, image cache and held domains: the view renderer's,
`viewer.renderer`), draws it over the viewer's last frame (`draw`, after each frame the viewer draws: `viewer.drawn`),
wants what it reads through a want set of its own, and holds the lit part, idle per window and axis (`windowIdle`: the
whole axis at the zoom limit, or the section cannot move; rows: every row shown), the gesture in progress, the focused
slider (`focused`) and the readout (`readout`: the window's region at rest and while it moves, else the position, the
row, a band's name under the pointer; never the viewer's hover). Its size is the host's (`resize`), each side the form's
box for the view where the host gives none. Its pointer (`move`, `down`, `up`, `click` with the platform's count,
`doubleClick`, `wheel`, `cancel`) and keys (`key`) are in its own px, carried to the bound section's display units
through the picture and run through the `navigator` behavior. A press on a window focuses its slider; a press that never
moves acts at its click (outside the window it centres there, a miniature's both axes); a miniature's body drags both
axes; a rows drag is clamped to the rows less those in view, and pushes the rows at its press when it went farther than
the rows in view (`navigator.dragStep`). Its sliders' values (`values`, `aria-valuetext` as positions on the navigator's
system and rows, `disabled` when idle) are set when the view rests (`viewer.rested`) after this part's own gesture or
key, or while the part has no focus (`setFocus`, the host's): a move made elsewhere announces nothing (the design:
noise), its value said when the focus leaves; never during a drag, never a frame. Keys while focused (one tab stop, the
windows a roving slider: PageDown and PageUp move the focus to the next and the previous window; why those: arrows, Home
and End are the slider's own, Tab the page's): arrows pan (Up and Down on rows, clamped), Shift+arrows resize about the
centre, Home and End go to the ends (jumps), Enter centres on the readout's position, `=`, `-`, `0` act on the focused
window's section; Alt+Left and Alt+Right walk the history even while the window is idle; Esc cancels a gesture. The
wheel acts as over the bound section, zooming about the window's centre, never the pointer. A navigator with a zoom
strip (core's "Render", Navigators, The zoom strip: `navigator.zoomStrip`) is one model: its height the box's and the
strip's (`zoomStrip.heightPx` more, set by the frame that brings or drops it), or a height the host fixes holding both
(the strip out of it, the context the rest: drawn again in the same call, nothing overflows); a side part (`left`,
`right`) has none; `viewer.renderSvg` passes `navigator.zoomStrip` and `navigator.direction` to the export (its
`navigator` option), so the SVG is what the parts show; its windows, grips and gestures are the zoom strip's; its
context is no target (a hit's `context`: nothing lit, the default cursor, a press no gesture, a double-click nothing),
its readout the band and position there, over the mark the region (a press there says it too, a tap's hover). **Over
blocks** (core's navigator over blocks: a genome's chromosomes): the readout names the block and the position there
(`chr17: 7,668,402`), the slider the block and the assembly (`chr17: 7,668,402–7,687,550 of GRCh38`, across blocks both
ends); the context above a zoom strip is the genome and a target: a click on another block switches to it, one on the
view's own block centres there (jumps; **Switching blocks** below); a double-click fits the block under the pointer,
from that fit the whole (`navigator.doubleClick: toggle-fit`, at the fit too, its window idle); PageDown and PageUp on
its slider are `block.next` and `block.previous` (ARIA's large step). **`navigator.switch: include`**: a click that
never moved runs `section.include` with the block under it on the bound section (on the window too; a drag keeps its
gestures; on what the section already shows alone, nothing), Home (and `showAll()`, a host's title) removes it. **The
square** (core's `SquareNavigator`: two axes over blocks × blocks): the same model draws it; a click on a cell off the
window moves each axis by the switching rule (one section on both axes: by the x block), one step; a double-click fits a
cell's pair (one section on both axes: the hull of its two blocks), again the whole; with a switch a double-click
anywhere on the square is the whole genome (every block shown: one step, none when all are shown; the clicks before it
showed their pairs, are replaced by its one step: Back returns the window before the gesture), and 0 on the focused
square the same; a click with a switch shows the cell's two blocks (in the lattice's order), every click at once (a
platform's count past 1 too: never a select first). **The square's hint** (`mount-navigator.ts`): one muted line under a
mounted square, "Drag to move · drag an edge to resize · double-click for the whole genome", wrapped to the square's
width, the last clause only with a switch (the gestures are the reader's only way to know them; made when the view
resolves a square: its blocks may land after the part is mounted); `navigator.squareHint: false` or
`mountNavigator(el, viewer, id, { hint: false })` leaves it out (a figure's, a host with its own words). A drag from a
cell off the window sweeps the x section (one section on both axes: both), the rectangle its release zooms to drawn
live, snapped to whole cells (the blocks under its ends, both included: what is drawn is what the release fits;
`SquareNavigator.snapSweep`, the behavior's `dragTo(at, from)`), tinted and outlined as the window is (the same range on
y for one section, else the y window as it is); Escape cancels it. Not built on the square: its grips and drags per
axis. **Lazy**: the square and the set's gestures are one chunk (`square-chunk.ts`, `loadSquare` through `SquareDoor`,
which the navigators part sets: `navigator.ts` holds no dynamic import, so the minimal viewer reaches no chunk of it),
loaded when a spec's view may show one (`navigators.ts` registers it with resolve's lazy kinds: the model waits), a
host's square in `settle` (the navigators part's `loaded`), and drawn when it lands otherwise. A test over a view with
lazy chunks awaits them (`loaded()` of the part, the card's chunk) before the gesture it checks: a chunk landing late
relays the headers and hides a shown card (the hover card story's flake). **The square over a set** (one section on both
axes with `navigator.switch: include`, a ring's square; `square-set.ts`, `SquareSetGesture`): its window is the blocks
the section shows (core's `setMode`), and each change writes the section's `include` once (in the lattice's order; every
block: no `include`; none: refused), one patch and one undo step. A run is one box: its body dragged moves the run along
the diagonal (by the blocks the pointer crossed along its larger offset, x or y: a drag across of 4 blocks moves it 4;
clamped to the lattice), an edge or corner resizes it (the nearest lattice edge, at least one block), drawn as a preview
while it runs (`setPreview`), written on release, Escape cancelling; the cursor `move`, `ew-resize`, `ns-resize` or
`nwse-resize`. A click on a cell shows its pair, on a name (above a column, left of a row) its block alone; Cmd or Ctrl
adds the cell's two blocks (both shown: removes them) or the name's block. A scattered set is outlined cell by cell, no
grips: a press there is a click's, and dragged it moves nothing and says so (the cursor `not-allowed`, the readout a
hint: only a run's box drags; chosen over turning the set into the run it spans, which would add blocks the reader never
picked). The keys on the focused square: arrows move the run a block (Left and Up back), Shift+arrows grow or shrink its
end; Cmd or Ctrl+arrows move the keyboard's cell (outlined in the accent, inset, while focused and a key drives it, a
press hiding it; picked again on a cell of the set when the set changes under it; over a scattered set plain arrows),
said as the readout (`chr3 × chr5`); Enter shows its pair, Cmd or Ctrl+Enter adds or removes it; Home and 0 show all
(one step); the other keys are the slider's (PageDown, PageUp: `block.next`, `block.previous`; End the view's end). The
readout over a cell names its pair, over a name its block. **Switching blocks** (`blockSwitchRange`, `block-switch.ts`;
the author, 2026-11-21, IGV's: a picked chromosome whole): from a view showing its block whole (within a pixel) the new
block whole; zoomed inside a block, the same width centred at the same relative place in the new block, clamped to its
ends; a width past the new block's length, the new block whole. One rule for a click on the navigator, `block.next` and
`block.previous`, and the square's click.

### HoverModel

`models/hover.ts`: the hover, a method and never a command (it runs per pointer move).

- **A hit** is `{ layer?, section?, system, position?, ySystem?, yPosition?, element?, extent?, target? }`; the section
  is read from the layer's address when absent, the target (`hitTarget`) from what was hit: an element is an item, a
  position a cell, neither empty space; a layer's own target wins (`row`: a rows header; `cell` with `ySystem` and
  `yPosition`: a rows or grid cell; `tree-node`; `summary-row`). The record keeps `ySystem` and `yPosition` (NaN when
  none) and `target` flat beside the rest: a hit of two axes allocates nothing. The frame's `emphasis.hover` carries
  them all (the rows layer lights a clade from a `tree-node` or `summary-row` target); what a linked section gets is the
  clade's rows as a Location (`projectedAll`), no target.
- `set(hit, owner)` copies the hit into one reused record (`current`) and moves `version`: no allocation, and nothing
  told for the same hit. An element is the same hover by its key, whatever extent object comes with it. One owner at a
  time: another owner's `set` takes it; `clear(owner)` by a stale owner does nothing (EC-141); an undefined owner is
  refused.
- **A Location** (`setLocation(loc, owner)`): a hover with no hit (a structure viewer's hover a link carries in): the
  record holds the Location as its extent with no layer, section or system, so it is drawn as a projected hover on every
  section it reaches (`projectedAll`), with no card, no words and no address; owned as a hit is (another owner's `set`
  takes it, a stale owner's clear does nothing, EC-141); an empty Location clears it; the same Location object for the
  same owner tells nothing. Why: without it a link falls back to a highlight channel's tint, which reads as a bookmark.
- **Projection** is lazy: `location()` (the extent, else the position, with the cell's y part when the hit has one: a
  grid cell is two positions, so linked sections light both) and `projected(section)` are computed when asked and kept
  for the version (and the view and model). The location is closed first (`hover.closeCodons`: a nucleotide gains its
  residue and lifts to its codon, every piece over an intron, EC-30, EC-144), then each part is carried to the section's
  system along the view's link (paths found under the copy rule, EC-25); `hover.projectLinked` false keeps only the
  parts on the section's own system. `projectedAll()` is the same for every section at once (the core's
  `projectOntoView`, one Location keyed by system), what the frame draws (Emphasis). Through a map read by region (a
  liftover) a part is carried by the store's `regions` (StoreModel), the runs held now: when the model has such a map
  (`regions.reads`) the cache is kept for the store's version too, so runs arriving carry it (else the store's moves
  drop nothing); the selection's projections (`Projector`) alike.

- **Lit at the position** (`SeqViewerOver.lights: 'position'`, a lens's): what is drawn is the position pointed at, on
  every section, and no layer's own mark; `current` and `location()` keep the item, which a click selects and the other
  viewers show whole. Why: an item is mostly longer than a lens's window, so its outline is a frame round the picture.
- **Molecules** (`describe-molecules.ts`): `molecule()` is the molecule the hover is on (a molecule's residue or atom, a
  unit of one, a chip): its address, name, class, `identifiers` and unit, computed when asked and kept for the version;
  undefined on a sequence. Why identifiers: a host's card draws a structure from a SMILES or a CCD code; no depiction
  port (one consumer, the host's card, already has what it needs). The hover's words (the card and the announcer) add a
  modified residue's component with its name (`Component: PSU (pseudouridine)`, the spec's `compound` node or the host's
  `componentNames`), its alternatives (`Components: H2U | U`), a molecule's residue by its code, an atom by its name and
  element with its residue (`Atom: O1G (O)`, `Residue: ATP 1`); a pair of a complex's links names each end's unit.

### SelectionModel and HighlightModel

`models/selection.ts`: session state as addresses and Locations, never in the spec.

- **A value** (`Emphasized`): element keys, a Location, what is drawn (the Location and the elements' extents) and the
  address it was set from; an equal value tells nothing.
- `SelectionModel.value`: the selection; the frame's selection pass draws its `shown`, and `renderSvg` passes it (its
  address when it has one, which the export resolves itself; else its Location), so the SVG shows the selection the
  canvas shows.
- **The grammar's gestures are methods** (the interaction grammar), by the hit: an item is an element (its key, drawn by
  its extent), a cell a position. `select(hit)` sets it, and clears it when it was exactly that element; nothing hit
  clears it. `extend(hit)` makes the range the anchor is in reach from the anchor to the hit on the anchor's system, the
  other ranges and elements kept (extends from one anchor replace one another; with no anchor there, a select;
  `selection.extendScope`: `selection` makes the whole selection that range). `toggle(hit)` adds or removes the element
  or the cell, keeping the rest. `add(location, anchor?)` and `subtract(location)` add positions or take them out (an
  element they cut becomes the positions left of its extent; one they miss stays an element). An add with an anchor
  moves it there; one without (an address's positions) keeps the anchor, and what an extend keeps gains what was added.
  A subtraction keeps the anchor; what an extend keeps becomes what is left less the run the anchor is in, so a part
  split off stays. `beginDrag(hit, axis, mode)`, `dragTo(position, hit?)`, `endDrag()`, `cancelDrag()`: the range
  between the two ends, whole items at the ends when it began on one and the pointer is over one, by the drag's mode:
  `replace` (the selection becomes it), `add`, `subtract` (to or from the selection the drag began with), `extend` (the
  anchor's range reaches to it; with no anchor on its system, a replace); a cancel gives back the selection, the anchor
  and what an extend keeps. The range between two ends is taken in display offsets on the hit's axis, piece by piece in
  its direction: across a collapsed break, the positions shown between the ends (`selection.acrossBreaks`: `shown`;
  `span` adds the hidden stretches, the hull). A drag over positions of no element snaps each end to the whole unit its
  position is part of (`SelectionOptions.snap`: a nucleotide's codon through the view's codon maps, a codon split by an
  intron its pieces: the intron's positions are never selected by the snap, EC-149; kept per position by `snapOfCodons`,
  so a warm move allocates nothing); a position in no codon stays its own cell. Why methods: a binding, a key and a test
  act alike, and a drag step is a call, not a command.
- **A cell of two axes** (a grid cell: `GridCell`, its x and y systems and positions) selects a rect
  (`(rect :a <x range> :b <y range>)`, core's Location): `selectCell(cell, mode)` sets a one-cell rect (`replace`; a
  click on exactly that rect clears it), the rect from the cell anchor (`extend`), or toggles the cell's rect (`toggle`:
  subtracted when inside the selection, else added); `beginRectDrag(cell, mode)`, `rectDragTo(cell)`,
  `endRectDrag(cancel?)` drag a rect in `replace`, `add`, `subtract` (rects subtract exactly: core's Location) or
  `extend` (from the cell anchor); a cancel gives back the selection. Why rects, not two ranges: a range of each axis is
  every row and column, not the block between them.
- **Drags**: a drag's work is bounded by the screen, never by what it selects. A drag-select's pointer moves are
  coalesced to the viewer's frame (`ViewerInput.applyDrag`, called by the frame before it reads the emphasis): the
  pointer's last place is hit once and the selection written once a frame, however many moves the platform sent; the
  release applies the last moves before the drag ends (one value, one history step). The frame is the viewer's draw
  scheduling (`schedule`), never a global one the host can't stop; what the applied move changes is drawn by that frame
  (no second frame asked for). Why: a pointer sends moves faster than frames, and each written value re-runs everything
  derived from the selection (its emphasis and projections, the linked sections, a host's panels). While it runs a
  drag-select hovers nothing: the hover it had goes when the pointer passes the slop, a move neither hits nor looks a
  hover up and the card hides (its readout of a grid's rect excepted: the selection's); on release the pointer's place
  is hit once more and hovered, and a frame is asked (what follows the frame, a host's SVG twin, follows the release).
  What derives from the selection is bounded by what is shown, never by the blocks the view holds (core's "Resolved
  view", Projection: indexed by system). **A held pointer costs nothing**: a frame whose pointer is where the last one
  applied it, over the same layout, hits nothing again; an end the drag was last at (the model's `dragTo` by its
  position, item, system and arc; `rectDragTo` by its cell; the `select` behavior's drags over blocks by their block and
  position), its value still standing, makes and writes nothing. A frame moving the end allocates the new value and what
  derives from it (bounded in the perf tier, a few kB; a frame of each drag kind within 4 ms in the heavy lane). Why: a
  pointer held still sends moves, and a frame's warm path allocates nothing (the allocation tier).
- **The anchor** is the range of the last element or cell set, toggled, added or dragged from, on its system (an item's
  extent there, else its cell); `set(value, anchor?)` replaces it; `clear()` drops it. With it the model keeps what an
  extend keeps: the selection less the anchor's range when the anchor was set (none after a click or a plain drag; all
  before it after an add; all but what was hit after a toggle). Why kept, not found at the extend: an extend that grew
  over another range and then shrank must give that range back.
- **An element's extent** is the hit's, kept while it is selected; one selected without a hit (by an address, then
  toggled) is resolved by `extentOf`, which the viewer gives (`locationOfResult` over what is shown).
- **Shared** (`shared()`): the same selection for a second viewer over this one's document: one value, one anchor, one
  `picked`; a cursor and a drag of its own. Retiring it leaves the first's.
- **The cursor** (`cursor`): a position on a section's system, `{ section, system, position }`, drawn on every section
  of that system; `setCursor`. A click with a position moves it there. On a section of two axes it has a row too:
  `ySystem`, `yPosition` (a data row of an alignment's rows, a grid's y position) and on rows its `part`, `cell` (the
  default) or `header` (the row's label; `position` keeps the column it left); drawn by that section's layer of two
  axes, its column marked on the other sections of the system (none while it stands on a header). A click on a cell of
  two axes sets the row (a summary row's cell its first row), on a row's label or a summary row's the header.
- **Its nodes are held**: the viewer holds the dynamic nodes the selection names (its elements' owners, its systems)
  through `StoreModel.holdSession('selection', …)` while it is selected (`selection.holdNodes`). Why: a selected
  transcript must stay when its region scrolls away.
- `HighlightModel`: named channels (`set`, `clear`, `channel(name)` a keyed state, `names` in the order first set, a
  channel cleared and set again keeping its place (a channel set on each hover never moves above the others: the draw
  order and the legend stay put), `version` moving on every change). Drawn as stripes where channels overlap (Emphasis).
  A channel's value has an optional `style` (`tint`, `band`, `outline`; `address.highlight`'s `style`) and an optional
  `color` (its own, spelled as `highlight.colors`' values: a host's that changes as it runs, over the config's) and
  `label` (its display name, the Legend part's; its channel name when unset), all kept when the spec changes, when a
  part of it goes (`withoutGone`) and carried with the channel onto every linked section; a changed style, color or
  label is a changed channel.
- **The search's channels** (Search): `search` (every hit, a tint, `highlight.colors.search`, `token:cat-3`) and
  `search-current` (the current hit, an `outline` of the same color), set by the search model alone; they draw, project
  onto linked sections and export as any channel does. The legend's channels row removing `search` (`highlight.clear`)
  runs `search.clear` (the model listens: a channel and the search never disagree); `search.clear` clears both and no
  other (EC-157). The selection is left alone: the reader's selection is not the search's (`address.select` on a hit's
  address selects it for a host that wants it).

### Emphasis

`models/projection.ts`, `viewer-emphasis.ts`: what the emphasis passes draw, one reused record set before each frame.

- **The selection** (its `shown`) and **its projection** onto the linked sections (`Projector.of`: the core's
  `projectOntoView`, only the systems it has no part on), **the cursor**, **the highlight channels** in the order first
  set (each its Location with its projection, `own` kept, and its element keys, `EmphasisHighlight.elements`: a layer of
  keyed items draws those it holds, the pairs layer its arcs and dots; its color `highlight.colors[name]`, else
  `highlight.color`, a hex literal or `token:<name>`), and **the hover** with its projection
  (`HoverModel.projectedAll`), its `ySystem` and `yPosition` copied with the rest (a grid's crosshair reads the cell's
  row; the arcs ending at either position light).
- **Projections are cached** per Location by identity while the view and the model hold (`Projector`, at most 64); the
  highlights' list is made again only when a channel, the tokens, the view or the model changed: a redraw projects
  nothing and allocates nothing in the renderer (held by the allocation tier).
- **The cursor shows once the keyboard moved it** (focus-visible: `Cursor.keyboard`, set by the `cursor` behavior's
  moves; a click places it unseen). The hover's own section is passed by address (`projected.hoverSection`), the
  selection's element keys as `elements` (a zero-length item's hairline).
- `renderSvg` passes the highlights too; the export projects the selection itself. **The hover and the cursor are
  transient**: never in an export, which shows the selection and the highlights alone.

### AddressModel

`models/address.ts` (`viewer.addresses`): addresses in the spec shown and the store's nodes now (the core's Addressing
over `overlayQueryModel` of the static model and `StoreModel.currentOverlay`, the last frame's builder's overlay without
syncing sources, with the labels of the numberings read from sources that the store holds: the core's
`withSourceNumberings`), with the `address.*` settings as bounds. The query model is kept while the model, the overlay
and the store's version are the same. A form naming a source's numbering whose labels are not in asks for its tiles
through the model's own wanter (after the resolve, never inside it), and so does a row form over an alignment's rows not
held yet (its `RowsSource`, one a model), so a link in a numbering no ruler shows, or to a row no layer read, waits and
then resolves.

- **Actions**: `focus` (each leading, movable section whose system the address has positions on, or reaches by a static
  path, shows their hull in display offsets, hidden stretches taking no width; on a cyclic axis over its whole system
  the shortest arc holding them, over the origin when that is shorter (EC-12); one move a scroll group; followers
  follow; what lies wholly in a hidden stretch moves the section to its break, centered, the zoom kept, and the outcome
  says so and names `section.collapse`: `movedToBreak`), `reveal` (nothing when shown; a pan to its center when it fits;
  else a focus), `select`, `highlightAddress` (a channel, `links.highlightChannel` by default), `hoverAddress` (the
  links' own channel, `links.hoverChannel`, EC-182: the pointer's hover is left alone), `unhover`,
  `clearHighlight(channel?)` (one channel or all). Each answers an outcome: done, the resolution's status, a message,
  its issues. `focusLocation(loc)` and `revealLocation(loc)` move to a Location as `focus` and `reveal` move to an
  address's (`moved`, `pending`, `none`); every focus and reveal names its Location to the view's last jump (ViewModel,
  History).
- **A focus that waits** (an address of a node not held, data not loaded) is kept and runs when the address resolves:
  retried on the refs' state, the store's version and its node version; another focus replaces it. One waiting on nodes
  (`waitsFor`) says them (`Waiting for T2`) and asks the first not held of its source (`models/node-seek.ts`, a lazy
  chunk loaded on the first such jump): a source that finds names (`findNames`) says where its key is, and that region
  is read through one wanter of the view's priority until the wait ends (the focus runs, is replaced or dropped), so a
  node evicted, or never read, still arrives; a source with no such key is said once a reading
  (`seq.address.node.unknown` in `issues`), the focus dropped, and a ref or a focus on it is then `missing` with that
  issue (`Its source has no T9`). The focus asks again as nodes arrive, so a node inside one that arrived (a nested
  source's) is asked then; when the first node not held cannot be asked (its source not attached, or finding no names)
  the wait's reads are let go and it waits for its data. Another waiting focus replaces it and its reads. `seeking()`
  lists the regions a wait reads now. Nothing is asked while nothing jumps: a waiting ref holds no data. A focus whose
  section is not placed yet (no width, no length) is kept as the view's intent and reported not done
  (`Kept until the view is placed`), never `Focused`; the address is the focus (`focusAddress()`) once the kept move
  lands. Before any spec is set (`SpecModel.loaded` false: the empty spec a viewer starts with) every address waits, so
  a link followed before the document arrives is kept and runs when it is set (retried with the refs' state). The record
  waits on the sections the move moved alone, and ends at another jump (a focus, back, forward) or when a new spec
  leaves the address naming nothing (`seq.address.missing`).
- **The session follows the spec**: `followMoves(changes.moved)`, called before a patch's root is set (the spec model's
  `beforeCommit`, so every commit's moves reach it), rewrites the session's addresses (selection, highlights, the
  waiting and the last focus) through moves and renames as the spec's refs are; on each new root they are resolved
  again, and one that names nothing is dropped with `seq.address.missing` in `issues`.
- **Refs**: `refs`, the spec's refs with what each names now (status, label, color, targets; a ref waiting on a node its
  source said it has none of `missing`), a new list only when an entry changed; `addRef` adds one as one patch
  (`addRefPatch`, made against the revision just read) through `SpecModel.patch`: one step of the history (a promise
  while the history runs it); a ref that would dangle is refused; `bookmarkSelection({ id?, label? })` adds one for the
  selection (its id and label made from the root the edit runs on: undefined with nothing selected).
- **Links**: `link(action, address, channel?)`, `parseLink(text)` with the `links.*` settings; `copyLink()`, the link
  (`copyLink.action`) of the selection's address, else of what the pointer is over (its element, else its position).
- **The session as addresses**: `selectionAddress()` (the address it was set from, else the shortest of what it holds),
  `setSelection(address)`; `focusAddress()` (the address last focused while no viewport moved since, else
  `shownAddress()`), `setFocus(address)`; `shownAddress()`, the region the first leading section shows as ids and forms
  (what a bookmark of the view stores, so bookmarks never chain).

### StoreModel

`models/store.ts` (`regions`: the core's `regionProjector` over the store, what hover and selection carry through a map
read by region): the viewer's one `DataStore`, made with `store.cacheBytes`, `store.inFlight`, `store.tileBins` and
timed by `DomHost` (`DomHostClock`). `sync(model, assets)` opens the static model's sources (each bound to a runtime,
and each inline access plan, of a links' ends the ones built: core's `LinkEnds`) with the store's `limits` (its
`maxRows` and `maxBytes`) and attaches them under their addresses; a source whose entry is the object it was opened from
is kept (the resolver keeps entries by hash), a changed one is opened again, one gone is detached and its issue cleared.
`detachStale(model)` does that detaching alone, at once on a model change (the viewer, before its sync), so no frame
reads an edited source's old file; the viewer syncs again when another view of the same model resolves (the plans that
view built: a ranges layer's links' ends); `openedCoverage(model, address)` is a source's coverage only when it was
opened from the model's own entry (what `sourceLengths` reads). A source that cannot be opened is an issue at its
address (`issues`), and an opened source's own `issues` (the rows a file of records left out, each with its count,
places and hint) are reported there too; a failed opening, or a coverage the store refuses (its own report), is
forgotten so the next sync tries again. Retired with its owner, the store with it.

- **Host updates**: an opened source's `changes` (core's Data, Protocol) ask a reopen for the next frame (`DomHost`'s),
  so changes inside one frame reopen once; the source is opened again from its entry and reattached in place
  (`DataStore.reattach`: nodes kept by key, tiles read again); a reopen that fails is an issue at its address and the
  reading before it stays; an earlier reopen settling after a later one is dropped. A source gone or retired stops
  listening. Why: a host edits in bursts, and the sequences follow its edit without a second source.
  - **What referred to what went**: the addresses of the nodes a reopen removed, and of the children (units) a kept node
    lost, go to the store model's `removed` option; the viewer's takes them out of the selection
    (`SelectionModel.dropGone`: elements, parts and rects on or under them, the anchor and the cursor on one) and, when
    something was, one issue at the source (`seq.viewer.selection.dropped`, info). A bookmark or a ref naming one is as
    when a patch removes that node: it resolves to nothing, said by the addresses' own issue. Why: a host's edit is
    data, not an edit of the spec; the session state follows it, the spec is not patched.
- **Session holds** (`holdSession(name, model, addresses)`): the dynamic nodes a session state names, with what they
  name (`Overlay.holds`), held in the store under the name, those it no longer names let go; retired with the model.
- **The overlay** (tier 2): `overlay(model, view, { runtimes, assets })` gives a frame the overlay of the store's
  dynamic nodes (`OverlayBuilder`: one a node version and model, the model's configuration read through it, another
  builder when the runtimes change; its version is part of the frame's key) and, when it or the view changed, syncs its
  sources (`OverlaySources`: a dynamic annotation's rows, the nested sources the view's templates reach), whose failures
  are issues here while their node is held (cleared when it opens or goes). It is a slot a view: a second viewer over
  the store takes one of its own (`overlaySlot()`, disposed with it), so two views drawn in turn keep each its overlay
  and neither closes what the other shows; an issue goes once no slot has it. A rebuilt frame's shown nodes are held
  (`holdShown`, the layout's `shown`) until a later frame no longer shows them. Why here: the store and what is attached
  to it have one owner.

### Lenses

`lens.ts` (`createLenses(of, options)`, `@molstar/seq-viewer/lens`), `lens-window.ts` (its arithmetic): small viewers
over another's document ([composition.md](composition.md), Over another viewer), each on a place of it: a **follower**
under its pointer and any number of **pins**. DOM-free, whole without a place. None unless an application makes them,
and a viewer that makes none bundles none of it.

- **Where it stands is the application's** (`LensPlace`: `kind`, `mount(lens)`, called when the lens first shows (in the
  page: first has a picture) and ended with it, `pins`, the kind of its pins, and `attach`, once with the first; the
  ready ones: composition.md, A lens). `pointer` (the default, headless too): it comes and goes. `page`: always there,
  on the first letters of the view before anything was pointed at, and kept when the pointer leaves.
- **What it follows** is the first viewer's own pointer (the `hover` behavior's owner), or any hover of it
  (`lens.follows: hover`). It writes nothing of the first's. `show(at)` puts it on a position as the pointer does, at
  once; `show(undefined)` hides it. Over an unobserved position the host keeps inert (`selection.unobserved`) nothing is
  hovered and the lens is there all the same (`input.inert`): the residue is drawn, and at a chain's few px it may be
  the one that stands for its modeled neighbours.
- **When it shows** (`pointer`): where a position is narrower than `lens.belowPx` on the first (`auto`: the renderer's
  letters threshold, so the lens and the letters are never both there), after `lens.showMs` the first time, then at once
  in that section; past the threshold it returns `lens.hysteresisPx` under it. It goes `lens.graceMs` after the pointer
  is on no place, and at once when the view under it moves, at a press, a wheel or Esc (`viewer.interrupted`), and never
  shows during a drag. The keyboard cursor's moves put it on the cursor's cell. A finger held still 400 ms shows it at
  once and moves it (`finger-hold.ts`); that touch selects and clicks nothing. Lifted, it stays where it was left
  (`left`) until the next press: a finger has no other way to pin.
- **Its picture** is resolved off the spec (core's "Render", Lens) when the section, the block, the shown tracks or the
  first's view changes, never when the window moves. `lens.picture` names one; the registry's `lens-picture` entries are
  asked by `order`, then name, before the built-in.
- **Its window** is centred on the cell and kept on the axis; on a whole circle it goes over the origin. It holds
  `positions` (`lens.positions`; `auto`: 31 at the pointer, what fits at `lens.cellPx` in the page), never so many that
  no letter fits, and at least what `lens.steadyPx` px of the first stand for. At the pointer the width follows the
  count (`width`: positions × `cellPx` and the insets, at most 80 % of the first, and the first's with the values'
  column beside it: a phone's lens ran off the page; none under 12 cells); in the page the cells take the element's
  width.
- **Pins** (`Lenses.pin()`): the follower becomes the pin as it is, its viewer kept, with its size and its tracks; a new
  follower waits for the pointer (in the page it takes the pin's place). A pin is a viewer to pan, zoom and select in.
  It is closed (`dispose`), never followed again, and closes when what it is on leaves the view. It has a `number`, the
  least free one. A pin of the page's lens is as wide as one at the pointer, about what was read.
- **One hover**: a viewer's own hover (its pointer's, a host's) is given to the rest under one owner and never sent
  back: the first gets all of it (an item whole), a lens the position; a Location with no position as it is, unless it
  covers the window. Selection and highlights are one already.
- **`current`** is the position its tracks are read at: the pointer's in it, else where a hover elsewhere reaches it,
  else the place it was put on, which is then marked by a hover of the lens's own (no highlight channel: those are the
  first's). A position out of its window is not said: nobody sees it. With `picture` (its tracks by the spec's
  addresses) it is what a column of values reads.
- **Data**: it asks for its window and one either side, again only past that: at once for what is at hand (the store's
  `isAtHand`: in memory, or held), drawn in the lens's own frame; what must be read once the window rests
  `lens.settleMs`, its row "Loading" meanwhile. Each want on its own: a remote track never holds back the letters. Why:
  a sweep over data read by region asks for none of what it crosses.
- **`values`** (`LensOptions.values`: the column's `width`, the application's `cells`; `Lenses.values` turns them on and
  off): a line a track at `current`, level with it (composition.md, A track's value).
- **Commands** of the first viewer's while there are lenses: `lens.toggle`, `lens.pin`, `lens.zoom`, `lens.close` (the
  last), `lens.close-all`. They come first, so Esc closes a pin before it clears a selection.
- `shown` is what the window holds, `end` at or before `start` over an origin; `zoomTo()` takes the first there, a jump.

## Search

`search.ts` (`SearchModel`, `viewer.search`: the `search` behavior's model, undefined when a viewer does not list it),
DOM-free; its work (`search-ops.ts`, `search-targets.ts`) a lazy chunk the first run loads, the matchers the registry's
(core's Search). One search a viewer. The library ships the model and the commands; the search box and a results list
are the application's, built on `viewer.search`, the commands, `describe(i)` and `addressOf(i)` (the Storybook's box is
built on them alone).

- **States** (read-only): `query` (`{ pattern, matcher, strands, within }`, undefined before a run and after a clear),
  `status` (`idle`, `running`, `done`, `cancelled`, `failed`), `hits` (the held hits, columnar, with their targets'
  addresses, lengths and labels), `count` (hits found, past the held ones), `complete` (false while running, past a
  bound, a system skipped, cancelled), `current` (an index, −1 for none), `issues`, `stale`. A hit's Location, address
  and words on demand (`locationOf(i)`, `addressOf(i)`, `describe(i)`), never stored a hit.
- **What is searched**: every system a letters layer of the resolved view draws, whole (not only its window), in the
  view's order (sections top to bottom, a section's blocks in order); or what `within` names: an address, or `selection`
  (the selection's Location: its parts the targets, their ranges the windows), its systems the view shows first, the
  others by address. A system whose length is not known yet is skipped and said (`seq.search.letters.failed`), never
  searched as empty.
- **A run** compiles first: a compile error (or a matcher not registered, `seq.search.matcher.missing`, no fallback) is
  the outcome's message and issue, and nothing changes; then a run in progress is cancelled and the result replaced as
  batches arrive (a later run, or a clear, makes an earlier one moot even before its chunk lands).
- **From where `next` starts**: with no current hit, the first hit at or after the start of the window of the first
  leading section showing hits (`previous`: the last before its end); then in order, round, the wrap said. Why from the
  view: on a genome "next" means next from where the reader is; the count still says "k of n".
- **Reveal through the address model**: stepping runs `AddressModel.reveal` on the hit's address (`focus: true`:
  `focus`), so every leading section showing it pans (a circle by the shortest arc, EC-12), a hit in a collapsed stretch
  lands at its break (`HiddenMessage`), one on a hidden track says `HiddenTrackMessage`; each a step of the view's
  history (Alt+Left returns). `go` on the current hit clears it (EC-161); an index outside the hits is refused, never
  clipped (EC-160).
- **Through a codon map: projected, not translated**: a protein's hits light its gene and transcripts as any highlight
  does; a protein pattern is not searched in a gene's translations, nor a DNA pattern through codons (an application's
  matcher).
- **A saved set is a ref** (`save({ id, label })`): `refs.add`'s patch with `to` the hits' addresses (a wrapped hit one
  range with `from > to` on its cyclic system, EC-10), `label` `Search: GAATTC (14)` (the strand said when every hit is
  on one: a Location holds none), id the next free `search-<n>`: one patch, one undo step (EC-162). Refused, never cut:
  past `search.maxSaved` hits (`seq.search.save.limit`), an incomplete result (`seq.search.save.incomplete`), a stale
  one (`seq.search.save.stale`: new letters since the run, the hits may have moved).
- **Results follow the spec, never re-run on their own**: a model that removes a searched system drops its hits
  (`seq.address.missing`); another entry for a searched system (its letters edited, a source reattached) marks the
  result `stale`, still drawn and said ("Search results may be out of date"), until the next run. Why: a search that
  re-runs itself moves the current hit under the reader.
- **Letters through the store** (`storeLetters`): a target's letters asked by region through a wanter of the search's
  own (as many tiles as the store asks for at once) and waited for until settled; a pending region is never read as
  empty (EC-169); a failed region, or a source not open, skips the target (`seq.search.letters.failed`).
- **Progress** is said once, after a second (`DomHost`'s clock), never per batch; a run yields a turn of the event loop
  between batches (a 0 ms `DomHost.setTimeout`, the host's like every timer: a test turns it), so it never holds a
  frame.
