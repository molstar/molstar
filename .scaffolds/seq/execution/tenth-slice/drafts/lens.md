# The lens: a small second viewer over the same data, following a position in the first

<!-- A draft of the audit's LENS lane, 2026-12-24; agreed the same day on the mock
     ("otherwise looks good and we can build this", the author). Read against packages/seq at cf97bca87. "Measured" is a
     scratch script on the built libraries (core/lib of 2026-12-19, node 26, no DOM, no drawing): a layout's cost only. -->

## Intent

A person looking at a whole chain, complex, plasmid or genome sees, beside the pointer, the residues (or features) under
it large enough to read, without zooming and losing the overview. A host turns it on with one call and says where it stands, chooses what it
shows with a setting, or gives its own picture. It works on any layout that can say what is under a point: tracks,
blocks, rows, grids, rings.

The second half is the way back: a view zoomed by a focus returns when the focus is cleared, and one visible control
shows the whole again. The lens removes many zooms; the reset undoes the ones made.

**It is Seq\*'s own, usable by anyone.** A product that is not Struct\*, has no Mol\* shell and no Mol\* theme takes the lens
with one entry and a few lines, and nothing in it names a structure or a viewer app. Two ways in: over a Seq\* view (`createLenses`), and over an overview drawn by something else (the host says where the pointer is by `Lens.show`, gives
the data as a spec, and gets the picture). The second is **Provisional**: what it loads and how small its entry can be are
found out by the mock.

The library's part is the model, the picture contract, the default pictures and the surface. When it is on and where its
settings are shown is the application's.

## Precedents

- No sequence or feature viewer with such a lens was found (Nightingale's and ProtVista's code, IGV, JBrowse, AliView: looked
  for, not ruled out). It is a new idea here, judged on its mock.
- Interactive lenses, a survey (Tominski et al. 2017, doi 10.1111/cgf.12871): taken, a lens is a selection (which data),
  a function (how it is shown) and a join (how it sits on the view), three separate choices here (window, picture,
  place); not taken, in-place distortion.
- Jalview's overview window (jalview.org/help/html/features/overview.html): the inverse, the whole small beside the
  detail. Seq\*'s navigators are this already.
- **Seq\*'s navigators** (`core/src/render/navigator-picture.ts`, `navigator-base.ts`, `viewer/src/navigator.ts`):
  taken, nearly all of it: a picture is spec tracks, resolved off the spec (`resolveViewNode`), laid out by a renderer of
  its own over the viewer's store, tokens, image cache and held domains, under a DOM-free model. The lens is the
  navigator inverted: a small window of the axis large, not the whole small. Not taken, a declaration in the spec.
- **Seq\*'s hover card** (`viewer/src/hover-card.ts`, `behaviors/hover-card.ts`, `hover-card-dom.ts`): taken, the
  surface, `placeCard`, the lazy chunk, the provider registry's shape.
- **A ring beside its region cut** (`viewer/src/ring-cut.ts`, `follow`): taken, `blockAt` and the block's own system: a
  ring's place is already a linear place. Not taken, as the lens: a cut writes the spec (`section.include`); a lens never
  writes.

## Decision

### 0. What it is: a smaller instance of the viewer, placed by the application

The author (2026-12-24), after the first draft: "maybe it should be a "smaller instance" of the viewer too? so it could be "pinned" and
interactive too? e.g. where we render the lens (wheter a popover or a separate part of the document) should be decide by the aapp composition".

- **It is a `SeqViewer` with no spec of its own**: a view node over the first's spec, resolved as a navigator's picture is
  (`resolveViewNode`): `SeqViewerSpec.over: { viewer, view: ReadonlyState<Node | undefined> }`. The view node is the picture (2).
- **Borrowed, never retired by it**: the context, the spec's model, the sources, the images, the color domains, the tokens, and **the
  selection and highlight models themselves**, so a click in the lens is a click in the first, for a host too. Its own: the view, the hover, the
  input, the frame, a wanter with a `settled` of its own, the overlay's slots. It ends when the first retires.
- **A lens is lit at the residue pointed at, never by the item under the pointer**: an item is mostly longer than the window, so its outline was a frame
  round the whole picture ("the frame around the sequence is weird", the author, on the mock, 2026-12-24). A hover with no position that covers the window
  lights nothing. Read at every move, not by the link: along one item the link has nothing new to say. The first shows a lens's hovered item whole.
- **It stands on its place's surface**: no ground of its own (a paler box with square corners inside the popover's round ones). Its `--msui-bg` is the
  surface's, its wells a step from that.
- Only the hover is joined, by Location, an echo never sent back. The keyboard's cursor becomes a viewer's own (it is in the selection model today).
- Nothing is edited in it: its tracks have no address in the spec.
- Why not a derived spec over a shared store, this section's first form: each spec makes its own source objects, and the two viewers would take
  each other's sources away on every change (`viewer/src/models/store.ts`, `_detachStale`; [the review](../reviews/lens.md), 1).
- **One follows, any number are pinned.** *The follower*'s window is centred on the place under the first's pointer. *A pin* stays, and is a viewer
  like any other: pan, zoom, hover, click, select. **Pinning detaches the lens as it stands and leaves a fresh follower**, so pointing elsewhere goes
  on, and two places can be compared (the author, on the mock: "if i pin one, i don't get cards for another, how to solve that?").
- A pin is closed, never followed again. All of them, the follower and the first show one hover and one selection.
- **Pinned, the new follower shows only once the pointer moves**: at the same place it repeats the pin (the mock).
- With pins on both sides of the band the follower stands far from it: **open**.
- **Each has its extent marked on the first**, a pin's tied to its lens (either one pointed at lights both), told from the follower's.
  Edges and its number, no wash over the data: zoomed to a pin, the mock's shade greys the letters.
- **Where it stands is the application's**: a `LensPlace` given in the composition. Two are ready: a popover at the pointer (4), and
  an element of the page (a panel, a strip under the band, a column). A place says whether it can be reached:

| Place | The follower | A pin |
|---|---|---|
| popover | at the pointer, never takes it, beside the pins where there is room | where it was made, takes the pointer; moved by its line, closed; or into the page's element when the application gave one |
| in the page | keeps the last place when the pointer leaves the first; takes the pointer, so one can go over and use it | as a popover (the mock: a stacked one takes 163 px and pushes the follower down; a popover shows 31 residues, not 99) |

- In the page it stands always, so it has an empty state (the first letters of the section) and is not bound to the letters threshold (3).
- **Seq\* has no default**: no lens unless the application makes one, and no place of its own. "i don't think we need a "default" here. i would even go as
  far as to disable the default at the seq* level and just use this in struct*" (the author, 2026-12-24). Struct\*'s composition turns it on and says where.

What it costs is not known. The mock can only measure a viewer that shares nothing: an upper bound, no ground alone to drop this.

**Where the text below differs, this section wins** (it was written for a picture with no viewer): the popover has one owner, `LensPlace`, and
asks the hover card for its surface; pinned, the card gets a surface of its own; `lens.*` commands and settings come with a behavior in the
composition that makes the lens; what makes it go (3) is for following in a popover only.

### 1. What makes it follow: `LensModel`, DOM-free

- It reads what the viewer already has: the hover model's place (`section`, `system`, `block`, `position`, `layer`, whose
  address gives the track, and `yPosition` on a grid) and the last frame's layout (px per position there). It
  drives the small viewer: its spec when the section, block or track changes, its window as the pointer moves. Following, it writes nothing
  of the first's. Why: a second writer of the viewport would fight the first.
- **Its place is the pointer's hover only** (the `hover` behavior's owner token). A hover told by a linked host does not
  open it (`lens.follows`). Why: a popup in a pane the person is not looking at is noise.
- Everything the DOM part does is a call here (`hold`, `zoomTo`, `hide`), so it is tested in Node and driven by an agent.

### 2. What it shows: a window and a picture

- **The window** is centred on the hovered cell and clamped at the axis's ends (the crosshair then leaves the middle). Its
  width in positions is
  `max(lens.positions, lens.steadyPx × positions per px of the view)`.
  Why two terms: the first makes residues readable; the second keeps it still. On a view of 29 positions a px (titin over
  1,200 px) a window of 32 residues would jump its whole width at each px of travel. With `steadyPx` 8 a px of travel
  moves the picture an eighth of its width: titin's lens then shows 234 residues, their letters as the density step
  draws them, its features readable; a genome ring's shows 8 px of chromosome (some 12 Mb) with its bands and genes.
  **Provisional**: 8 is an estimate; a mock with 400, 2,000 and 35,000 residues settles it (0 is "always letters").
- **Its size is a setting, in positions** (`lens.positions`; the author, 2026-12-24: "one more thing to make configurable: the window size?"). A popover takes its
  width from it (positions × `cellPx`, at most 80 % of the view); an element of the page has its width, so the cells take theirs. Never so many that no
  letter fits: past that the count gives way. `auto`: 31 in a popover, what fits at `cellPx` in the page. A change is the follower's; a pin keeps its size.
- **The picture** is spec tracks, by the navigator picture's contract, in a section on the hovered block's system (else
  the section's), with the section's direction and pieces, in the tracks layout whatever the section's own layout is. It
  is resolved again only when the hovered section, block, track or the spec changes, never when the window moves.
- **Built-in pictures**, by what is hovered:

| Under the pointer | Picture | Window |
|---|---|---|
| tracks or blocks | `tracks`: ruler, letters (the system's own when the section has no letters track and the system has letters), the hovered track | positions |
| a rows track (an alignment) | `rows`: ruler, the hovered row and `lens.rows` (3) either side, letters | positions × rows |
| a grid or matrix | `cells`: the cells around, both rulers | positions × y |
| a ring | `tracks`, on the hovered block's own system; pairs and ribbon layers left out | positions on that system |
| the text layout; a gap; a header; a rail; a navigator | none | |

  `rows` on a rows system with no letters, and `cells`, are **Provisional** in their second axis: the renderer's row
  scroll and `viewport.y` serve them, not tried.
- **Colors are the view's**: its held domains, as a navigator's, so a value has one color in both.
- **Marks**: the viewer's own emphasis object (hover, selection, highlight channels, tones) drawn on the lens's layout,
  plus the hairline at the hovered cell. On the view, the window's extent is a quiet `seq-window` bracket on the hovered
  track (`lens.mark`), so the person sees what is enlarged.

### 3. When it shows

- Shown where a position is narrower than `lens.belowPx`, whose default is the renderer's own letters threshold
  (`density.letters`, 10 CSS px): the lens and the letters can never both be missing or both be there. It returns only
  `lens.hysteresisPx` (2) under it. The unused `ViewerConfig.density.letterMinPx` (7) is removed, not reused.
- After `lens.showMs` (150) on a readable place the first time, then at once while the pointer stays in the section:
  a tooltip's warm-up. Why not the card's 500: it is what one reads while moving.
- It goes at a press, a drag, the wheel, a relayout, Esc, a leave, and on a place with no picture. Over a gap between
  blocks it stays `lens.graceMs` (150), so sweeping across chains does not flicker.

### 4. The popover place: one surface with the hover card

- **One floating thing** (ux-foundations: "one card, never stacked"). The surface is the card's; the lens is its first
  part, the card's rows its second. The lens shows at 150 ms and follows; the rows join at rest, under it; the
  surface does not change side when they do. A viewer with the lens and no card has the surface with the picture alone.
- **Port**: `HoverCardPort` gets an optional `lens(part, place)`. A host's own port without it shows its card and no lens,
  one issue once (`seq.viewer.lens.port`).
- **Place**: `placeCard` with the hovered track as the anchor vertically and the pointer horizontally: never over the
  track, one side while the pointer stays in it, clamped to the view, else the window. In a short band it lies over the
  host's content beside the band; it is in the top layer and never takes the pointer.
- **A host's own hover label** (Struct\*'s, the stage's): the lens carries no words but its ruler and letters; the label
  names the residue where its setting puts it. At the corner the two do not meet. At `cursor` the label is inside the
  stage at the band's edge, where the lens floats too: the label then sits in the lens's caption line, through one
  `caption` state the host gives. **Provisional**: the author's call (Q3).

### 5. Keys, touch, holding it, pointing into it

- **Keyboard cursor**: a cursor moved by keys shows it at its cell by the same rule. It is `aria-hidden`; the announcer
  already says the cell.
- **Pointing into it**: the follower in a popover, no, it never takes the pointer; a pin, or in the page, yes.
- **`lens.zoom`** (command): the view goes to the lens's window as a jump, so Back returns.
- **`lens.toggle`** (command, no default key): on and off for this session.
- A key's hint is the key and the command's word ("P Pin"), never a sentence ("pins it" read oddly to the author, 2026-12-24).
- **What can be pressed looks it at rest**: "Zoom here" as a plain word beside the range read as text (the author, on the mock, 2026-12-24).
- **`lens.pin`** (command, a listed key): pins the lens as it stands. A key, as the popover cannot be reached to press a button on it; the
  card names it. **`lens.close-all`**. Esc closes the pin with the focus, else the last one made.
- **Touch**: press and hold 400 ms, then slide; the release ends it with no click. **Provisional**: nothing on touch was
  tried.

### 6. Data and allocation

- **Moving** (the figures are a renderer's alone, not a viewer's): at most one lens frame an animation frame, after the view's own. The same cell writes nothing. A new cell in
  the same window moves emphasis only; a new window relays out into reused buffers.
- **Measured** (3 tracks, 32 cells, 384 px wide): a window move 0.033 ms at the median, 0.12 to 0.15 ms at p99, 5.1 kB
  allocated at 2,000 positions and 7.6 kB at 35,000; the same window again 2 B; resolving the picture 0.13 to 0.19 ms;
  the first settled frame 2.6 to 2.8 ms. So a second renderer is affordable; no shared draw lists are needed.
- **Reads**: it draws what the store holds and asks through its own wanter only when the window leaves the span last
  asked for (three windows wide), or at `lens.settleMs` (80) of rest while sources are read by region. Its wants are
  `view` priority, without margins; dropped when it hides.
- **It must not unsettle the view**: `DataStore.settled` is store-wide (`store.ts` `_updateSettled`) and the view's frame
  and legends read it (`viewer-frame.ts:177`), so a lens over a genome would hold the view unsettled as the pointer moves.
  A wanter made `ambient` is left out of `settled`. An export never has a lens.
- **Pending is drawn pending**; a source that refuses at that level says "zoom in" as the view does.

### 7. The API

```ts
// @molstar/seq-core/render: the contract beside NavigatorPicture
export interface LensPictureContext {
  readonly model: StaticModel;
  readonly view: ResolvedView;
  readonly section: ResolvedSection;
  readonly sectionNode: Node | undefined;
  /** The block under the pointer; its system is the lens's. */
  readonly block?: ResolvedBlock;
  readonly system: string;
  /** The address of the track under the pointer. */
  readonly track?: string;
  /** Positions the window holds, and whether a letter fits a cell at that width. */
  readonly positions: number;
  readonly letters: boolean;
  readonly config: RenderConfig;
}

export interface LensPictureTracks {
  readonly tracks: readonly Node[];
  readonly axes?: 'positions' | 'both';
  /** The track that copies the section's rows track, scrolled to the hovered row. */
  readonly rows?: string;
}

export interface LensPicture {
  /** A built-in's bare name, or `<id>:<name>`. */
  readonly name: string;
  /** Lower first; the first whose `picture` answers draws. */
  readonly order?: number;
  /** Undefined: not mine, the next is asked. `null`: no lens here. */
  picture(ctx: LensPictureContext): LensPictureTracks | null | undefined;
}

// a registry entry of the viewer's (in ViewerKinds, as `card-provider`)
{ kind: 'lens-picture', picture: LensPicture }

// @molstar/seq-viewer/lens
/** Where a lens stands: the application's choice. */
export interface LensPlace {
  /** Puts the lens in the page; called when it first shows. */
  mount(lens: Lens): () => void;
  /** `pointer`: shown and moved with the pointer. `page`: always there. */
  readonly kind: 'pointer' | 'page';
}
export function lensPopover(options?: { readonly pinsIn?: HTMLElement }): LensPlace;
export function lensIn(element: HTMLElement): LensPlace;

export interface LensOptions {
  readonly place?: LensPlace;
  /** Over the small viewer's own composition: its behaviors, its configuration. */
  readonly viewer?: Partial<SeqViewerSpec>;
  /** A line of the host's under the picture. */
  readonly caption?: ReadonlyState<string | undefined>;
}

/** Small viewers over `of`'s data: one follows its pointer, the rest are pinned. Without a place they are headless. */
export function createLenses(of: SeqViewer, options?: LensOptions): Lenses;

export interface Lenses {
  readonly follower: ReadonlyState<Lens>;
  readonly pins: ReadonlyState<readonly Lens[]>;
  /** The follower becomes a pin as it stands, its viewer kept; a new one follows. */
  pin(): Lens;
  dispose(): void;
}

export interface Lens {
  readonly viewer: SeqViewer;
  readonly enabled: State<boolean>;
  readonly pinned: boolean;
  readonly shown: ReadonlyState<LensShown | undefined>;
  /** Puts it on a position, as the pointer does. */
  show(at: { readonly section: string; readonly system: string; readonly position: number } | undefined): void;
  /** The first viewer goes to the lens's window, as a jump. */
  zoomTo(): JumpOutcome;
  dispose(): void;
}

export interface LensShown {
  readonly section: string;
  readonly system: string;
  readonly start: number;
  readonly end: number;
  readonly picture: string;
}

// @molstar/seq-core/data
wanter(options?: { readonly ambient?: boolean }): Wanter;
```

- **A host**: `createLenses(viewer, { place: lensPopover() })`, or `lensIn(element)`. Struct\*'s viewer makes it from its composition: a part
  whose place is one of its own (the band's popover, or a view of the shell).
- **Over an overview that is not Seq\*'s**: an ordinary small viewer and `view.setRange`, called by the page: an example, no API.
- **A ring**: nothing of its own; the hover already gives block, system and position. **Rondo** adds
  `rondo:lens` (the bands and a density of the links' ends) through the same entry.

### 8. What is here: a column of values beside the tracks

The author (2026-12-24): "how do we show the "value" exactly for example. how about optional extra column next to the track; again driven by
app composition. ... but make it easy to show custom info for the "current value"".

- **Off unless the application gives one** (`LensOptions.values`). A cell a track, level with its track, at the lens's end. One width, given, so
  nothing moves as the pointer does; a long text is cut, an empty cell stays empty.
- **The current position**: the pointer's in that lens, or the hover that reaches it from another view; with none, the place the lens was put on.
  A pin with no pointer keeps that place marked in its picture: a value whose residue is not shown says nothing.
- **The view reads, the application says.** A `TrackReading` is what the track holds there (letter, value and unit, item with its extent); a cell is
  a function of it that returns text or data (`text`, a muted `note`, a `meter` 0 to 1). Why data and no element: drawn one way in every theme,
  tested in Node, said by a screen reader.
- **A track with no cell of its own says its reading plainly**: the number, the letter, the item's label, the value with its unit.
- An item is found by its runs, never its drawn x: across a circle's origin the drawn x is what it does not cover (seen in the mock).
- **One cell, two places**: the hover card's row for that track says the same words, from the same function. The card stays for what needs lines.
- **It belongs to a track, not to the lens**: a cell goes with the track's definition, so any view over it can show the column. The lens is first.
  In the main view the column stands at the section's end (**Provisional**, not in the mock).
- Rows tracks have their own columns (core's `render-rows.md`): a value a row, not a value here. They are not merged.
- Measured in the mock, a frame's work: median 0.2 to 0.4 ms with the column, 0.1 to 0.2 without; p95 at most 0.8, 35,000 residues and four pins
  included. The runs with the column went first, so the difference is an upper bound.

```ts
export interface TrackReading {
  /** The track's name in the spec, its layer's type. */
  readonly track: string;
  readonly type: string;
  readonly position: number;
  readonly letter?: string;
  readonly value?: number;
  readonly unit?: string;
  readonly item?: { readonly key: string | number; readonly label: string; readonly start: number; readonly end: number };
}
export interface ValueCell { readonly text: string; readonly note?: string; readonly meter?: number }
export type TrackCell = (reading: TrackReading) => ValueCell | string | undefined;

/** By the tracks' names; the rest say their reading. */
values?: { readonly width?: number; readonly cells?: Readonly<Record<string, TrackCell>> };

// custom info is one line
values: { cells: { exposure: (r) => r.value === undefined ? undefined : `${Math.round(r.value * 100)} %` } }
```

### 9. The way back

- **A cleared focus is told.** `HostSide.onFocus` takes `target | null`, as `onHover` and `onSelect` do. On `null` the
  view does `focus.cleared`: `back` (default) returns to the viewports from before the first of the focuses in a row,
  unless a hand moved the view since; `fit`; `keep`. The home range is `ViewModel`'s, dropped with its history. The focuses' own steps go
  with the return, else Back would focus the residue in the host again. A focus lost (a structure removed, a model switched) drops the home
  and moves nothing; one that moved to another structure is a clear here. A reveal from the host in between lets the home stand.
- **`ViewModel.fitted(section)`** is a public `ReadonlyState<boolean>` (a scroll group's flag exists, private); a ring opened by a cut is not
  fitted either. It enables `view.fit`
  and shows a control.
- **One visible control**, shown only while not fitted: an icon, "Show the whole sequence (0)" its name and tooltip (as words on the ruler
  "i think this takes too much space", the author, on the mock, 2026-12-24), running `view.fit`, at the end of the
  rail, an option of the navigator's (`fitControl`), so a ring's and a host's have it too. It shows without a hover: a
  control found only by hovering is what the rail's double-click is today. Also an item of the band's menus and a listed
  key. Esc is not used: it clears the selection.
- **What is no hand** though it moves the view: a press during a jump's motion, a linked reveal, a scroll clamp. Named in the code, one place.
- **"Moved by hand" is counted, never read from the ranges**: a resize changes the range (`onResize: keep-zoom`) and
  would read as a hand's move. The return runs inside the link's inbound guard, else going back focuses the residue
  before in the host again (both seen in a run).
- The overview is what exists: the rail, or a navigator. The lens does not replace either.

## Defaults

None made and none placed by Seq\*: what follows is a lens an application made.

- No setting: 31 positions (384 px) × up to 96 px, a surface with ruler, letters at 12 px a cell, all the tracks (one track changes the picture as the
  pointer crosses to the lens: the mock).
- Empty: a system with neither letters nor a track under the pointer: no lens (never an empty box).
- Crowded: the hovered track's lanes to the height, then its overflow count as in the view.
- Small: a view under 480 px wide gives a lens of 80 % of its width, never under 12 cells; else none.
- Dark, high contrast, forced colors: the viewer's tokens; the surface is the card's.
- Reduced motion: it has none; it moves by whole cells with the pointer.

**Mock**: `Mocks/Lens`, played by the author ([its notes](../reviews/lens-mock.md)).

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `lens.enabled` | true once it is made | making it is the choice | false: `lens.toggle` turns it on |
| `lens.picture` | `auto` | the first picture that answers | a name; `none` |
| `lens.tracks` | `all` | the picture stays the same as the pointer crosses the tracks | `hovered`; addresses, in order |
| `lens.positions` | `auto` | 31 in a popover, what fits in the page | any count: the popover's width follows it |
| `lens.maxHeight` | 96 px | the zoom popup must not hide the view | any |
| `lens.cellPx` | 12 px | above the letters threshold with room | at least `density.letters` |
| `lens.steadyPx` | 0 | letters always; with 8 a chain of 35,000 shows none | 4, 8: steadier on long chains |
| `lens.belowPx` | `density.letters` | one number for "readable" | px |
| `lens.hysteresisPx` | 2 | no flicker at the threshold | 0 |
| `lens.showMs`, `lens.graceMs` | 150, 150 | crossing the view shows nothing; a gap does not hide it | 0 |
| `lens.settleMs` | 80 | region reads wait for a rest | 0 |
| `lens.rows` | 3 | seven rows fit the height | any |
| `place` (composition) | none | the application decides | `lensIn(element)`, its own |
| `lens.follows` | `pointer` | see 1 | `hover`: a linked host's too |
| `values` (composition) | none | the application decides | `{}`: every track's reading; with `cells`, its own words |
| `lens.mark` | true | shows what is enlarged | false |
| `focus.cleared` | `back` | undoes what the focus did | `fit`, `keep` |

## Rejected alternatives

- **A second viewer that shares nothing**: its own store reads the data again, and its history competes with the first's.
- **A picture with no viewer under it** (this draft's first shape): lighter, but holding it and pointing into it would each be written again
  beside the viewer that has them. Kept only as the fallback in 0.
- **The same draw lists at another viewport**: lists are laid out for a density step; scaled, letters that were not laid
  out do not appear. The measured cost of a layout removes the reason.
- **A fisheye in the axis**: every layer's x would be non-linear, and positions move under the pointer.
- **A row in the card with the neighbours as text**: cheap, but shows no tracks, no selection, no matrix.
- **A `lens` node in the spec**: it is the reader's tool, not part of a figure (the rule for hover and exports).
- **An app-level lens in Struct\***: a ring, an alignment and a notebook would not have it.

## Consequences

- **Amended**: ux-foundations §9 (the one card may hold a picture that follows at once); viewer composition › Hover card
  (the port's `lens`), Composition (the entry kind); behaviors (a `lens` section; interaction matrix, a column); models
  (`LensModel`; `ViewModel.fitted`); commands › Configuration (`lens.*`; `density.letterMinPx` and `dotMinPx` removed,
  breaking for whoever sets them), Host link (`null` focus); core's data spec (`ambient`); Struct\*'s scene.md › Sequence.
- **Code**: core gets the contract and `ambient`; the viewer gets `lens.ts`, `lens-pictures.ts`, `behaviors/lens.ts` and
  a lazy DOM part; `navigator-base.ts`'s renderer set-up (shared domains, issues once, tokens) is taken out as one helper
  both use.
- **Edge cases**: the origin of a cyclic axis (the window wraps); a reversed section (read as displayed); collapsed
  introns (the window counts display units); an unobserved residue the host keeps inert (no hover, but the lens holds the
  last cell); merged copies (`×N`: the first member); a 3-residue ligand block (window shorter than the lens: centred).
- **Tests**: quick: `LensModel` in Node over p53, blocks, a cyclic and a reversed axis, the threshold, a ring's block;
  one card and lens as one surface (jsdom); `null` focus back, moved by hand, two focuses. Medium: every built-in picture
  over every layout. Perf tier: a move in one cell 0 B; a window move bounded, independent of the system's length; the
  view's `rebuilt` false throughout. Heavy: under 2 ms a move at p99 on a million positions.
- **Stories**: features/lens: protein, complex, alignment, matrix, plasmid, genome ring, a host's own picture, with the
  card, a host caption. Struct\*: the band's story.
- **Build plan**, each a slice that stands alone:
  1. The way back: `null` focus, `focus.cleared`, `fitted`, the band's item and button (small; no lens needed).
  2. The mock and the gate (small).
  3. A viewer over another's context and store; `createLenses`, `LensModel`, the contract, `tracks` over tracks and blocks, `ambient`, perf cases (core).
  4. The places: the popover with the card, an element of the page; holding (normal).
  5. Struct\*'s band on, its caption by Q3, its tracks' cells, the extensions' (normal).
  6. `rows`, `cells` (normal; the second axis is the unknown).
  7. The ring and `rondo:lens` (small).
  8. Touch: only after use.

## Tensions

- **"No controls of its own" (scene.md) against "how can we allow for easy reset"**: carried to chrome that shows on
  hover, and only when there is something to reset.
- **Letters against steadiness**: at 29 residues a px one cannot point at a residue, so letters there are true but
  arbitrary. Settled by `steadyPx`, to be confirmed by use.
- **"A new card per half second" against a picture that follows**: two timings in one surface; the surface must not
  jump when the rows join. This is the riskiest part of the look.
- **Negated**: "a popup is right". If wheel-zoom at the pointer is quick and the way back is one click, many need no lens.
  Slice 1 is first for that reason.

## In the specs

| Decision | Where |
|---|---|
| The model, its window, its place | viewer `models.md` › LensModel |
| When it shows and goes, keys, touch | viewer `behaviors.md` › Behaviors, `lens` |
| The column of values, `TrackReading`, a cell | viewer `composition.md` › Hover card |
| The entry kind, the port, one surface | viewer `composition.md` › Hover card |
| The picture contract, the built-ins | core `render-layout.md` › Render, Lens |
| `ambient` wanters | core `data.md` › Data |
| `lens.*`, `focus.cleared`, the density items removed | viewer `commands.md` › Configuration |
| `null` focus | viewer `commands.md` › Host link |
| `ViewModel.fitted` | viewer `models.md` › ViewModel |
| Rondo's picture | ext-rondo `README.md` › a section of its own |
| The band's lens, its reset | struct viewer `scene.md` › Sequence |
