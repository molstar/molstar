/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Issue } from '@molstar/core/repr/tree';
import type { Coverage, DataEntry, Want, WantTile } from '@molstar/seq-core/data';
import type { Key, Keys, Location } from '@molstar/seq-core/query';
import type { Overlay, StaticModel } from '@molstar/seq-core/resolve';
import type { Legend } from '@molstar/seq-core/theme/index';
import type { LayerShape, ResolvedLayer, ResolvedSection } from '@molstar/seq-core/view';
import type { AxisTransform } from './axis.js';
import type { ImageCache } from './images.js';
import type { ThemeContext } from './channels.js';
import type { RenderConfig } from './config.js';
import type { PassName, PassWriter } from './draw-lists.js';
import type { Placement, WindowPart } from './layout/types.js';
import type { LabelLane, LayerContent, TakenLabels } from './sizing.js';
import type { RowsZoom } from './rail.js';
import type { TextMetrics } from './text.js';
import type { SeqTokens } from './tokens.js';

// The layer-type contract (_spec/render-layer-types.md "Render", Layer types): a handful of members; built-ins are written to it
// as extensions will be.

/** What a layout reads of the data store: `DataStore` is one. */
export interface StoreReader {
  coverage(source: string): Coverage | undefined;
  /** Whether a source's opening failed (its issue said): its tiles read as failed, not pending; absent: never. */
  unopened?(source: string): boolean;
  keysOf(want: Want): readonly string[];
  /** Whether a want is past the store's bound on its tiles (\`keysOf\` then lists none), where the reader says it. */
  tooMany?(want: Want): boolean;
  get(key: string): DataEntry | undefined;
  /** The store this reads through (a section's reads: the viewer's store): what tells a viewer by its store; absent on a store. */
  readonly origin?: StoreReader;
  /** The store's tiling and its bound on a want's tiles (a layer picks a level within it), where it has them. */
  readonly settings?: { readonly tileBins: number; readonly maxTilesPerWant: number; readonly gridTileBins?: number };
  /** A 2D want's tiles (x-major), each its key, its served region and whether it is that one's mirror, where it has them. */
  tilesOf?(want: Want): readonly WantTile[];
  /** Whether a layer's wants together were refused (past `maxTilesPerLayer` or `maxBytesPerLayer`), where it says. */
  layerRefused?(layer: string): 'tiles' | 'cost' | undefined;
  /** Whether wants of one layer fit the store's bounds together (`DataStore.layerLoad`): a layer reads coarser first. */
  layerLoad?(wants: readonly Want[]): { readonly fits: boolean };
  /** Moves when a layer's refusal comes or goes, where it says (a layout keeps it, to know its reads hold). */
  readonly refusals?: number;
}

/** The dynamic nodes of tier 2 (the resolve pass's overlay): its version is part of the draw lists' key. */
/** A failed opening's coverage as a layout read it (none, failed): a stand-in compared by identity. @internal */
const UnopenedCoverage = {} as Coverage;

/**
 * A source's coverage as a layout records it to tell whether its reads hold: the coverage, else the failed opening's
 * stand-in when the store says the source's opening failed, else undefined (pending). @internal
 */
export function coverageRead(data: StoreReader, source: string, c: Coverage | undefined): Coverage | undefined {
  return c ?? (data.unopened?.(source) ? UnopenedCoverage : undefined);
}

export type { Overlay } from '@molstar/seq-core/resolve';
export { EmptyOverlay } from '@molstar/seq-core/resolve';

export interface Box {
  readonly x: number;
  readonly y: number;
  readonly width: number;
  readonly height: number;
}

/** A box: the one it was while it is the same (a pan moves no band: a layout makes no box again). */
export function boxOf(was: Box | undefined, x: number, y: number, width: number, height: number): Box {
  if (was && was.x === x && was.y === y && was.width === width && was.height === height) return was;
  return { x, y, width, height };
}

export interface LayoutContext {
  /** The track's data box, CSS px. */
  readonly box: Box;
  /** The section's positions to x. */
  readonly axis: AxisTransform;
  readonly section: ResolvedSection;
  /** The layer's key: its address, else its track's address and `:` its index. */
  readonly key: string;
  readonly dpr: number;
  readonly config: RenderConfig;
  readonly tokens: SeqTokens;
  readonly text: TextMetrics;
  /** The view has settled (no data pending, no gesture): open domains are computed, sparse lanes repacked. */
  readonly settled: boolean;
  /** What the themes read: schemes, measures, scales, held domains, the reader's substitution. */
  readonly theme: ThemeContext;
  /** Asks for a region the layer reads (the store's want, by priority). */
  want(w: Want): void;
  /** Says what went wrong drawing the layer (a color it cannot read, data it cannot place). */
  report(issue: Issue): void;
  /** The strip laid out (_spec/render-layout.md "Render", Section layouts): `box` and `axis` are in its frame. */
  readonly strip?: number;
  /**
   * The view's width, CSS px, in the page's frame (a strip's `box` is in the strip's own, translated by its `dx`: read
   * with that in mind): where a hover's text stops (a rows layer's cell read whole). The tracks layout's strips are not
   * translated, which is where a rows layer is laid out.
   */
  readonly viewWidth?: number;
  /** The numbering a ruler that names none counts by, the host's (`FrameInput.rulerNumbering`). */
  readonly rulerNumbering?: string;
  /** The union of the strip's bands (a layer with `across`, frames, outlines it). */
  readonly span?: Box;
  /** The section's placement, for a `section` layer (it draws in page coordinates). */
  readonly place?: Placement;
  /**
   * A layer with no color (_spec/themes-and-queries.md "Themes", A layer with no color): its place in the theme's categorical
   * palette (`seq-cat-<n>`), by its order in the view; absent for a layer the spec colors.
   * @internal
   */
  readonly colorIndex?: number;
  /**
   * What the track's content-sized layers need over the whole data, together (_spec/render-tracks.md "Render", Track
   * heights): one lane block a track, its marks' lanes centred in the band by it, one label lane above them when it says
   * so.
   * @internal
   */
  readonly content?: LayerContent;
  /**
   * The track's label lane its layers' labels beside share, in their order (_spec/render-tracks.md "Render", Labels inside if
   * they fit, else beside).
   * @internal
   */
  readonly labelLane?: LabelLane;
  /**
   * The labels the section's layers placed at points before this one (a ring's stub labels), in their order: a layer's
   * labels keep clear of them and add their own (_spec/render-layout.md "Render", Section layouts). Absent where a layer is
   * laid out alone: it keeps its own.
   * @internal
   */
  readonly taken?: TakenLabels;
  /** Item labels drawn `inside` marks, or a sink a layout collects them into (rings: placed outside). */
  readonly labels?: 'inside' | LabelSink;
  /** A band's own scroll (display rows below its pinned band) and row zoom (px a row), when it scrolls its rows. */
  readonly bandTop?: number;
  readonly rowScale?: number;
  /** The host's rows zoom (`FrameInput.rowsZoom`): what a rows layer clamps `rowScale` to; absent: the defaults. */
  readonly rowsZoom?: RowsZoom | undefined;
  /** The tree's width a narrow frame grants a rows layer (0: collapsed); the layer's own when absent. */
  readonly treePx?: number;
  /**
   * The reader opened the tree a narrow frame collapsed (a band's `tree`, kept whole while the frame lacks room): the
   * layer keeps its toggle at the band's top, pressed, so the tree has a way back on screen.
   */
  readonly treeOpen?: boolean;
  /** The clades a rows layer folds (session state, by name), when the band says; its `collapsed` when absent. */
  readonly folds?: readonly string[];
  /** The shared image cache a layer keeps its image tiles in (the renderer's). */
  readonly images?: ImageCache;
  /**
   * A rows layer's row columns as the view grants them (_spec/render-rows.md "Render", Row columns): each column's width
   * after its yielding to a narrow view (0: hidden), in the order written, and the x its right columns start at.
   */
  readonly rowColumns?: { readonly widths: readonly number[]; readonly rightX: number };
  /**
   * The strip's second transform (`strip.y`: a grid's y, down the strip's frame), on a strip that has one
   * (_spec/render-tracks.md "Render", The grid layout).
   */
  readonly axisY?: AxisTransform;
  /** A `section` layer's band: its track's index in the section's bands (where its arcs stand). */
  readonly band?: number;
  /**
   * The strip is a chip (a one-position block, _spec/render-tracks.md "Render", Blocks): its label, which a letters layer draws
   * as a pill over its one position.
   */
  readonly chip?: string;
}

/** What a layer's `content` reads: the config, the text metrics, the px a position at the fit view, a label lane's use. */
export interface ContentContext {
  readonly config: RenderConfig;
  readonly text: TextMetrics;
  /** Px a display unit with the whole axis across the data box (a zoom only widens marks: a label fitting here always fits). */
  readonly fit: number;
  /** Whether the layout puts labels that do not fit their marks in a lane above them (tracks; a ring places them outside). */
  readonly labelLane: boolean;
}

/** Where a layer gives its items' labels when its layout places them (rings: outside, with leaders). */
export interface LabelSink {
  /**
   * An item's label: its text, its extent `[start, end)` as positions on the strip's system (past each other over a
   * cyclic origin), its element, the hit its placed label gives (the item's, never a second hit at an anchor, EC-108)
   * and its order (what a layout that cannot place every label keeps first: lower first).
   */
  label(text: string, start: number, end: number, element: Key, hit?: Hit, order?: number): void;
}

/**
 * A mark's bounds, in the strip's frame, and the radius of its round corners (0 or absent: square): what `LayerType.mark`
 * writes.
 */
export interface HitMark {
  x: number;
  y: number;
  width: number;
  height: number;
  radius?: number;
}

/**
 * What is under a point: a layer, its section (the section's id), and the element (an item's key, with its extent when
 * the layer knows it) or the position there, on the section's system.
 */
export interface Hit {
  readonly layer: string;
  readonly section: string;
  readonly element?: Key;
  /** The element's extent, on its data's system. */
  readonly extent?: Location;
  /**
   * The element's hull on the section's system, positions `[start, end)`: its extent carried along the layer's path
   * (all its pieces), what a focus on it shows.
   */
  readonly hull?: readonly [number, number];
  readonly position?: number;
  readonly system: string;
  /**
   * A position on the second axis (_spec/render-bridges.md "Render", Lanes and Hits): a row of the rows system, a grid's y.
   * Flat, beside `position`, so a hit of two axes allocates nothing.
   */
  readonly ySystem?: string;
  readonly yPosition?: number;
  /**
   * A bin hit (a pairs bin, a grid cell read at a coarse level): the level read, in positions (absent at 1), so a card
   * computes the bin's ranges from `extent` or `position` and a hit still allocates nothing.
   */
  readonly bin?: number;
  /**
   * `break`: a collapsed break (within 3 CSS px of its notch, or on a tick of the items it hides): `position` the
   * section's position at its edge (the last shown before it in display order), `extent` the hidden stretch on the
   * section's system, `layer` the section's address, `count` the hidden items a tick stands for. `run`: a run of small
   * blocks over its band (no strip there): `block` the block under the point, `system` its, `count` the run's blocks.
   */
  readonly target?: HitTarget;
  readonly count?: number;
  /** A `window` hit's part: its body (dragged: pans) or an end (dragged: resizes about the other end). */
  readonly part?: WindowPart;
  /**
   * A navigator's `window` hit: the navigator's id, `rail` for a section's ruler rail (_spec/render-layout.md "Render",
   * Navigators); `position` is then the position under the point at the navigator's scale.
   */
  readonly navigator?: string;
  /** The block (its index in the section) when the section has blocks. */
  readonly block?: number;
  /**
   * A grid over blocks: the cell's y block (its index in the section's, or in `section.y.blocks` over two sections of
   * blocks; `block` is its x block).
   */
  readonly yBlock?: number;
  /**
   * What is under the point within the position, when a layer says: a logo's letter; a rows layer's column cell, what
   * it names (`title: value`, on its row's `row` hit); a column title's field (`column-title`).
   */
  readonly state?: string;
  /** A ranges layer's merged run of mixed categories: their names in the legend's order, comma-separated. */
  readonly categories?: string;
  /** A `group` hit's members: the hits of the items it stands for. */
  readonly members?: readonly Hit[];
  /**
   * A bridge's hit (_spec/render-bridges.md "Render", Bridges): its index in `ResolvedView.bridges` (absent off a bridge); its
   * `section` is the bridge's id, its element the ribbon's drawn run.
   */
  readonly bridge?: number;
}

/**
 * What a hit is, when it is more than an element or a position (_spec/render-bridges.md "Render", Lanes and Hits): `break`,
 * `header-slot` (a header's action slot or its "⋯": `state` the entry's name), `header-state` (a header's state chip
 * or mark: `state` the entry's name, `count` its count), `header-label` (a track's label line outside its slots and
 * states), `section-header` (a section's header line; a header's hits name its track's address, or its section's, in
 * `layer`), `window` (a ring's), `row` (a gutter's row, a rows header), `cell` (a cell of two axes:
 * `ySystem` and `yPosition` set), `tree-node` (a tree's node: its element the clade), `summary-row` (a folded
 * clade's row: its element the clade, `position` the column), `column-title` (a rows layer's column title: `state`
 * its field; a click orders the rows by it), `columns-hidden` (a rows layer's hidden-columns chip: `state` its text;
 * a hover names the columns, a click does nothing), `group` (a ring's grouped label, a dense fan as one: `members` its
 * items' hits, `count` their number; a click selects them all, its card lists them).
 */
export type HitTarget =
  | 'break'
  | 'header-slot'
  | 'header-state'
  | 'header-label'
  | 'section-header'
  | 'group-header'
  | 'section-fold'
  | 'window'
  | 'row'
  | 'cell'
  | 'tree-node'
  | 'summary-row'
  | 'column-title'
  | 'columns-hidden'
  | 'tree-toggle'
  | 'group'
  | 'run';

/** What a layer type's `describe` is given: the hover's place (a hit's fields as the hover keeps them). */
export interface LayerPlace {
  readonly element?: Key | undefined;
  readonly system?: string | undefined;
  /** NaN when none. */
  readonly position: number;
  readonly target?: string | undefined;
  readonly block?: number | undefined;
  readonly state?: string | undefined;
  readonly count?: number | undefined;
}

/** A section's id: the last step of its address. */
export function sectionId(section: { readonly address: string }): string {
  const a = section.address;
  return a.slice(a.lastIndexOf('/') + 1);
}

/**
 * A highlight channel as drawn: its Location (on every system it shows on), its element keys and its color, tinted.
 */
export interface EmphasisHighlight {
  readonly location: Location;
  /**
   * The channel's element keys (_spec/render.md "Render", Emphasis): a layer whose items are keyed draws those it holds
   * in the channel's color (the pairs layer: its arcs, chords and dots), whatever the Location covers.
   */
  readonly elements?: Keys;
  /** `0xRRGGBBAA`: drawn at `emphasis.highlightTint` opacity. */
  readonly color: number;
  /** How it is drawn in its stripe: a `tint` (the default), a `band` along the foot, an `outline`. */
  readonly style?: HighlightStyle;
}

/** A highlight channel's look (_spec/render.md "Render", Emphasis). */
export const HighlightStyles = ['tint', 'band', 'outline'] as const;
export type HighlightStyle = (typeof HighlightStyles)[number];

/**
 * What the emphasis passes draw (_spec/render.md "Render", Emphasis): the hover, the selection (a Location), the
 * keyboard cursor, the highlight channels, and the hover and the selection carried onto linked sections.
 */
export interface Emphasis {
  readonly hover?: Hit;
  readonly selection?: Location;
  /**
   * The selection's element keys: a layer draws those its Location cannot hold (a boundary, an item of zero length, as a
   * hairline, EC-127).
   */
  readonly elements?: Keys;
  /**
   * The keyboard cursor; on a cell of two axes (a rows cell, a grid's) its row too, drawn by the layer of two axes on
   * its own section (`section`, its address: the others mark its column); on rows its `part`, a cell or the header;
   * on a track's header (`part: 'header'`) the track's address (`track`): its actions drawn.
   */
  readonly cursor?: {
    readonly system: string;
    readonly position: number;
    readonly section?: string;
    readonly ySystem?: string;
    readonly yPosition?: number;
    readonly part?: 'cell' | 'header';
    readonly track?: string;
  };
  /**
   * The address of the header (a track's, a section's) whose menu is open: its actions stay shown while the menu or its
   * submenu is open, wherever the pointer is (packages/seq/viewer/_spec/behaviors.md "Behaviors", Headers).
   */
  readonly menu?: string;
  /** The highlight channels in the order they were set: each a tint of its color (the `highlight` pass). */
  readonly highlights?: readonly EmphasisHighlight[];
  /** The window being dragged (its hit): a rail is drawn grown while its drag runs, wherever the pointer goes. */
  readonly drag?: Hit;
  /**
   * The hover and the selection carried onto the linked sections' systems (`projectOntoView`), one Location each, keyed
   * by system: drawn in the same look, lighter (`emphasis.projected`). The projected hover is drawn on every section
   * but `hoverSection` (its layer outlines it there); the projected selection where the selection has no part.
   */
  readonly projected?: {
    readonly hover?: Location;
    readonly selection?: Location;
    /** The hover's own section's address: the projected hover is drawn on every other section. */
    readonly hoverSection?: string;
  };
}

/** An item a layer shows, as an export names it and the viewer announces it (`LayerType.items`). */
export interface ItemDescription {
  readonly key: string | number;
  /** Its label (its key when it has none). */
  readonly label: string;
  /** Its extent on its data's system, `[start, end)`. */
  readonly start: number;
  readonly end: number;
  /**
   * Its runs on its data's system in reading order, when it is two: an item across a cyclic origin, from its start to
   * the origin, then from the origin to its end (EC-9: "2,487–2,686, 1–175"); absent when its extent is one run.
   */
  readonly runs?: readonly number[];
  /** Where it is drawn, in the section's x (clamped to the data box) and the layer's band. */
  readonly x0: number;
  readonly x1: number;
  /** Its band on the page when it is not the track's whole (a rows layer's row): top and height. */
  readonly y?: number;
  readonly height?: number;
  /** The system its extent is on, when it is not the layer's data's (a rows layer's rows system). */
  readonly system?: string;
}

/** An item over a position (`LayerType.itemAt`): what a reader of one place asks, without naming every item shown. */
export interface ItemAt {
  readonly key: string | number;
  readonly label: string;
  /** Its extent on its data's system, `[start, end)`. */
  readonly start: number;
  readonly end: number;
  /** The value its type draws it by (a helix's `category`), when it has one. */
  readonly kind: string | undefined;
}

/**
 * A layer type: `prepare` is tier 1 (cached per resolved layer), `layout` per viewport (given its last layout to reuse
 * its buffers and keep its lanes), `draw` one pass into the lists, `hit` from the same layout.
 */

export interface LayerType<Prep = unknown, Lay = unknown> {
  readonly name: string;
  /**
   * Its form in a folded group's summary (_spec/render-tracks.md "Render", Track groups): `lane` (every item in one shared
   * lane, no labels), `strip` (a thin strip a member) or `row` (one row); absent, the built-ins' (`groups.ts`), else
   * left out of the summary.
   */
  readonly collapse?: 'lane' | 'strip' | 'row';
  /** The layer type a target without this one draws. */
  readonly fallback?: string;
  /**
   * The shape of data it reads (one of the six): what the resolved view places its layers by. Required of a type past
   * the built-ins (an extension's, `<id>:<name>`): one without it is unknown to the resolved view, its layers drawn as
   * their fallbacks; a built-in's is the language's (`LayerTypes`).
   */
  readonly shape?: LayerShape;
  /**
   * The type draws its own hover (in its `draw`'s `hover` pass): the view then draws none. Absent, an extension's type
   * (`<id>:<name>`) is given the hover's outline around its hit's `mark` (_spec/render.md "Render", Emphasis); a
   * built-in draws its own.
   */
  readonly ownHover?: true;
  /**
   * The bounds of an item's mark (the hovered element's key), written into `out` (the view's box, reused: nothing
   * allocated) in the strip's frame; false when the item has none in view. What the view outlines for the hover of an
   * extension's type that has no `ownHover` (_spec/render.md "Render", Emphasis).
   */
  mark?(lay: Lay, key: Key, out: HitMark): boolean;
  prepare(layer: ResolvedLayer, model: StaticModel): Prep;
  /**
   * What its items need over the whole data, never the view (_spec/render-tracks.md "Render", Track heights): their lanes and
   * whether a label goes beside its mark; undefined when the whole data is not known (a tiled source's: the type's
   * fixed height stands). Kept by the layer type: called again with the same prep and context, it answers at once.
   */
  content?(prep: Prep, ctx: ContentContext): LayerContent | undefined;
  /**
   * A count that moves each time what this type's content reads of a source grew (a ranges layer's lanes, noted by its
   * layout): the sizing's key, a section's reuse and the layout's second pass read it, so no module outside the type
   * carries what it keeps.
   */
  known?(): number;
  layout(prep: Prep, ctx: LayoutContext, data: StoreReader, overlay: Overlay, prev?: Lay): Lay;
  /**
   * Whether the layout names its rows in the label column (`row-names.ts`: a matrix's states): the track's own label,
   * centred there, is then not drawn, as a rows layer's track has none (the names are what the column holds).
   */
  rowNames?(lay: Lay): boolean;
  draw(lay: Lay, pass: PassName, out: PassWriter, emphasis?: Emphasis): void;
  /**
   * The mark under a point, `at[0]` and `at[1]` (in the strip's frame; a `section` layer's on the page). The point comes
   * in an array: two fractional numbers passed to a call that is not inlined are boxed, and a hit allocates nothing.
   */
  hit(lay: Lay, at: Float64Array): Hit | undefined;
  /**
   * What it draws outside its band that a point hits (a rows layer's column titles, in the band above the rows), on the
   * page; asked before the bands' layers, so it is quick to refuse a point not on it.
   */
  hitOutside?(lay: Lay, at: Float64Array): Hit | undefined;
  /** The legends of its themed channels as last laid out (_spec/themes-and-queries.md "Themes", Legends), titled by its track. */
  legend?(lay: Lay, options: { readonly title: string; readonly maxItems?: number }): readonly Legend[];
  /** The y domain it drew (a values layer's), recorded by an export. */
  domain?(lay: Lay): readonly [number, number] | undefined;
  /**
   * The items it shows, as the accessible layer of an export and the viewer's announcements name them (`ItemDescription`):
   * each item once, its pieces' hull. Absent: the layer has no items to name (letters, values).
   */
  items?(lay: Lay): readonly ItemDescription[];
  /** The item it shows over a position of its data's system. Absent: `items` is read. */
  itemAt?(lay: Lay, position: number): ItemAt | undefined;
  /**
   * The hover card's lines for a hit of its layer (_spec/render-layer-types.md "Render", Layer types, Words): the first the card's
   * title, the rest its rows (`label: value`); the viewer's own text after. Absent: the viewer's words alone.
   */
  describe?(hit: LayerPlace, lay: Lay): readonly string[] | undefined;
  /** Its layer's ARIA description, set when the frame settles ("612 ribbons, 23 chromosomes"); absent: none. */
  summary?(lay: Lay): string | undefined;
  /** What the keyboard cursor adds at a position of its section ("stem of 312 links"); absent or undefined: nothing. */
  announce?(lay: Lay, system: string, position: number): string | undefined;
  /** The rows its data's filter left out of what it read (the track's "n filtered" chip). */
  filtered?(lay: Lay): number;
  /**
   * The height it used in its band on this strip, 0 when it drew nothing there (text collapses a band no layer used);
   * the band's height when absent.
   */
  used?(lay: Lay): number;
  /**
   * `strip` (the default): laid out once a strip, drawn in its frame; `section`: once a section with the placement
   * (`ctx.place`), drawn in page coordinates (what crosses strips); `bridge` (internal: no extension draws in a bridge
   * yet): once a bridge, its context `BridgeLayoutContext` (its band and its two sides), drawn in page coordinates.
   */
  readonly scope?: 'strip' | 'section' | 'bridge';
  /**
   * 2: it has a second axis of its own (a grid's y, rows): the emphasis passes call its `draw` with the emphasis, whose
   * parts on its y systems it paints through its own y transform; the strip paints x.
   */
  readonly axes?: 1 | 2;
  /**
   * Its cells over a square's lattice (_spec/render-layout.md "Render", Navigators, The square, A picture's cells): a type a
   * square's picture names in its track draws there through this, from the lay its own `layout` made over the
   * assembly's blocks (a hidden section the square lays out). Absent: the square draws only its lattice.
   */
  readonly square?: SquareCells<Lay>;
}

/** The square's lattice as a type's cells see it: its blocks' systems in order and each edge's px. */
export interface SquareLattice {
  /** The lattice's blocks' systems and names, in its order. */
  readonly systems: readonly string[];
  readonly names: readonly string[];
  /** The px of block `k`'s start along x (`horizontal`) or y; `k` the count: the lattice's end. */
  edge(k: number, horizontal: boolean): number;
  readonly tokens: SeqTokens;
}

/** A layer type's cells over a square (`LayerType.square`). */
export interface SquareCells<Lay> {
  /** Draws its cells (the base pass, under the wash and the lattice's lines); nothing allocated once warm. */
  draw(lay: Lay, out: PassWriter, lattice: SquareLattice): void;
  /** What a cell says, block `i` along x and `j` along y (`37 links`); undefined: nothing. */
  text?(lay: Lay, i: number, j: number, lattice: SquareLattice): string | undefined;
  /** Whether its lay still waits on data (the square lays it out again each frame until it does not). */
  pending?(lay: Lay): boolean;
  /**
   * What the cells say while they have nothing to show (`Loading…`, a failure's text): the square draws its pending
   * hatch over the lattice with these words in the middle (the hatch of a band waiting for data); undefined: none.
   */
  note?(lay: Lay): string | undefined;
}

/**
 * The hover contract's registration check (_spec/render.md "Render", Emphasis, The hover contract): a layer type that
 * cannot name what is under a point (no `hit`) is refused, every offender in one error (`seq.render.layer.hover`), so a
 * registry that holds one registers nothing.
 */
export function refuseMuteTypes(types: Iterable<LayerType<any, any>>): void {
  const mute: string[] = [];
  for (const t of types) if (typeof t.hit !== 'function') mute.push(t.name);
  if (mute.length)
    throw Object.assign(new Error(`seq.render.layer.hover: no hit: ${mute.join(', ')}`), {
      code: 'seq.render.layer.hover',
    });
}
