/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { configValue, SeqCoreConfig } from '@molstar/seq-core/context';
import type { Want, Wanter } from '@molstar/seq-core/data';
import type { SystemEntry } from '@molstar/seq-core/resolve';
import { isEmptyLocation, type Location, locationsEqual } from '@molstar/seq-core/query';
import type { RenderConfigOverrides, SectionLayout } from '@molstar/seq-core/render';
import { systemName } from '@molstar/seq-core/render/accessibility';
import {
  lensTracks,
  type ResolvedLensPicture,
  resolveLensPicture,
  TracksLensPicture,
} from '@molstar/seq-core/render/lens-picture';
import { nodeAt } from '@molstar/seq-core/render/navigator-parts';
import {
  type Axis,
  axisTotal,
  cellOffset,
  elementAt,
  nearestOffsetOf,
  positionAt,
  type ResolvedBlock,
  type ResolvedSection,
  type ResolvedView,
} from '@molstar/seq-core/view';
import {
  AddressingProvider,
  CursorProvider,
  HoverProvider,
  NavigateProvider,
  NavigatorProvider,
  SelectProvider,
} from '@molstar/seq-viewer/behaviors';
import type { HoverBehavior } from '@molstar/seq-viewer/behaviors/hover';
import { viewerItem } from '@molstar/seq-viewer/config';
import type { Hit, HoverRecord } from '@molstar/seq-viewer/models';
import type { JumpOutcome } from '@molstar/seq-viewer/models/view';
import { DomHost } from '@molstar/ui/dom/host';
import { describerFor } from './describe.js';
import type { LensPictureEntry } from './header-entries.js';
import { BesidePx, holdsWants, type LensRoom, lensPositions, lensWants, lensWidth, lensWindow } from './lens-window.js';
import { cellOf, numberAt, readTrack, type TrackCell, trackName, type ValueCell } from './track-reading.js';
import { createSeqViewer, type SeqViewer, type ViewerCommand } from './viewer.js';
import type { SeqViewerSpec } from './viewer-spec.js';

// The lenses (_spec/models.md "Lenses"): small viewers over another's document, each on a place of it: one follows its
// pointer, the rest are pinned. No DOM: where they stand is the application's (`LensPlace`), and without a place they
// are whole. A viewer that makes none bundles none of it.

/** Where a lens stands: the application's choice. */
export interface LensPlace {
  /**
   * `pointer`: it comes and goes with the pointer, as wide as its positions are; a pin of it stays where it was made.
   * `page`: always there, its cells as wide as its element lets them be.
   */
  readonly kind: 'pointer' | 'page';
  /**
   * Puts the lens in the page when it first shows, or in the page's place first has a picture (`mountCanvas(lens.viewer, element)` draws it there) and answers with
   * its end. It reads `shown`, `width` and `pinned` as they change.
   */
  mount(lens: Lens): () => void;
  /** Where a pin stands: at the pointer's (absent), as wide as its positions are, or in the page, as its element. */
  readonly pins?: 'pointer' | 'page';
  /** Its own part over the first viewer, once (the marks of what is enlarged, the keys); the function ends it. */
  attach?(lenses: Lenses, first: SeqViewer): () => void;
}

export interface LensOptions {
  /** Absent: headless, shown as a `pointer` place's. */
  readonly place?: LensPlace;
  /** Over the small viewer's own composition: its behaviors, its bindings, its settings (over the first's). */
  readonly viewer?: Pick<SeqViewerSpec, 'behaviors' | 'bindings' | 'config'>;
  /**
   * Where a lens is, in the application's words, for its line: in place of its range and label. None for a window: those.
   */
  readonly where?: (shown: LensShown) => string | undefined;
  /** A line of the application's under the picture: the place draws it. */
  readonly caption?: ReadonlyState<string | undefined>;
  /** A column beside the tracks with what each says at the current position (_spec/composition.md "Hover card"). */
  readonly values?: LensValueOptions;
}

export interface LensValueOptions {
  /** The column's width, px (96): given, so nothing moves with what it says. */
  readonly width?: number;
  /** What it says of the tracks by their names in the spec; the rest say their reading. */
  readonly cells?: Readonly<Record<string, TrackCell>>;
}

/** What a track of a lens says at its current position, level with the track. */
export interface LensValue {
  /** The track's name in the spec, or the picture's own (`ruler`, `letters`). */
  readonly track: string;
  /** Its band in the lens's canvas, px. */
  readonly top: number;
  readonly height: number;
  readonly cell: ValueCell | undefined;
}

const sameValues = (a: readonly LensValue[], b: readonly LensValue[]) =>
  a.length === b.length &&
  a.every((x, i) => {
    const y = b[i];
    return (
      x.track === y.track &&
      x.top === y.top &&
      x.height === y.height &&
      x.cell?.text === y.cell?.text &&
      x.cell?.note === y.cell?.note &&
      x.cell?.meter === y.cell?.meter
    );
  });

/** A position of the first view a lens is on. */
export interface LensAt {
  /** The section's address. */
  readonly section: string;
  readonly system: string;
  readonly position: number;
  /** The track's address (what `lens.tracks: hovered` shows). */
  readonly track?: string;
}

/** What a lens shows. */
export interface LensShown {
  /** The first view's section it is over. */
  readonly section: string;
  readonly system: string;
  /** The positions in its window, `[start, end)`; `end` at or before `start`: over a circle's origin. */
  readonly start: number;
  readonly end: number;
  /** The picture's name. */
  readonly picture: string;
  /** What it is of, in words: the block's label, else the section's, with its track's where it shows one. */
  readonly label: string;
}

export interface Lens {
  /** Its viewer: the selection and the highlights are the first's, the view and the hover its own. */
  readonly viewer: SeqViewer;
  readonly pinned: ReadonlyState<boolean>;
  /** A pin's number, the lowest free one: the one its mark on the first says. */
  readonly number: ReadonlyState<number | undefined>;
  /** It or its mark on the first is pointed at: its place lights both. */
  readonly lit: State<boolean>;
  /** Undefined: it shows nothing. */
  readonly shown: ReadonlyState<LensShown | undefined>;
  /** What it shows from and to, as its ruler numbers it (`85–115`); empty while it shows nothing. */
  rangeText(): string;
  /** Where it is in the application's words (`LensOptions.where`); undefined: its range and its label say it. */
  whereText(): string | undefined;
  /** The px a `pointer` place gives it (the inset with it); undefined in the page, whose width is its element's. */
  readonly width: ReadonlyState<number | undefined>;
  /**
   * The position its tracks are read at: the pointer's in it, else where a hover elsewhere reaches it, else the place it
   * was put on (then marked in its picture).
   */
  readonly current: ReadonlyState<number | undefined>;
  /** Its picture as resolved: its tracks, each the spec's by address (`tracks`). */
  readonly picture: ReadonlyState<ResolvedLensPicture | undefined>;
  readonly caption: ReadonlyState<string | undefined> | undefined;
  /** What its tracks say at `current`, a line a track; empty with `Lenses.values` off. */
  readonly values: ReadonlyState<readonly LensValue[]>;
  /** Puts the follower on a position at once, as the pointer does; none: it goes. A pin stays where it is. */
  show(at: LensAt | undefined): void;
  /** The first viewer goes to its window, as a jump. */
  zoomTo(): JumpOutcome;
  /** Closes it: a pin's end; the follower's is the lenses' own (`Lenses.dispose`), and only hides it. */
  dispose(): void;
}

export interface Lenses {
  readonly follower: ReadonlyState<Lens>;
  /** In the order made. */
  readonly pins: ReadonlyState<readonly Lens[]>;
  /** The follower shows; the pins stay. */
  readonly enabled: State<boolean>;
  /** The positions its window holds (`lens.positions`): the follower's, a pin keeps its own. */
  readonly positions: State<number | 'auto'>;
  /** The column's width, px (`LensOptions.values`). */
  readonly valuesWidth: number;
  /** Whether the column of values shows (true with `LensOptions.values`), in every lens. */
  readonly values: State<boolean>;
  /** A finger lifted from the follower: it stays there, taking the touch, until the next press (its pin a button). */
  readonly left: ReadonlyState<boolean>;
  /** The section's tracks in it (`lens.tracks`): the follower's, a pin keeps its own. */
  readonly tracks: State<'all' | 'hovered' | readonly string[]>;
  /** The follower becomes a pin as it stands, its viewer kept; a new one follows. Undefined: it shows nothing. */
  pin(): Lens | undefined;
  closeAll(): void;
  dispose(): void;
}

/** The small viewer: no labels beside its few rows, no page of its own under them. */
const LensRender: RenderConfigOverrides = {
  labelWidth: 0,
  labelGap: 0,
  inset: 6,
  trackGap: 3,
  ground: 'none',
};

/** To look into and to point at: no history, no menus, no card of its own. */
const LensBehaviors: NonNullable<SeqViewerSpec['behaviors']> = [
  { provider: HoverProvider },
  { provider: NavigateProvider },
  { provider: SelectProvider },
  { provider: CursorProvider },
  { provider: AddressingProvider },
  { provider: NavigatorProvider },
];

/** The owner of the hover that marks where a lens with no pointer is read. */
const Mark = { lens: 'mark' };

/** What a lens's picture is of: it changes far less often than the position. */
interface Subject {
  readonly section: string;
  readonly system: string;
  readonly track: string | undefined;
}

/** The section and block a subject is on, in a view of the first's. */
function placeOf(view: ResolvedView | undefined, at: Subject) {
  const section = view?.sections.find((s) => s.address === at.section);
  if (!section) return undefined;
  if (!section.blocks) return section.axis.system === at.system ? { section, axis: section.axis } : undefined;
  const block = section.blocks.find((b) => b.axis.system === at.system || b.systems.includes(at.system));
  return block && { section, block, axis: block.axis };
}

let made = 0;

class LensModel implements Lens {
  readonly viewer: SeqViewer;
  readonly picture: ReadonlyState<ResolvedLensPicture | undefined>;
  private readonly _subject = new State<Subject | undefined>(undefined);
  private readonly _tracks: State<'all' | 'hovered' | readonly string[]>;
  private readonly _pinned = new State(false);
  readonly pinned = this._pinned.asReadonly;
  private readonly _number = new State<number | undefined>(undefined);
  readonly number = this._number.asReadonly;
  readonly lit = new State(false);
  private readonly _shown = new State<LensShown | undefined>(undefined);
  readonly shown = this._shown.asReadonly;
  private readonly _width = new State<number | undefined>(undefined);
  readonly width = this._width.asReadonly;
  private readonly _current = new State<number | undefined>(undefined);
  readonly current = this._current.asReadonly;
  private readonly _values = new State<readonly LensValue[]>([], sameValues);
  readonly values = this._values.asReadonly;
  readonly caption: ReadonlyState<string | undefined> | undefined;
  /** How it stands: its place's, a pin's the place's for pins. */
  private _kind: LensPlace['kind'];
  /** The position it was put on. */
  private _position = Number.NaN;
  private _positions: number | 'auto';
  private readonly _window = { start: 0, end: 0 };
  private readonly _hit: { system: string; position: number } = { system: '', position: 0 };
  /** The picture `shown` was said of. */
  private _labelled: ResolvedLensPicture | undefined;
  /** The width its window was set at. */
  private _setAt = 0;
  private _asked: readonly Want[] = [];
  private _askTimer: unknown;
  private _unwatch: (() => void) | undefined;
  private readonly _offs: (() => void)[] = [];
  private _unmount: (() => void) | undefined;
  private _disposed = false;

  constructor(private readonly lenses: LensesModel) {
    const { first, options } = lenses;
    this._kind = lenses.kind;
    this.caption = options.caption;
    this._positions = lenses.positions.value;
    this._tracks = new State(lenses.tracks.value);
    const id = `lens-${++made}`;
    this.picture = derive(
      [first.view.resolved, first.view.model, this._subject, this._tracks],
      (view, _, at, tracks) => (view && at ? this._resolve(view, at, tracks, `${view.address}/${id}`) : undefined),
    );
    const { config } = options.viewer ?? {};
    this.viewer = createSeqViewer({
      behaviors: options.viewer?.behaviors ?? LensBehaviors,
      ...(options.viewer?.bindings ? { bindings: options.viewer.bindings } : {}),
      config: [
        ...(this._kind === 'pointer' ? [[viewerItem('canvas.maxHeight'), first.config.lens.maxHeight] as const] : []),
        ...(config ?? []),
        [SeqCoreConfig.render, { ...LensRender, ...configValue(config, SeqCoreConfig.render) }],
      ],
      over: {
        viewer: first,
        view: derive(this.picture, (p) => p?.view),
        viewKey: (key) => this.picture.value?.viewKey(key) ?? key,
        lights: 'position',
        ask: (wanter, wants, now) => this._ask(wanter, wants, now),
      },
    });
    this._offs.push(
      // the view's own state, after its viewer's listeners: its sections stand and have their width
      this.viewer.view.resolved.listen(() => this._pictured()),
      this.viewer.hover.version.listen(() => this._read()),
      // `current` moves with the hover here, which is drawn: read once, of the frame that shows it
      this.viewer.drawn.listen(() => this._readTracks()),
      this._shown.listen((s) => s || this._readTracks()),
      lenses.values.listen(() => this._readAgain()),
      lenses.first.rulerNumbering.listen(() => this._readAgain()),
    );
  }

  private get _room(): LensRoom {
    const { first, values, valuesWidth } = this.lenses;
    const { config } = first;
    const render = this.viewer.context.renderConfig;
    return {
      kind: this._kind,
      positions: this._positions,
      cellPx: config.lens.cellPx,
      letterPx: render.density.letters,
      around: this.viewer.dataX + render.inset,
      beside: (values.value ? valuesWidth : 0) + BesidePx,
    };
  }

  get subject(): Subject | undefined {
    return this._subject.value;
  }

  show(at: LensAt | undefined): void {
    if (this._pinned.value) return;
    this.lenses.placed(at);
  }

  /** Puts it on a place, or on none; its picture is resolved again only when what it is of changed. */
  put(section: string, system: string, position: number, track: string | undefined): void {
    this._position = Math.floor(position);
    // no room for it over this view: nothing is resolved for a lens that shows nothing
    if (this._kind === 'pointer' && lensWidth(this._room, this.lenses.first.width) === undefined) return this.hide();
    const s = this._subject.value;
    if (this._tracks.value !== 'hovered') track = undefined;
    // the ruler and the letters keep the track pointed at last, so the picture stays
    else if (s?.section === section && s.system === system && !this._isShown(section, system, track)) track = s.track;
    if (s && s.section === section && s.system === system && s.track === track) this.place();
    else this._subject.set({ section, system, track });
  }

  hide(): void {
    this._subject.set(undefined);
  }

  /** Whether a track is one a lens shows here. */
  private _isShown(section: string, system: string, track: string | undefined): boolean {
    const { first } = this.lenses;
    const at = track !== undefined && placeOf(first.view.resolved.value, { section, system, track });
    return !!at && lensTracks(first.view.model.value, at.section, at.block).some((t) => t.address === track);
  }

  setPositions(n: number | 'auto'): void {
    this._positions = n;
    this.place();
  }

  setTracks(tracks: 'all' | 'hovered' | readonly string[]): void {
    this._tracks.set(tracks);
  }

  pin(kind: LensPlace['kind'], number: number): void {
    // read where its own pointer has it: that is what it keeps
    if (this._current.value !== undefined) this._position = this._current.value;
    if (kind !== this._kind) {
      this._kind = kind;
      if (kind === 'page') this._width.set(undefined);
      // out of the page's element: the popover's width, about the same place
      else this.place();
    }
    this._number.set(number);
    this._pinned.set(true);
  }

  private _resolve(
    view: ResolvedView,
    at: Subject,
    tracks: 'all' | 'hovered' | readonly string[],
    address: string,
  ): ResolvedLensPicture | undefined {
    const { first, pictures } = this.lenses;
    const model = first.view.model.value;
    const place = placeOf(view, at);
    // a text and a grid have no line of positions a lens could enlarge
    if (!place?.axis.ranges || place.section.layout === 'text' || place.section.layout === 'grid') return undefined;
    const { section, block } = place;
    const system = model.systems.get(place.axis.system);
    let shown = lensTracks(model, section, block);
    if (tracks === 'hovered') {
      const one = shown.find((t) => t.address === at.track) ?? shown[0];
      shown = one ? [one] : [];
    } else if (tracks !== 'all')
      shown = tracks.flatMap((n) => shown.filter((t) => t.address === n || t.address === `${section.address}/${n}`));
    return resolveLensPicture(
      pictures,
      {
        model,
        view,
        section,
        sectionNode: nodeAt(model.spec, section.address),
        ...(block ? { block } : {}),
        system: place.axis.system,
        ...(at.track !== undefined ? { track: at.track } : {}),
        tracks: shown,
        hasLetters: this._hasLetters(system),
        config: this.viewer?.context.renderConfig ?? first.context.renderConfig,
      },
      address,
      first.context.kinds,
    );
  }

  /** Whether a system has letters: its own, or its source's unless what it covers says it has none. */
  private _hasLetters(system: SystemEntry | undefined): boolean {
    if (!system?.alphabet) return false;
    if (system.letters !== undefined) return true;
    if (system.access.kind !== 'source') return false;
    const shapes = this.lenses.first.store.store.coverage(system.access.source)?.shapes;
    return !shapes || shapes.some((s) => s.shape === 'letters');
  }

  /** Its picture changed: another place, an edited spec, or nothing to show. */
  private _pictured(): void {
    this._unwatch?.();
    this._unwatch = undefined;
    const p = this.picture.value;
    if (!p) {
      this._shown.set(undefined);
      this._read();
      // what it was pinned on is gone
      if (this._pinned.value) this.lenses.close(this);
      else this.lenses.lost(this);
      return;
    }
    // its element gives it its width: it is in the page before it shows anything
    if (this._kind === 'page') this._mount();
    if (!this._pinned.value) this.place();
    this._unwatch = this.viewer.view.viewport(p.section.address).listen((v) => {
      // a page's element took another width: its cells do
      if (v && v.width !== this._setAt && !this._pinned.value) this.place();
      this._tell();
    });
    this._tell();
    this.mark();
    this._read();
  }

  /** Sets its width and its window for where it is. */
  place(): void {
    const p = this.picture.value;
    if (!p || this._pinned.value || this._disposed) return;
    const { viewer } = this;
    const { first } = this.lenses;
    const axis = p.section.axis;
    const total = axisTotal(axis);
    const cell = cellOffset(axis, this._position);
    const at = cell !== undefined ? cell + 0.5 : nearestOffsetOf(axis, this._position);
    if (!total || at === undefined) return;
    const room = this._room;
    if (room.kind === 'pointer') {
      const width = lensWidth(room, first.width);
      if (width === undefined) return this.hide();
      this._width.set(width);
      if (viewer.width !== width) viewer.resize(width);
    }
    const address = p.section.address;
    const data = viewer.view.get(address)?.width ?? 0;
    this._setAt = data;
    if (data <= 0) return;
    const { steadyPx } = first.config.lens;
    const n = lensPositions(room, data, steadyPx > 0 ? steadyPx * this.lenses.perPx(this._subject.value!) : 0);
    // the whole circle wraps; a range of it is a line
    const wraps = total === axis.length && viewer.view.wraps(address);
    lensWindow(this._window, total, at, n, wraps);
    viewer.view.setRange(address, this._window.start, this._window.end);
    this.mark();
    this._read();
  }

  /** What its window shows now, a hand's moves included. */
  private _tell(): void {
    const p = this.picture.value;
    const v = p && this.viewer.view.get(p.section.address);
    if (!v || v.pending || v.width <= 0 || !p.section.axis.ranges) return this._shown.set(undefined);
    const axis = p.section.axis;
    const [start, end] = extentOf(axis, v.start, v.end);
    const s = this._shown.value;
    const { section, system } = this._subject.value!;
    if (
      s &&
      s.start === start &&
      s.end === end &&
      s.system === system &&
      s.section === section &&
      s.picture === p.name &&
      this._labelled === p
    )
      return;
    this._labelled = p;
    this._shown.set({ section, system, start, end, picture: p.name, label: this._label(p) });
    this._mount();
  }

  private _mount(): void {
    const { place } = this.lenses.options;
    if (!this._unmount && place) this._unmount = place.mount(this);
  }

  private _label(p: ResolvedLensPicture): string {
    const { stands, axis, tracks } = p.section;
    const model = this.lenses.first.view.model.value;
    const of = stands?.label || systemName(model, axis.system);
    // one track shown: which one
    const one = p.tracks.size === 1 ? tracks.find((t) => p.tracks.has(t.address))?.label : undefined;
    return one ? `${of} · ${one}` : of;
  }

  rangeText(): string {
    const s = this._shown.value;
    const p = this.picture.value;
    if (!s || !p) return '';
    const text = (at: number) => numberAt(this.lenses.first, p.section.tracks, s.system, at);
    return `${text(s.start)}–${text(s.end - 1)}`;
  }

  whereText(): string | undefined {
    const s = this._shown.value;
    return s && this.lenses.options.where?.(s);
  }

  /** The layout and the position the values were read at: a frame of the same picture reads nothing. */
  private _readLayout = -1;
  private _readAt = Number.NaN;

  private _readAgain(): void {
    this._readAt = Number.NaN;
    this._readTracks();
  }

  /** Its tracks read at `current`, once a frame of it is drawn or the position moved; nothing while no value is shown. */
  private _readTracks(): void {
    const { values } = this.lenses;
    const p = this.picture.value;
    const position = this._current.value;
    if (!values.value || !p || position === undefined || !this._shown.value) {
      this._readAt = Number.NaN;
      if (this._values.value.length) this._values.set([]);
      return;
    }
    const { layouts } = this.viewer.counts;
    if (position === this._readAt && layouts === this._readLayout) return;
    this._readAt = position;
    this._readLayout = layouts;
    const section = this.viewer.frame?.layout.sections.find((s) => s.section.address === p.section.address);
    if (!section) return this._values.set([]);
    const cells = this.lenses.options.values?.cells;
    const number = numberAt(this.lenses.first, p.section.tracks, p.section.axis.system, position);
    // only a position its window shows is read: the value of a residue nobody sees says nothing
    const inView = section.axis?.cell(position) === true;
    this._values.set(
      section.tracks.map((t) => {
        const { address } = t.track;
        const name = trackName(p.tracks.get(address) ?? address);
        const cell = inView ? cellOf(readTrack(this.viewer, section, t, name, position, number), cells) : undefined;
        return { track: name, top: t.well.y, height: t.well.height, cell };
      }),
    );
  }

  // ---- the hover ----

  /**
   * Lights what a hover elsewhere is on: the position pointed at, never the item under it; a Location with no position
   * (a host's) as it is, unless it covers the window. Where it reaches nothing here, the lens marks its own place.
   */
  light(h: HoverRecord | undefined, loc: Location | undefined, owner: object): void {
    const { hover, view } = this.viewer;
    const axis = this.picture.value?.section.axis;
    if (h && axis) {
      if (h.system !== undefined && !Number.isNaN(h.position)) {
        const path = h.system === axis.system || view.model.value.path(h.system, axis.system).path;
        if (path) {
          this._hit.system = h.system;
          this._hit.position = Math.floor(h.position);
          hover.set(this._hit as Hit, owner);
          if (this._reached() !== undefined) return;
        }
      } else if (loc) {
        hover.setLocation(loc, owner);
        if (this._reached() !== undefined && !this._covered()) return;
      }
    }
    hover.clear(owner);
    this.mark();
  }

  /** Marks the position it is read at while nothing is pointed at. */
  mark(): void {
    const { hover } = this.viewer;
    const system = this.picture.value?.section.axis.system;
    if (hover.active && hover.owner !== Mark) return;
    if (system === undefined || Number.isNaN(this._position)) {
      hover.clear(Mark);
      return;
    }
    this._hit.system = system;
    this._hit.position = this._position;
    hover.set(this._hit as Hit, Mark);
  }

  /** The first position its window shows of what the hover reaches; none out of it: what nobody sees says nothing. */
  private _reached(): number | undefined {
    const p = this.picture.value;
    const s = this._shown.value;
    if (!p || !s) return undefined;
    const { hover } = this.viewer;
    const h = hover.current;
    // (on its own axis a hover is one position: nothing is projected for it, at each move of the pointer)
    if (h.system === p.section.axis.system && !Number.isNaN(h.position)) {
      const at = Math.floor(h.position);
      return inWindow(s, at, at + 1) === undefined ? undefined : at;
    }
    const ranges = hover.projected(p.section.address)?.parts[0]?.ranges;
    if (ranges)
      for (let i = 0; i < ranges.length; i += 2) {
        const at = inWindow(s, ranges[i], ranges[i + 1]);
        if (at !== undefined) return at;
      }
    return undefined;
  }

  /** Whether the hover covers the whole window: nothing in it to tell apart. */
  private _covered(): boolean {
    const s = this._shown.value;
    const ranges = this.viewer.hover.projected(this.picture.value!.section.address)?.parts[0]?.ranges;
    if (!s || !ranges) return false;
    for (let i = 0; i < ranges.length; i += 2)
      if (s.start < s.end && ranges[i] <= s.start && s.end <= ranges[i + 1]) return true;
    return false;
  }

  /** The position its tracks are read at (`current`), its mark kept there. */
  private _read(): void {
    const p = this.picture.value;
    if (!p) {
      this.viewer.hover.clear(Mark);
      return this._current.set(undefined);
    }
    const h = this.viewer.hover.current;
    if (h.owner === undefined || h.owner === Mark) {
      return this._current.set(Number.isNaN(this._position) ? undefined : this._position);
    }
    this._current.set(this._reached() ?? this._position);
  }

  // ---- data ----

  /**
   * Asks for the window and one either side, so a move within it reads nothing. Past that: at once what the store
   * holds already or what is first shown, else once the window rests (`lens.settleMs`): a sweep over data read by region
   * asks for none of what it crosses.
   */
  private _ask(wanter: Wanter, wants: readonly Want[], now: boolean): void {
    DomHost.clearTimeout(this._askTimer);
    this._askTimer = undefined;
    if (!wants.length) {
      this._asked = wants;
      wanter.want(wants);
      return;
    }
    if (this._asked.length && holdsWants(this._asked, wants)) return;
    const { store } = this.viewer.store;
    const ask = () => {
      this._askTimer = undefined;
      this._asked = lensWants(wants);
      wanter.want(this._asked);
    };
    const { settleMs } = this.lenses.first.config.lens;
    const atHand = wants.filter((w) => store.isAtHand(w));
    if (now || !this._asked.length || settleMs <= 0 || atHand.length === wants.length) return ask();
    // a track to be read holds back none that is at hand: those now, what was asked of the others kept until it rests
    if (atHand.length && !holdsWants(this._asked, atHand)) {
      this._asked = [...lensWants(atHand), ...this._asked.filter((w) => !store.isAtHand(w))];
      wanter.want(this._asked);
    }
    this._askTimer = DomHost.setTimeout(ask, settleMs);
  }

  // ---- the way to it, and its end ----

  zoomTo(): JumpOutcome {
    const p = this.picture.value;
    const at = this._subject.value;
    const v = p && this.viewer.view.get(p.section.address);
    const { view } = this.lenses.first;
    const place = at && placeOf(view.resolved.value, at);
    if (!v || !place) return 'none';
    const { section, block, axis } = place;
    if (!block) return view.jump(() => view.setRange(section.address, v.start, v.end));
    if (block.offset === undefined) return 'none';
    // over a circle's origin, the block has no one window: the whole of it
    const total = axisTotal(axis) ?? 0;
    const over = v.end > total;
    const k = block.scale ?? 1;
    const o = block.offset;
    return view.jump(() =>
      view.setRange(section.address, o + (over ? 0 : v.start) * k, o + (over ? total : v.end) * k),
    );
  }

  dispose(): void {
    if (this._pinned.value) this.lenses.close(this);
    else this.lenses.placed(undefined);
  }

  /** Ends it for good. */
  end(): void {
    if (this._disposed) return;
    this._disposed = true;
    DomHost.clearTimeout(this._askTimer);
    this._unwatch?.();
    for (const off of this._offs.splice(0)) off();
    this._unmount?.();
    this.viewer.retire();
    this._subject.set(undefined);
    this._shown.set(undefined);
    this._current.set(undefined);
  }
}

/** The first of `[start, end)` in a window, which over a circle's origin is two runs; undefined: none. */
function inWindow(s: LensShown, start: number, end: number): number | undefined {
  if (s.start < s.end) return start < s.end && end > s.start ? Math.max(start, s.start) : undefined;
  if (end > s.start) return Math.max(start, s.start);
  return start < s.end ? start : undefined;
}

/** The positions an axis shows between two offsets, `[start, end)` whichever way it is drawn. */
function extentOf(axis: Axis, from: number, to: number): [number, number] {
  const total = axisTotal(axis)!;
  // whole cells: one cut by the window's edge is in it
  const a = Math.floor(from + 1e-6);
  const b = Math.ceil(to - 1e-6);
  const first = positionAt(axis, a, 'start') ?? 0;
  const last = positionAt(axis, b > total ? b - total : b, 'end') ?? 0;
  return axis.dir === -1 ? [last, first] : [first, last];
}

class LensesModel implements Lenses {
  readonly kind: LensPlace['kind'];
  readonly pictures;
  readonly enabled: State<boolean>;
  readonly positions: State<number | 'auto'>;
  readonly values: State<boolean>;
  readonly valuesWidth: number;
  readonly tracks: State<'all' | 'hovered' | readonly string[]>;
  private readonly _follower: State<LensModel>;
  readonly follower: ReadonlyState<Lens>;
  private readonly _pins = new State<readonly LensModel[]>([]);
  readonly pins: ReadonlyState<readonly Lens[]> = this._pins.asReadonly;
  /** The owner of a hover one viewer's own gave the rest. */
  private readonly _join = { lens: 'join' };
  private _telling = false;
  private _told: Location | undefined;
  /** The viewer whose own hover the rest show. */
  private _teller: SeqViewer | undefined;
  /** The place the pointer is on (or was last), read at each move. */
  private readonly _at = {
    section: '',
    system: '',
    position: 0,
    track: undefined as string | undefined,
    on: false,
  };
  /** The section it last showed over: back in it, it shows at once. */
  private _warm: string | undefined;
  /** Gone for the view's own letters: it returns `lens.hysteresisPx` under the threshold. */
  private _readable = false;
  private _cursorDue = false;
  private _timer: unknown;
  private _timerShows = false;
  private readonly _offs: (() => void)[] = [];
  private _watched: string | undefined;
  private _unwatch: (() => void) | undefined;
  private readonly _left = new State(false);
  readonly left = this._left.asReadonly;
  /** Track addresses by layer, kept: a move makes no string. */
  private readonly _trackOf = new Map<string, string>();
  private _disposed = false;

  constructor(
    readonly first: SeqViewer,
    readonly options: LensOptions,
  ) {
    const config = first.config.lens;
    this.kind = options.place?.kind ?? 'pointer';
    this.enabled = new State(config.enabled);
    this.positions = new State(config.positions);
    this.values = new State(!!options.values);
    this.valuesWidth = options.values?.width ?? 96;
    this.tracks = new State(config.tracks);
    this.pictures = [
      ...first.registry
        .filter((e): e is LensPictureEntry => e.kind === 'lens-picture')
        .map((e) => e.picture)
        .sort((a, b) => (a.order ?? 0) - (b.order ?? 0) || (a.name < b.name ? -1 : 1)),
      TracksLensPicture,
    ].filter((p) => config.picture === 'auto' || p.name === config.picture);
    // a row of the hover card says the same cell
    const { values } = options;
    if (values?.cells) {
      const { cells = {} } = values;
      const words = describerFor({
        spec: first.spec,
        store: first.store,
        addresses: first.addresses,
        view: first.view,
        layout: () => first.frame?.layout,
      });
      words.cell = (section, t, position) => {
        const name = trackName(t.track.address);
        if (!Object.hasOwn(cells, name)) return undefined;
        const number = numberAt(first, section.section.tracks, section.section.axis.system, position);
        return cellOf(readTrack(first, section, t, name, position, number), cells);
      };
      this._offs.push(() => (words.cell = undefined));
    }
    const lens = new LensModel(this);
    this._follower = new State(lens);
    this.follower = this._follower.asReadonly;
    const end = () => this.dispose();
    first.retiredSignal.addEventListener('abort', end, { once: true });
    this._offs.push(
      () => first.retiredSignal.removeEventListener('abort', end),
      first.hover.version.listen(() => {
        this._follow();
        this._heard(first);
      }),
      first.input.inertMoved.listen(() => this._follow()),
      first.view.resolved.listen(() => this._rest()),
      this.enabled.listen((on) => {
        if (!on) this._hide();
        else if (this.kind === 'page') {
          if (this._at.section) this._put();
          this._rest();
        } else this._follow();
      }),
      this.positions.listen((n) => this._now.setPositions(n)),
      this.tracks.listen((t) => this._now.setTracks(t)),
      first.interrupted.listen(() => {
        this._cursorDue = false;
        if (this.kind === 'pointer') this._hide();
      }),
      // a key moved the keyboard cursor: the lens is on its cell once the frame that revealed it is drawn
      first.commandRan.listen(({ id }) => {
        if (id.startsWith('cursor.')) this._cursorDue = true;
      }),
      first.drawn.listen(() => {
        if (this._cursorDue) this._toCursor();
      }),
      this._commands(),
    );
    const { hold } = first.input;
    hold.onHold = () => {
      if (this._at.on && this.enabled.value) this._put();
    };
    // lifted: it stays where it was left, to be pinned
    hold.onLift = () => this._left.set(this.kind === 'pointer' && !!this._now.shown.value);
    this._offs.push(() => (hold.onHold = hold.onLift = undefined));
    this._hear(lens);
    const detach = options.place?.attach?.(this, first);
    if (detach) this._offs.push(detach);
    this._rest();
  }

  private get _now(): LensModel {
    return this._follower.value;
  }

  private _hear(lens: LensModel): void {
    lens.viewer.hover.version.listen(() => this._heard(lens.viewer, lens));
  }

  /** The first viewer's `lens.*` commands while the lenses stand. */
  private _commands(): () => void {
    const { commands } = this.first;
    const some = () => (this._pins.value.length ? true : 'No lens is pinned');
    const own: ViewerCommand[] = [
      {
        id: 'lens.toggle',
        title: 'Lens',
        category: 'View',
        run: () => {
          this.enabled.set(!this.enabled.value);
          return { message: this.enabled.value ? 'Lens on' : 'Lens off' };
        },
      },
      {
        id: 'lens.pin',
        title: 'Pin the lens',
        category: 'View',
        when: () => (this._now.shown.value ? true : 'No lens is shown'),
        run: () => {
          this.pin();
          return {};
        },
      },
      {
        id: 'lens.zoom',
        title: 'Zoom to the lens',
        category: 'View',
        when: () => (this._now.shown.value || this._pins.value.length ? true : 'No lens is shown'),
        // the one shown at the pointer, else the last pinned
        run: () => {
          const lens = this._now.shown.value ? this._now : this._pins.value[this._pins.value.length - 1];
          lens.zoomTo();
          return {};
        },
      },
      {
        id: 'lens.close',
        title: 'Close the last pinned lens',
        category: 'View',
        when: some,
        run: () => {
          this.close(this._pins.value[this._pins.value.length - 1]);
          return {};
        },
      },
      {
        id: 'lens.close-all',
        title: 'Close the pinned lenses',
        category: 'View',
        when: some,
        run: () => {
          this.closeAll();
          return {};
        },
      },
    ];
    // first: Esc closes a lens before it clears the selection under it
    commands.unshift(...own);
    return () => {
      for (const c of own) {
        const i = commands.indexOf(c);
        if (i >= 0) commands.splice(i, 1);
      }
    };
  }

  // ---- following ----

  /** Whether the view under a place draws its own letters: no lens at the pointer there. */
  private _isReadable(at: { readonly section: string; readonly system: string }): boolean {
    const { belowPx, hysteresisPx } = this.first.config.lens;
    const limit = belowPx === 'auto' ? this.first.context.renderConfig.density.letters : belowPx;
    this._readable = 1 / this.perPx(at) >= (this._readable ? limit - hysteresisPx : limit);
    return this._readable;
  }

  /** The keyboard cursor's cell, by the same rule as the pointer's. */
  private _toCursor(): void {
    this._cursorDue = false;
    const c = this.first.selection.cursor.value;
    const at = this._at;
    if (!c || !this.enabled.value || Number.isNaN(c.position))
      return this.kind === 'pointer' ? this._hide() : undefined;
    at.section = c.section;
    at.system = c.system;
    at.position = c.position;
    at.track = undefined;
    at.on = true;
    if (this.kind === 'page' || !this._isReadable(at)) this._put();
    else this._hide();
  }

  /** The pointer moved on the first view: where it is, and what the follower does about it. */
  private _follow(): void {
    const at = this._at;
    if (!this.enabled.value) return;
    at.on = !this.first.input.dragging && this._pointed();
    if (at.on) {
      const { showMs } = this.first.config.lens;
      if (this.kind === 'page') return this._put();
      if (!this._isReadable(at)) {
        if (this._now.subject || at.section === this._warm || showMs <= 0) this._put();
        else this._wait(true, showMs);
        return;
      }
      at.on = false;
    }
    // over a gap, a header, another view's lens: a while, then it goes. In the page it stays, and where a finger left it
    if (this.kind === 'page' || this._left.value) return;
    if (this._now.subject) this._wait(false, this.first.config.lens.graceMs);
    else this._stop();
  }

  /** Reads the place under the pointer, or a host's hover where it follows one, into `_at`; false: on none. */
  private _pointed(): boolean {
    const { first, _at: at } = this;
    // a residue the host keeps inert: nothing hovers it, its letter is there to read
    const { inert } = first.input;
    if (inert.on) {
      at.section = inert.section;
      at.system = inert.system;
      at.position = inert.position;
      at.track = inert.layer === undefined ? undefined : this._track(inert.layer);
      return true;
    }
    const h = first.hover.current;
    if (h.owner === undefined || h.owner === this._join) return false;
    const pointer = (first.behaviors.get('hover') as HoverBehavior | undefined)?.owner;
    if (h.owner !== pointer && first.config.lens.follows !== 'hover') return false;
    if (h.section !== undefined && h.system !== undefined && !Number.isNaN(h.position)) {
      at.section = h.section;
      at.system = h.system;
      at.position = h.position;
      at.track = h.layer === undefined ? undefined : this._track(h.layer);
      return true;
    }
    if (h.owner === pointer) return false;
    // a Location of a host's: its first position a section of the view shows
    const loc = first.hover.location();
    for (const part of loc?.parts ?? [])
      for (const s of first.view.resolved.value?.sections ?? []) {
        const shown = s.blocks ? s.blocks.some((b) => b.systems.includes(part.system)) : s.axis.system === part.system;
        if (!shown || !part.ranges.length) continue;
        at.section = s.address;
        at.system = part.system;
        at.position = part.ranges[0];
        at.track = undefined;
        return true;
      }
    return false;
  }

  private _track(layer: string): string {
    let t = this._trackOf.get(layer);
    if (t === undefined) this._trackOf.set(layer, (t = layer.slice(0, layer.lastIndexOf('/'))));
    return t;
  }

  private _put(): void {
    this._stop();
    this._left.set(false);
    const { section, system, position, track } = this._at;
    this._warm = section;
    this._watch(section);
    this._now.put(section, system, position, track);
  }

  /** At the pointer it goes when the view under it moves: what it was on is elsewhere. */
  private _watch(section: string): void {
    if (this.kind === 'page' || this._watched === section) return;
    this._unwatch?.();
    this._watched = section;
    this._unwatch = this.first.view.viewport(section).listen(() => this._hide());
  }

  private _hide(): void {
    this._stop();
    this._left.set(false);
    this._warm = undefined;
    this._now.hide();
  }

  /** One timer: asked for the same again it runs on, so a pointer that keeps moving is waited for no longer. */
  private _wait(shows: boolean, ms: number): void {
    if (this._timer !== undefined && this._timerShows === shows) return;
    this._stop();
    if (ms <= 0) {
      if (shows) this._put();
      else this._now.hide();
      return;
    }
    this._timerShows = shows;
    this._timer = DomHost.setTimeout(() => {
      this._timer = undefined;
      if (!shows) this._now.hide();
      else if (this._at.on && this.enabled.value) this._put();
    }, ms);
  }

  private _stop(): void {
    if (this._timer === undefined) return;
    DomHost.clearTimeout(this._timer);
    this._timer = undefined;
  }

  placed(at: LensAt | undefined): void {
    if (!at) return this._hide();
    this._at.section = at.section;
    this._at.system = at.system;
    this._at.position = at.position;
    this._at.track = at.track;
    this._put();
  }

  /** The follower's place is gone from the view. */
  lost(lens: LensModel): void {
    if (lens === this._now && lens.subject && this.kind === 'pointer') this._hide();
  }

  /** In the page it is always on something: where nothing was pointed at, the first letters. */
  private _rest(): void {
    if (this._disposed || this.kind !== 'page' || !this.enabled.value || this._now.picture.value) return;
    for (const s of this.first.view.resolved.value?.sections ?? []) {
      const axis = s.blocks ? s.blocks[0]?.axis : s.axis;
      const position = axis && elementAt(axis, 0);
      if (position === undefined) continue;
      this._now.put(s.address, axis!.system, position, undefined);
      if (this._now.picture.value) return;
    }
  }

  /** The positions a px of the first view stands for at a place: its block's strip's (a ring's arc, a row's block). */
  perPx(at: { readonly section: string; readonly system: string }): number {
    const { first } = this;
    const sections: readonly SectionLayout[] | undefined = first.frame?.layout.sections;
    if (sections)
      for (const s of sections) {
        if (s.section.address !== at.section) continue;
        const { strips } = s.placement;
        const block = blockIndex(s.section, at.system);
        for (let i = 0; i < strips.n; i++) if (block < 0 || strips.block[i] === block) return 1 / strips.axes[i].scale;
      }
    const v = first.view.get(at.section);
    return v && v.width > 0 ? (v.end - v.start) / v.width : 0;
  }

  // ---- one hover ----

  /**
   * A viewer's own hover changed: the rest show it. The first is told all of it (a lens's hovered item whole), the lenses
   * the position. What was given is not sent back.
   */
  private _heard(from: SeqViewer, lens?: LensModel): void {
    const { hover } = from;
    const { owner } = hover;
    if (this._telling || this._disposed || owner === this._join || owner === Mark) return;
    this._telling = true;
    try {
      const h = owner === undefined ? undefined : hover.current;
      // the follower going once the pointer is in a pin takes nothing of the pin's
      if (!h && this._teller !== from) return lens?.mark();
      this._teller = from;
      // a position is told as one: only the first is told the rest, and a host's hover has no position
      const loc = h && (from !== this.first || Number.isNaN(h.position)) ? hover.location() : undefined;
      if (from !== this.first) {
        if (!loc || isEmptyLocation(loc)) this.first.hover.clear(this._join);
        else if (this.first.hover.owner !== this._join || !this._told || !locationsEqual(this._told, loc)) {
          this._told = loc;
          this.first.hover.setLocation(loc, this._join);
        }
      }
      if (this._now.viewer !== from) this._now.light(h, loc, this._join);
      for (const p of this._pins.value) if (p.viewer !== from) p.light(h, loc, this._join);
      if (!h) lens?.mark();
    } finally {
      this._telling = false;
    }
  }

  // ---- pins ----

  pin(): Lens | undefined {
    const lens = this._now;
    if (this._disposed || !lens.shown.value) return undefined;
    this._stop();
    this._left.set(false);
    let n = 1;
    while (this._pins.value.some((p) => p.number.value === n)) n++;
    lens.pin(this.options.place?.pins ?? 'pointer', n);
    this._pins.set([...this._pins.value, lens]);
    const next = new LensModel(this);
    this._hear(next);
    this._follower.set(next);
    this._warm = undefined;
    // at the pointer it would repeat the pin: it waits for a move. The page's place is never empty
    const { subject } = lens;
    if (this.kind === 'page' && subject && this.enabled.value)
      next.put(subject.section, subject.system, lens.current.value ?? 0, subject.track);
    return lens;
  }

  closeAll(): void {
    for (const p of this._pins.value) this.close(p);
  }

  close(lens: LensModel): void {
    if (!this._pins.value.includes(lens)) return;
    this._pins.set(this._pins.value.filter((p) => p !== lens));
    const { hover } = lens.viewer;
    // what its pointer lit elsewhere goes with it
    if (hover.active) hover.clear(hover.owner);
    lens.end();
  }

  dispose(): void {
    if (this._disposed) return;
    this._disposed = true;
    this._stop();
    this._unwatch?.();
    for (const off of this._offs.splice(0)) off();
    this.first.hover.clear(this._join);
    for (const p of this._pins.value) p.end();
    this._pins.set([]);
    this._now.end();
  }
}

/** The index of a system's block, −1 in a section of none. */
function blockIndex(section: ResolvedSection, system: string): number {
  const blocks: readonly ResolvedBlock[] | undefined = section.blocks;
  if (!blocks) return -1;
  for (let i = 0; i < blocks.length; i++)
    if (blocks[i].axis.system === system || blocks[i].systems.includes(system)) return i;
  return -1;
}

/**
 * Small viewers over `of`'s document (_spec/models.md "Lenses"): one follows its pointer, any number are pinned. They end
 * with it. Without a place they are headless: `show` puts the follower on a position.
 */
export function createLenses(of: SeqViewer, options: LensOptions = {}): Lenses {
  return new LensesModel(of, options);
}
