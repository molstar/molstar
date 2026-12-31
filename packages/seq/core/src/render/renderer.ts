/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { hashString } from '@molstar/core/data/util/hash-functions';
import { type Issue, issueOf } from '@molstar/core/repr/tree';
import { RenderIssues } from './issues.js';
import type { Coverage, DataEntry, Want } from '@molstar/seq-core/data';
import type { StaticModel } from '@molstar/seq-core/resolve';
import type { ResolvedView } from '@molstar/seq-core/view';
import type { Viewport } from './axis.js';
import type { ThemeContext } from './channels.js';
import { type LayerColors, layerColors, viewTheme } from './layer-color.js';
import { DefaultRenderConfig, type RenderConfig } from './config.js';
import { DrawLists, EmphasisPasses, type PassName } from './draw-lists.js';
import { ImageCache } from './images.js';
import type { RowsZoom } from './rail.js';
import {
  coverageRead,
  EmptyOverlay,
  type Emphasis,
  type LayerType,
  type Overlay,
  type StoreReader,
} from './layer-type.js';
import type { SectionLayoutType } from './layout/types.js';
import type { TextMetrics } from './text.js';
import { themeLocations } from './theme-locations.js';
import type { SeqTokens } from './tokens.js';
import { drawView, type HeldDomains, type LayoutInput, LayoutState, layoutView, type ViewLayout } from './tracks.js';

// Frames keyed by what they read (_spec/render-rows.md "Render", The key): the model's hash, the view, the size, the
// viewport, the device pixel ratio, the token table's version, the text metrics' version, the overlay's version, whether
// the view settled, the config, and the versions of the store entries the last layout read. An equal key reuses the
// layout and the lists and redraws only the emphasis passes (a hover); anything else lays out again into the same
// buffers. The check compares the parts as they are, building nothing: a hover allocates nothing once warm
// ("Nothing allocated once warm"); the key's string is made when the lists are rebuilt.

/** The passes an emphasis redraw draws when the selection's tint is under the data and the selection changed. */
const BaseAndEmphasisPasses: readonly PassName[] = ['background', 'data', ...EmphasisPasses];

export interface RendererOptions {
  readonly model: StaticModel;
  readonly view: ResolvedView;
  readonly data: StoreReader;
  readonly tokens: SeqTokens;
  readonly text: TextMetrics;
  readonly config?: RenderConfig;
  /**
   * The layer types it draws, by name: the composition's registry (_spec/context.md "Context"), never a built-in table
   * (`BuiltInLayerTypes` of `render/built-ins` is the default compositions' list). A layer of no type here is said.
   */
  readonly types: Readonly<Record<string, LayerType<any, any>>>;
  /**
   * The section layouts by name, the composition's registry (`BuiltInLayouts` the default list): the viewer's navigation
   * reads the same (`LayoutSource`). A layout not here is said; its section is laid out as tracks.
   */
  readonly layouts: Readonly<Record<string, SectionLayoutType<any>>>;
  /** The track sizings a section's `heights` may name past the built-ins (the composition's registry), and the host's port. */
  readonly sizings?: LayoutInput['sizings'];
  readonly trackSizing?: LayoutInput['trackSizing'];
  /**
   * A navigator's picture (no label lane).
   * @internal
   */
  readonly picture?: boolean;
  /** The schemes and measures the themes read (the built-ins by default): the composition's registry entries. */
  readonly theme?: Partial<Pick<ThemeContext, 'schemes' | 'measures'>>;
  /** The shared image cache (_spec/render.md "Render", The shared reduction): another renderer's (a navigator's view). */
  readonly images?: ImageCache;
  /**
   * Another renderer's held domains (its `layoutState`, keys mapped): a navigator's picture colors by its view's
   * (_spec/render-layout.md "Render", Navigators). Their version is part of the key.
   */
  readonly domains?: HeldDomains;
}

export interface FrameInput {
  readonly size: { readonly width: number; readonly height: number };
  readonly viewport?: Viewport;
  /** A section's own window by its address, before `viewport` (an export placing sections one by one). */
  readonly viewports?: Readonly<Record<string, Viewport>>;
  readonly dpr?: number;
  readonly settled?: boolean;
  readonly overlay?: Overlay;
  readonly emphasis?: Emphasis;
  /** The reader's color-blind substitution (`theme.cvdSafe`): part of the key, never the spec. */
  readonly cvdSafe?: boolean;
  /** Lays out a text section's every line, its box its content (an export: the figure). */
  readonly figure?: boolean;
  /**
   * The page height a text section of `height: fill` fills (a host's room for the view: a band's pane), px; its lines
   * scroll inside past it. Absent: such a text is capped by `section.maxPx`. Part of the key.
   */
  readonly fillHeight?: number;
  /**
   * The most the view may take of its host, px (a band that grows with its content up to a cap): a ring fits what is
   * left of it below its top, its written `height` too, for a circle cut off is no picture and nothing says it scrolls.
   * Absent: a ring goes by its width alone. Not `fillHeight`, the room as it is now: a ring fitted to that would never
   * grow again. Part of the key.
   */
  readonly mostHeight?: number;
  /** A text section's density: `compact` shorter lines (its bands and gaps tighter); `regular` when absent. In the key. */
  readonly textDensity?: 'regular' | 'compact';
  /**
   * The numbering the host has the rulers count by (its id: `author`), where a ruler names none of its own and its
   * system has it; elsewhere ordinals, with no issue (_spec/render-layer-types.md "Render", Layer types).
   */
  readonly rulerNumbering?: string;
  /**
   * The bands that wait for all they show do not say "Loading" yet: a short wait's word would flicker
   * (`ViewLayout.waits` tells the caller there is one). Outside the key: it draws the data again, no layout.
   */
  readonly quietLoading?: boolean;
  /** Draws the windows a figure leaves out by default (a ring's, in an export: `export.window`). */
  readonly windows?: boolean;
  /**
   * The clades each rows layer folds, by its track's address, where its band gives none (an export's `folds`): part of
   * the key by identity. A renderer keeps them for its life (an export's are one set).
   */
  readonly folds?: Readonly<Record<string, readonly string[]>>;
  /** Each section's folded track groups, where its viewport gives none (an export's `groups`): part of the key. */
  readonly groups?: Readonly<Record<string, readonly string[]>>;
  /** A folded section's lit item in words, by section address (the host's): part of the key by identity. */
  readonly lit?: Readonly<Record<string, string>>;
  /**
   * The sections that draw a ruler rail, by address (_spec/render-layout.md "Render", Navigators): part of the key by
   * identity (a caller keeps the record while it holds). Which of them can move (`railsActive`) is not: it is set on
   * the rails each frame, an emphasis redraw included, so idle wakes with no relayout.
   */
  readonly rails?: Readonly<Record<string, unknown>>;
  readonly railsActive?: Readonly<Record<string, boolean>>;
  /**
   * The host's rows zoom (the viewer's `rows.zoom`): the bounds and the on/off of the rows rails' grips; part of the
   * key by identity (a caller keeps the record while it holds). Absent: `DefaultRowsZoom`.
   */
  readonly rowsZoom?: RowsZoom;
  /**
   * Each header's parts (_spec/render-tracks.md "Render", Track headers: `LayoutInput.headers`): part of the key by identity (a
   * caller makes a new one when its entries or their state change).
   */
  readonly headers?: LayoutInput['headers'];
}

/**
 * A frame's lists, layout and key. Valid until the next `frame` call: the lists are the renderer's, reused, and
 * so is the record, its fields set again (a hover makes no object). Copy what you keep.
 */
export interface Frame {
  readonly lists: DrawLists;
  readonly layout: ViewLayout;
  /** The draw lists' key. */
  readonly key: string;
  /** Whether this frame laid out again (else only the emphasis passes were drawn). */
  readonly rebuilt: boolean;
  /**
   * Whether the base passes (`background`, `data`) were drawn again: on a rebuild, and on an emphasis redraw whose
   * selection changed while its tint is drawn under the data (`emphasis.selectionPlace: 'under'`).
   */
  readonly base: boolean;
  /** What the layout needs from the store. */
  readonly wants: readonly Want[];
}

/** The parts of a frame's key that come from its input and the renderer (the store's reads apart). */
class KeyParts {
  model = '';
  view = '';
  width = Number.NaN;
  height = Number.NaN;
  dpr = Number.NaN;
  viewport = false;
  viewports: Readonly<Record<string, Viewport>> | undefined = undefined;
  start = Number.NaN;
  end = Number.NaN;
  tokens = Number.NaN;
  text = Number.NaN;
  overlay = Number.NaN;
  settled = false;
  cvdSafe = false;
  figure = false;
  fillHeight = Number.NaN;
  mostHeight = Number.NaN;
  compact = false;
  rulerNumbering: string | undefined = undefined;
  windows = false;
  folds: FrameInput['folds'] = undefined;
  groups: FrameInput['groups'] = undefined;
  lit: FrameInput['lit'] = undefined;
  rails: FrameInput['rails'] = undefined;
  rowsZoom: FrameInput['rowsZoom'] = undefined;
  headers: FrameInput['headers'] = undefined;
  /** Bumped when `headers` changes: the key's text. */
  headersVersion = 0;
  domains = Number.NaN;

  // the parts are read from their objects here, never passed as numbers (a call boxes the numbers it is passed)

  /** Whether they equal a frame's. */
  equals(r: Renderer, input: FrameInput) {
    const vp = input.viewport;
    return (
      this.model === r.options.model.hash &&
      this.view === r.options.view.address &&
      this.width === input.size.width &&
      this.height === input.size.height &&
      this.dpr === (input.dpr ?? 1) &&
      this.viewport === (vp !== undefined) &&
      (vp === undefined || (this.start === vp.start && this.end === vp.end)) &&
      this.viewports === input.viewports &&
      this.tokens === r.tokens.version &&
      this.text === r.options.text.version &&
      this.overlay === (input.overlay ?? EmptyOverlay).version &&
      this.settled === (input.settled ?? false) &&
      this.cvdSafe === (input.cvdSafe ?? false) &&
      this.figure === (input.figure ?? false) &&
      // undefined asked first: a number field compared with undefined is boxed
      (input.fillHeight === undefined ? Number.isNaN(this.fillHeight) : this.fillHeight === input.fillHeight) &&
      (input.mostHeight === undefined ? Number.isNaN(this.mostHeight) : this.mostHeight === input.mostHeight) &&
      this.compact === (input.textDensity === 'compact') &&
      this.rulerNumbering === input.rulerNumbering &&
      this.windows === (input.windows ?? false) &&
      this.folds === input.folds &&
      this.groups === input.groups &&
      this.lit === input.lit &&
      this.rails === input.rails &&
      this.rowsZoom === input.rowsZoom &&
      this.headers === input.headers &&
      this.domains === (r.options.domains?.state.domainsVersion ?? 0)
    );
  }

  set(r: Renderer, input: FrameInput) {
    this.model = r.options.model.hash;
    this.view = r.options.view.address;
    this.width = input.size.width;
    this.height = input.size.height;
    this.dpr = input.dpr ?? 1;
    this.viewport = input.viewport !== undefined;
    this.viewports = input.viewports;
    this.start = input.viewport?.start ?? Number.NaN;
    this.end = input.viewport?.end ?? Number.NaN;
    this.tokens = r.tokens.version;
    this.text = r.options.text.version;
    this.overlay = (input.overlay ?? EmptyOverlay).version;
    this.settled = input.settled ?? false;
    this.cvdSafe = input.cvdSafe ?? false;
    this.folds = input.folds;
    this.groups = input.groups;
    this.lit = input.lit;
    this.figure = input.figure ?? false;
    this.fillHeight = input.fillHeight ?? Number.NaN;
    this.mostHeight = input.mostHeight ?? Number.NaN;
    this.compact = input.textDensity === 'compact';
    this.rulerNumbering = input.rulerNumbering;
    this.windows = input.windows ?? false;
    this.rails = input.rails;
    this.rowsZoom = input.rowsZoom;
    if (this.headers !== input.headers) {
      this.headers = input.headers;
      this.headersVersion++;
    }
    this.domains = r.options.domains?.state.domainsVersion ?? 0;
  }

  /** The key's text (the store's reads appended by the caller). */
  toString(configKey: string): string {
    let vp = this.viewport ? `${this.start}:${this.end}` : 'all';
    if (this.viewports)
      for (const [a, v] of Object.entries(this.viewports).sort(([x], [y]) => (x < y ? -1 : 1)))
        vp += `|${a}=${v.start}:${v.end}${v.scale !== undefined ? `@${v.scale}` : ''}${v.top ? `^${v.top}` : ''}${v.folded !== undefined ? `~${v.folded}` : ''}`;
    return [
      this.model,
      this.view,
      `${this.width}x${this.height}@${this.dpr}`,
      vp,
      this.tokens,
      this.text,
      this.overlay,
      this.settled ? 's' : 'm',
      this.cvdSafe ? 'cvd' : '',
      this.figure ? 'figure' : '',
      Number.isNaN(this.fillHeight) ? '' : `fill:${this.fillHeight}`,
      Number.isNaN(this.mostHeight) ? '' : `most:${this.mostHeight}`,
      this.compact ? 'compact' : '',
      this.rulerNumbering ? `ruler:${this.rulerNumbering}` : '',
      this.windows ? 'windows' : '',
      this.rails ? `rails:${Object.keys(this.rails).sort().join(',')}` : '',
      this.rowsZoom ? `rows:${this.rowsZoom.minPx}:${this.rowsZoom.maxPx}:${this.rowsZoom.enabled}` : '',
      this.headers ? `headers:${this.headersVersion}` : '',
      this.lit ? `lit:${JSON.stringify(this.lit)}` : '',
      configKey,
    ].join('|');
  }
}

/** Sets which rails can move (outside the key: an idle flip redraws the window pass alone). */
function railsActive(layout: ViewLayout, active: FrameInput['railsActive']): void {
  const s = layout.sections;
  for (let i = 0; i < s.length; i++) {
    const rs = s[i].rails;
    for (let j = 0; rs && j < rs.length; j++) rs[j].active = active?.[rs[j].key] === true;
    // a rows rail is idle while every row is shown, whatever the view can do
    const rows = s[i].rowsRails;
    for (let j = 0; rows && j < rows.length; j++) rows[j].active = active?.[rows[j].key] === true && !rows[j].whole;
  }
}

/**
 * What a polar warp reduced in the frame's data pass (an image's rows on a ring: `seq.render.ring.image`), said
 * once a section among the layout's issues (_spec/render-layout.md "Render", Rings layout).
 */
function refusedImages(layout: ViewLayout): void {
  for (const s of layout.sections) {
    const w = s.placement.warpOf?.(0);
    if (!w?.reduced || layout.issues.some((i) => i.code === 'seq.render.ring.image' && i.address === s.section.address))
      continue;
    (layout.issues as Issue[]).push(
      issueOf(RenderIssues, 'seq.render.ring.image', 'Rows reduced on the ring', {
        address: s.section.address,
        hint: RenderIssues.codes['seq.render.ring.image'].hint,
      }),
    );
  }
}

/** A frame the renderer returns again: one for its layouts, one for its emphasis redraws. */
interface ReusedFrame {
  lists: DrawLists;
  layout: ViewLayout;
  readonly key: string;
  rebuilt: boolean;
  base: boolean;
  wants: readonly Want[];
}

/**
 * What a layout read, each once with what was read last, its lists kept from layout to layout: a map cleared and filled
 * again makes its table again each time.
 */
class ReadLog<T> {
  readonly keys: string[] = [];
  readonly values: T[] = [];
  n = 0;
  /** Where a key was last put: in this layout's lists only while it is there still. */
  private readonly at = new Map<string, number>();
  begin(): void {
    this.n = 0;
    if (this.at.size > 1024 + 4 * this.keys.length) this.at.clear();
  }
  set(key: string, value: T): void {
    const i = this.at.get(key);
    if (i !== undefined && i < this.n && this.keys[i] === key) {
      this.values[i] = value;
      return;
    }
    if (i !== this.n) this.at.set(key, this.n);
    this.keys[this.n] = key;
    this.values[this.n++] = value;
  }
}

function reusedFrame(lists: DrawLists, layout: ViewLayout, rebuilt: boolean): ReusedFrame {
  return {
    lists,
    layout,
    get key() {
      return lists.key;
    },
    rebuilt,
    base: rebuilt,
    wants: [],
  };
}

export class Renderer {
  tokens: SeqTokens;
  readonly lists: DrawLists;
  private readonly state = new LayoutState();

  /** What the layouts keep between frames (its held domains: a navigator over this view reads them). */
  get layoutState(): LayoutState {
    return this.state;
  }

  /**
   * Its view's layers' color channels as its frames compile them (_spec/render-layer-types.md "Render", Layer colors): its schemes
   * and measures, the reader's substitution of its last frame, its held domains (another renderer's when it reads
   * those). What a host colors a structure by a track with (`@molstar/seq-core/structure`'s `colorRuns`).
   */
  layerColors(): LayerColors {
    const d = this.options.domains;
    return layerColors(
      this.options.view,
      viewTheme(
        this.options.view,
        { ...this.options.theme, cvdSafe: this.parts.cvdSafe },
        d ? (key) => d.state.domains.get(d.map(key)) : (key) => this.state.domains.get(key),
        undefined,
        themeLocations(this.options.model, this.overlay),
      ),
    );
  }
  /** What the sources had brought by its last frame. */
  private overlay: Overlay = EmptyOverlay;
  private readonly config: RenderConfig;
  /** The shared image cache of its frames (every layer's image tiles, one budget). */
  readonly images: ImageCache;
  private readonly configKey: string;
  private layout: ViewLayout | undefined;
  private readonly parts = new KeyParts();
  private readonly reads = new ReadLog<number>();
  private readonly coverages = new ReadLog<Coverage | undefined>();
  /** The store's refusals when laid out (`StoreReader.refusals`): a change lays the view out again. */
  private refusals: number | undefined;
  private emphasisFrame: ReusedFrame | undefined;
  private builtFrame: ReusedFrame | undefined;
  /** The selection the base passes were last drawn with (its tint under the data). */
  private baseSelection: unknown;
  private baseProjected: unknown;
  private baseHighlights: unknown;
  private readonly reader: StoreReader;

  constructor(readonly options: RendererOptions) {
    this.tokens = options.tokens;
    this.config = options.config ?? DefaultRenderConfig;
    this.images = options.images ?? new ImageCache(this.config.imageBytes);
    this.lists = new DrawLists(this.config.internedStrings);
    this.configKey = (hashString(JSON.stringify(this.config)) >>> 0).toString(16);
    const data = options.data;
    this.reader = {
      origin: data.origin ?? data,
      ...(data.settings ? { settings: data.settings } : {}),
      coverage: (s) => {
        const c = data.coverage(s);
        // a source whose opening failed is read as such: the layout is made again when it opens or fails
        this.coverages.set(s, coverageRead(data, s, c));
        return c;
      },
      ...(data.unopened ? { unopened: (s: string) => data.unopened!(s) } : {}),
      keysOf: (w) => data.keysOf(w),
      ...(data.tooMany ? { tooMany: (w: Want) => data.tooMany!(w) } : {}),
      ...(data.tilesOf ? { tilesOf: (w: Want) => data.tilesOf!(w) } : {}),
      ...(data.layerRefused ? { layerRefused: (l: string) => data.layerRefused!(l) } : {}),
      ...(data.layerLoad ? { layerLoad: (w: readonly Want[]) => data.layerLoad!(w) } : {}),
      get refusals() {
        return data.refusals;
      },
      get: (k): DataEntry | undefined => {
        const e = data.get(k);
        this.reads.set(k, e?.version ?? -1);
        return e;
      },
    };
  }

  private theme: LayoutInput['theme'];
  /** The options' theme with the reader's substitution, one while that holds. */
  private themeOf(cvdSafe: boolean): LayoutInput['theme'] {
    if (this.theme?.cvdSafe !== cvdSafe) this.theme = { ...this.options.theme, cvdSafe };
    return this.theme;
  }

  /** Whether the entries and coverages the last layout read are as they were. */
  private readsHold(): boolean {
    const data = this.options.data;
    const { reads, coverages } = this;
    for (let i = 0; i < reads.n; i++) if ((data.get(reads.keys[i])?.version ?? -1) !== reads.values[i]) return false;
    for (let i = 0; i < coverages.n; i++) {
      const s = coverages.keys[i];
      if (coverageRead(data, s, data.coverage(s)) !== coverages.values[i]) return false;
    }
    if (data.refusals !== this.refusals) return false;
    return true;
  }

  /**
   * Lays the view out for the input (or, with an equal key, redraws the emphasis passes alone) into the renderer's
   * lists. The returned frame is valid until the next call: copy what you keep.
   */
  frame(input: FrameInput): Frame {
    const { model, view } = this.options;
    const dpr = input.dpr ?? 1;
    const overlay = input.overlay ?? EmptyOverlay;
    this.overlay = overlay;
    const parts = this.parts;
    if (this.layout && parts.equals(this, input) && this.readsHold()) {
      // the tints under the data are in the background pass: a changed selection or highlight draws the base again
      const e = input.emphasis;
      const quiet = input.quietLoading === true;
      const base =
        (this.layout.waits === true && this.layout.quietLoading !== quiet) ||
        (this.config.emphasis.selectionPlace === 'under' &&
          (e?.selection !== this.baseSelection ||
            e?.projected?.selection !== this.baseProjected ||
            e?.highlights !== this.baseHighlights));
      if (base) this.layout.quietLoading = quiet;
      if (base) {
        this.baseSelection = e?.selection;
        this.baseProjected = e?.projected?.selection;
        this.baseHighlights = e?.highlights;
      }
      railsActive(this.layout, input.railsActive);
      drawView(this.layout, this.lists, e, base ? BaseAndEmphasisPasses : EmphasisPasses);
      const f = (this.emphasisFrame ??= reusedFrame(this.lists, this.layout, false));
      f.base = base;
      f.layout = this.layout;
      f.wants = this.layout.wants;
      return f;
    }
    this.reads.begin();
    this.coverages.begin();
    const layout = layoutView(
      {
        model,
        view,
        size: input.size,
        viewport: input.viewport,
        viewports: input.viewports,
        dpr,
        tokens: this.tokens,
        text: this.options.text,
        config: this.config,
        data: this.reader,
        overlay,
        settled: input.settled ?? false,
        types: this.options.types,
        layouts: this.options.layouts,
        sizings: this.options.sizings,
        trackSizing: this.options.trackSizing,
        picture: this.options.picture ? true : undefined,
        theme: this.themeOf(input.cvdSafe ?? false),
        figure: input.figure ? true : undefined,
        fillHeight: input.fillHeight,
        mostHeight: input.mostHeight,
        textDensity: input.textDensity === 'compact' ? 'compact' : undefined,
        rulerNumbering: input.rulerNumbering,
        windows: input.windows ? true : undefined,
        folds: input.folds,
        groups: input.groups,
        lit: input.lit,
        rails: input.rails,
        rowsZoom: input.rowsZoom,
        headers: input.headers,
        domains: this.options.domains,
        images: this.images,
      },
      this.state,
    );
    this.layout = layout;
    parts.set(this, input);
    railsActive(layout, input.railsActive);
    layout.waits = false;
    layout.quietLoading = input.quietLoading === true;
    drawView(layout, this.lists, input.emphasis);
    refusedImages(layout);
    this.baseSelection = input.emphasis?.selection;
    this.baseProjected = input.emphasis?.projected?.selection;
    this.baseHighlights = input.emphasis?.highlights;
    this.refusals = this.options.data.refusals;
    this.lists.keyOf = this.keyText;
    const f = (this.builtFrame ??= reusedFrame(this.lists, layout, true));
    f.layout = layout;
    f.wants = layout.wants;
    return f;
  }

  /** The last layout's key as text (`DrawLists.key`): what its parts and its reads were. */
  private readonly keyText = (): string => {
    const { reads } = this;
    let sig = '';
    for (const line of Array.from({ length: reads.n }, (_, i) => `${reads.keys[i]}=${reads.values[i]};`).sort())
      sig += line;
    sig += `refusals=${this.refusals ?? 0};`;
    return `${this.parts.toString(this.configKey)}|${(hashString(sig) >>> 0).toString(16)}`;
  };
}
