/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { validRowsZoom } from './config.js';
import { clampSectionTops } from './section-scroll.js';
import type { SectionLit } from './section-lit.js';
import { type ReadonlyState, State } from '@molstar/core/reactive';
import { DomHost } from '@molstar/ui/dom/host';
import type { Issue } from '@molstar/core/repr/tree';
import type { Wanter } from '@molstar/seq-core/data';
import { type Frame, type FrameInput, type Placement, Renderer } from '@molstar/seq-core/render';
import type { SeqTokens } from '@molstar/seq-core/render';
import type { ResolvedView } from '@molstar/seq-core/view';
import type { HoverCardBehavior, RowsBehavior } from '@molstar/seq-viewer/behaviors';
import type { CanvasBackend } from '@molstar/seq-viewer/canvas';
import type { SeqViewer } from './viewer.js';
import type { FrameClock } from './viewer-clock.js';
import type { ViewerEmphasis } from './viewer-emphasis.js';
import type { ViewerMotion } from './viewer-motion.js';
import type { ViewerRails } from './viewer-rails.js';
import type { ViewerViewports } from './viewer-viewports.js';

// The viewer's frame (_spec/composition.md "Composition"): the renderer, made again when the model or the view changes; a
// frame lays the view out when anything it reads changed (else only the emphasis passes are redrawn, a hover), asks
// the store for what the layout wants, follows the content's height, re-hits a resting pointer, and the Canvas2D
// backend draws what changed. One reused input record: a warm frame allocates nothing.

const NoWants: readonly never[] = [];
/** How often a frame is laid out again for what came from memory as it was asked for. */
const MemoryRounds = 2;
/** How long a band waits before it says so, ms: a word there and gone again flickers. */
export const LoadingMs = 250;

type Mutable<T> = { -readonly [K in keyof T]: T[K] };

export class ViewerFrame {
  private _backend: CanvasBackend | undefined;
  private _renderer: Renderer | undefined;
  private _frame: Frame | undefined;
  /** The backend draws the base passes again on the next frame (a new backend, a token table). */
  private _baseDirty = true;
  private readonly _rendererFor: unknown[] = [];
  private _wanter: Wanter | undefined;
  private _contentHeight = 0;
  /** What the last layout wants was let go of (`_letGo`): asked for again by the next frame, laid out or not. */
  private _asksAgain = false;
  private readonly _size = { width: 0, height: 0 };
  private readonly _input = { size: this._size } as Mutable<FrameInput>;
  /** The turn that says the picture's bands wait, while they do, and whether it has come. */
  private _waitsTimer: unknown;
  private _waitsLong = false;
  private _lit: SectionLit | undefined;
  private _litLoading: Promise<void> | undefined;
  /** Bumped after every frame drawn: a navigator redraws over it. */
  private readonly _drawn = new State(0);
  readonly drawn: ReadonlyState<number> = this._drawn.asReadonly;

  constructor(
    private readonly viewer: SeqViewer,
    private readonly fixedDpr: number | undefined,
    private readonly clock: FrameClock,
    private readonly motion: ViewerMotion,
    /** The window and the viewports a frame reads, as the frame slot shows them. */
    private readonly viewports: ViewerViewports,
    private readonly rails: ViewerRails,
    private readonly emphasis: ViewerEmphasis,
    /** The layout's issues of the last frame, set when it lays out (`SeqViewer.layoutIssues`). */
    private readonly issues: State<readonly Issue[]>,
  ) {}

  /** The renderer of the last frame (made again when the model or the view changes). */
  get renderer(): Renderer | undefined {
    return this._renderer;
  }

  /** The last frame drawn. */
  get frame(): Frame | undefined {
    return this._frame;
  }

  /** Attaches the backend that draws the lists (none: the frame lays out and hit-tests only); it draws everything next. */
  useBackend(backend: CanvasBackend | undefined): void {
    this._backend = backend;
    this._baseDirty = true;
  }

  /** The token table changed: the renderer keeps its layout key's token version, the backend redraws. */
  setTokens(tokens: SeqTokens): void {
    if (this._renderer) this._renderer.tokens = tokens;
    this._baseDirty = true;
  }

  /** A section's placement in the last frame (its strips, what its layout's arithmetic reads), by address. */
  placementOf(section: string): Placement | undefined {
    const sections = this._frame?.layout.sections;
    if (!sections) return undefined;
    for (let i = 0; i < sections.length; i++) if (sections[i].section.address === section) return sections[i].placement;
    return undefined;
  }

  /** A folded section's lit item, its module loaded at the first call (undefined until it landed). */
  private _litOf(resolved: ResolvedView): Readonly<Record<string, string>> | undefined {
    if (this._lit) return this._lit.of(resolved);
    this._litLoading ??= import('./section-lit.js').then((m) => {
      this._lit = new m.SectionLit(this.viewer);
      this.viewer.schedule();
    });
    return undefined;
  }

  /** Lets go of what the store was asked for (the viewer retired). */
  dispose(): void {
    DomHost.clearTimeout(this._waitsTimer);
    this._wanter?.dispose();
  }

  /** Draws a frame now (`SeqViewer.draw`). */
  draw(): Frame | undefined {
    const viewer = this.viewer;
    if (viewer.retired) return undefined;
    // a drag-select's moves since the last frame, applied once, drawn by this frame: none asked for (_spec/models.md
    // "SelectionModel and HighlightModel", Drags)
    this.clock.applying = true;
    try {
      viewer.input?.applyDrag();
    } finally {
      this.clock.applying = false;
    }
    // over another viewer: its colors by the first's held domains, its images in the first's cache
    const over = viewer.over;
    const lent = over?.viewer.renderer;
    // the model the view is resolved over (a source's complexes in it: core's _spec "Overlay", Opened sources)
    const model = viewer.view.model.value;
    const resolved = viewer.view.resolved.value;
    if (!resolved || viewer.width <= 0) {
      this._letGo();
      this._waits(false);
      return undefined;
    }
    const config = viewer.config;
    const store = viewer.store;
    const context = viewer.context;
    const rr = this._rendererFor;
    if (!this._renderer || rr[0] !== model || rr[1] !== resolved || rr[2] !== lent || rr[3] !== context.renderConfig) {
      this._renderer = new Renderer({
        model,
        view: resolved,
        data: store.store,
        tokens: viewer.tokens,
        text: context.text,
        config: context.renderConfig,
        // the context's as they stand: an extension's coming or going resolves the view again, so a new renderer
        types: context.types,
        ...(context.schemes ? { theme: { schemes: context.schemes } } : {}),
        layouts: viewer.layouts,
        sizings: context.sizings,
        ...(context.trackSizing ? { trackSizing: context.trackSizing } : {}),
        ...(lent ? { images: lent.images, domains: { state: lent.layoutState, map: this._viewKey } } : {}),
      });
      rr[0] = model;
      rr[1] = resolved;
      rr[2] = lent;
      // another radius of the theme's is another layout (`SeqContext._round`)
      rr[3] = context.renderConfig;
      if (viewer.ambient) this._wanter = viewer.ambient;
      else {
        this._wanter?.dispose();
        this._wanter = store.store.wanter();
      }
    }
    const renderer = this._renderer;
    const dpr =
      this.fixedDpr ?? (config.canvas.dpr === 'device' ? (globalThis.devicePixelRatio ?? 1) : config.canvas.dpr);
    viewer.dpr = dpr;

    const { height: h } = config.canvas;
    const fixed = h !== 'content';
    const size = this._size;
    size.width = viewer.width;
    size.height = fixed ? h : Math.min(config.canvas.maxHeight, Math.max(this._contentHeight, 32));
    this.emphasis.update();
    const input = this._input;
    // every leading section its own viewport, read by its layout (_spec/composition.md "Composition"); the first's once
    const vp = this.viewports.window(resolved);
    const viewports = this.viewports.all(resolved);
    if (viewports) input.viewports = viewports;
    else delete input.viewports;
    const rails = this.rails;
    rails.update(resolved);
    // the rows' zoom the host configured (the rows rails' bounds and grips)
    input.rowsZoom = validRowsZoom(config.rows.zoom);
    if (rails.rails) {
      input.rails = rails.rails;
      input.railsActive = rails.active;
    } else {
      delete input.rails;
      delete input.railsActive;
    }
    // what each leading section showed: where the next motion starts (a motion is not settled while it runs)
    this.motion.laid(vp, viewports);
    input.dpr = dpr;
    input.settled = this.clock.quiet && viewer.settled.value;
    input.emphasis = this.emphasis.emphasis;
    input.cvdSafe = viewer.legends.cvdSafe.value;
    // a folded section's lit item (core's "Render", Track groups, A folded section): its words, one record while they hold
    // (`section-lit.ts`, lazy: loaded at the first folded section, the frame drawn again once it lands)
    let folded = false;
    for (let i = 0; i < resolved.sections.length && !folded; i++)
      folded = viewer.view.isSectionFolded(resolved.sections[i].address);
    const lit = folded ? this._litOf(resolved) : undefined;
    if (lit) input.lit = lit;
    else delete input.lit;
    // the host's text options (`setFillHeight`, `setTextDensity`)
    if (viewer.fillHeight === undefined) delete input.fillHeight;
    else input.fillHeight = viewer.fillHeight;
    if (viewer.mostHeight === undefined) delete input.mostHeight;
    else input.mostHeight = viewer.mostHeight;
    if (viewer.textDensity === 'compact') input.textDensity = 'compact';
    else delete input.textDensity;
    // the host's ruler numbering, its first viewer's for a lens (`setRulerNumbering`)
    const numbering = (viewer.over?.viewer ?? viewer).rulerNumbering.value;
    if (numbering !== undefined) input.rulerNumbering = numbering;
    else if (input.rulerNumbering !== undefined) delete input.rulerNumbering;
    // the header entries' parts (the `headers` behavior's, by name: a viewer without it bundles none of it)
    const headers = viewer.behaviors.get('headers')?.partsOf;
    if (headers) input.headers = headers;
    else if (input.headers) delete input.headers;
    // tier 2: the store's dynamic nodes (its version is part of the frame's key)
    input.overlay = viewer.overlays.overlay(viewer.spec.model.value, resolved, context);

    input.quietLoading = !this._waitsLong;

    let frame = renderer.frame(input);
    let rebuilt = frame.rebuilt;
    let laid = rebuilt;
    const again = this._asksAgain;
    for (let round = 0; ; round++) {
      if (!fixed) {
        const last = frame.layout.sections.at(-1);
        const content = last
          ? Math.ceil(last.y + last.height + context.renderConfig.inset + (frame.layout.pinnedPx ?? 0))
          : 32;
        if (content !== this._contentHeight) {
          this._contentHeight = content;
          size.height = Math.min(config.canvas.maxHeight, Math.max(content, 32));
          frame = renderer.frame(input);
          laid ||= frame.rebuilt;
        }
      }
      rebuilt ||= laid;
      if (!laid && !this._asksAgain) break;
      const answers = store.store.answersNow;
      this._want(frame.wants);
      // what is in memory is in already: laid out again now, not a frame later (_spec/composition.md "Composition", In
      // memory); what that layout wants more, twice at most, the rest in the frame the store's change asks for
      if (round === MemoryRounds || store.store.answersNow === answers) break;
      input.overlay = viewer.overlays.overlay(viewer.spec.model.value, resolved, context);
      frame = renderer.frame(input);
      laid = frame.rebuilt;
    }
    viewer.height = size.height;
    if (rebuilt || again) viewer.overlays.holdShown(frame.layout.shown);
    if (rebuilt) {
      viewer.counts.layouts++;
      // what the models read of the placement (a text's lines in view) follows the frame
      viewer.view.placed();
      // a scrolled band's stored top kept inside its lanes (by name: a viewer without the rows behavior bundles none)
      (viewer.behaviors.get('rows') as RowsBehavior | undefined)?.framed(frame.layout);
      // a section's stored scroll kept within its content (its tracks hidden or shrunk while scrolled)
      clampSectionTops(viewer.view, frame.layout);
      if (!this.clock.restDue) this.clock.changed();
      this.issues.set(frame.layout.issues);
      // legends at each still frame (a pan's frames derive none), compared structurally; one of the values in view waits
      // for its own layers' data, never for another's (_spec/commands.md "Legends")
      if (this.clock.quiet && !over)
        viewer.legends.update(
          frame.layout,
          viewer.view.resolved.value,
          // read again: this very layout may have asked for tiles
          store.store.settled.value ? undefined : this._coming(frame.wants),
        );
    }
    this._frame = frame;
    // the layout placed the view (its width): a rail that went idle or live with it is drawn so now (the window pass
    // alone: which rails can move is outside the key)
    const wasActive = rails.active;
    rails.update(resolved);
    if (rails.rails && rails.active !== wasActive) {
      input.railsActive = rails.active;
      frame = renderer.frame(input);
      this._frame = frame;
    }

    // a resting pointer is hit again once a frame the view moves under it (EC-143)
    // (what that frame laid out is still to be drawn: `rebuilt` is the layout's, not the emphasis redraw's)
    if (rebuilt && config.pointer.rehit) {
      this.clock.applying = true;
      const changed = viewer.input.rehit();
      this.clock.applying = false;
      if (changed) {
        this.emphasis.update();
        frame = renderer.frame(input);
        this._frame = frame;
      }
    }

    this._waits(frame.layout.waits === true);
    const backend = this._backend;
    if (backend) {
      backend.fonts.setStacks(renderer.tokens.fonts);
      this._baseDirty = backend.resize(size.width, size.height, dpr) || this._baseDirty;
      backend.draw(frame.lists, rebuilt || frame.base || this._baseDirty);
      this._baseDirty = false;
    }
    viewer.counts.frames++;
    this._drawn.set(this._drawn.value + 1);
    // the hover card follows the frame: a cursor's card after the frame that revealed it, none outliving a new layout
    // (by name: a viewer without the card bundles none of it)
    (viewer.behaviors.get('hoverCard') as HoverCardBehavior | undefined)?.framed(rebuilt);
    // the headers' geometry and parts follow the frame (by name, as the card)
    viewer.behaviors.get('headers')?.framed();
    this.motion.drawn();
    // the settled picture is drawn: it rests now, once
    this.clock.drawn();
    return frame;
  }

  /** Times a wait: past `LoadingMs` a frame of its own says it, whatever else changes meanwhile. */
  private _waits(on: boolean): void {
    if (on === (this._waitsTimer !== undefined)) return;
    DomHost.clearTimeout(this._waitsTimer);
    this._waitsTimer = on ? DomHost.setTimeout(this._saysWaits, LoadingMs) : undefined;
    this._waitsLong = false;
  }

  private readonly _saysWaits = (): void => {
    this._waitsLong = true;
    this.viewer.schedule();
  };

  /** A layer's key as the first viewer's view says it (made once: a closure in `draw` is a context a frame). */
  private readonly _viewKey = (key: string): string => this.viewer.over?.viewKey?.(key) ?? key;

  /** Asks the store for what a layout wants: at once, or as the view it stands over is asked (`SeqViewerOver.ask`). */
  private _want(wants: Frame['wants'], now = false): void {
    this._asksAgain = false;
    const over = this.viewer.over;
    if (over?.ask) over.ask(this._wanter!, wants, now);
    else this._wanter?.want(wants);
  }

  /** Asks at once for what the last layout wants, where the asking waits (`SeqViewerOver.ask`). */
  askNow(): void {
    if (this._frame && this.viewer.over?.ask) this._want(this._frame.wants, true);
  }

  /** Over another viewer and showing nothing: it wants nothing, and asks again for the picture it kept. */
  private _letGo(): void {
    const { over, ambient, overlays } = this.viewer;
    if (!over || !ambient || this._asksAgain || !this._renderer) return;
    this._asksAgain = true;
    if (over.ask) over.ask(ambient, NoWants, true);
    else ambient.want(NoWants);
    overlays.holdShown(NoWants);
  }

  /** The layers whose data in view are still coming: a source not open yet, a tile asked and not answered. */
  private _coming(wants: Frame['wants']): ReadonlySet<string> {
    const { store } = this.viewer.store;
    const out = new Set<string>();
    for (const w of wants) {
      if (w.layer === undefined || out.has(w.layer) || (w.priority ?? 'view') !== 'view') continue;
      const open = store.coverage(w.source) !== undefined;
      if (open ? store.keysOf(w).some((k) => store.get(k)?.status === 'pending') : !store.unopened(w.source))
        out.add(w.layer);
    }
    return out;
  }
}
