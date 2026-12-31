/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type Listenable, ReactiveModel, type ReadonlyState, State } from '@molstar/core/reactive';
import { createSeqSpec } from '@molstar/seq-core/lang';
import { type Issue, issueOf, type Node } from '@molstar/core/repr/tree';
import { quoted } from '@molstar/core/repr/schema';
import {
  composeSeqContext,
  type SeqContext,
  type SeqExtension,
  type SeqRegistryEntry,
} from '@molstar/seq-core/context';
import type { Wanter } from '@molstar/seq-core/data';
import {
  type Emphasis,
  type Frame,
  type Hit as RenderHit,
  type Placement,
  type Renderer,
  type RendererOptions,
  type RenderSvgOptions,
  type RenderSvgResult,
  type Viewport as RenderViewport,
  hitView,
  textMinScale,
} from '@molstar/seq-core/render';
import { labelColumnWidth } from '@molstar/seq-core/render/tracks';
import { locationOfResult } from '@molstar/seq-core/query';
import { EmptyOverlay, type Lengths, sourceLengths } from '@molstar/seq-core/resolve';
import { mapsEqual } from '@molstar/core/util/map';
import { nearest } from '@molstar/core/util/nearest';
import type { SeqTokens } from '@molstar/seq-core/render';
import type { StepViewport, TransitionPlan } from '@molstar/seq-core/story';
import { opensComplexes, type ResolvedView, resolveViews } from '@molstar/seq-core/view';
import type { CommandDefinition, CommandResult } from '@molstar/ui/commands/types';
import { DomHost } from '@molstar/ui/dom/host';
import { bindingTable, DefaultActions, type BindingTable, BindingPresets } from '@molstar/seq-viewer/bindings';
import type { CanvasBackend } from '@molstar/seq-viewer/canvas';
import { type ViewerConfig, viewerConfigOf } from '@molstar/seq-viewer/config';
import {
  AddressModel,
  HighlightModel,
  HoverModel,
  type OverlaySlot,
  SelectionModel,
  SpecModel,
  sameIssues,
  StoreModel,
  unobservedRanges,
  ViewModel,
} from '@molstar/seq-viewer/models';
import type { AddressingBehavior, LinkRun } from '@molstar/seq-viewer/behaviors';
import type { SearchModel } from './search.js';
import type { SeqAnimationParticipant } from '@molstar/seq-viewer/ports';
import { cardTitles, composeCard, describerFor } from './describe.js';
import { frameAnimation } from './animation.js';
import { ViewerInput } from './input.js';
import { LegendModel } from './legends.js';
import { BridgeView } from './models/bridge-hooks.js';
import { type HiddenTrackEntry, hiddenTracksState } from './models/hidden-tracks.js';
import { type RowSortEntry, rowSortState } from './models/row-sort.js';
import { ViewerIssues } from './issues.js';
import { modelIssuesState } from './model-issues.js';
import type {
  BehaviorContext,
  BehaviorHandle,
  BehaviorProvider,
  SeqViewerExtension,
  SeqViewerSpec,
} from './viewer-spec.js';
import type { HeaderGeometry, SeqViewerRegistryEntry } from './header-entries.js';
import type { ViewerExtensions } from './viewer-extend.js';
import { mountCanvas } from './mount.js';
import type { NavigatorDef, NavigatorModel } from './navigator.js';
import { behaviorOf, createBehaviors, listedActions } from './viewer-behaviors.js';
import { FrameClock } from './viewer-clock.js';
import { ViewerEmphasis } from './viewer-emphasis.js';
import { markElement } from './sequence-call.js';
import { snapOfCodons } from './models/snap-codons.js';
import { ViewerFrame } from './viewer-frame.js';
import { ViewerViewports } from './viewer-viewports.js';
import { ViewerMotion } from './viewer-motion.js';
import { borrowedConfig, borrowedContext, type SeqViewerOver } from './viewer-over.js';
import { ViewerRails } from './viewer-rails.js';
import { holdSelection, revealLinked } from './viewer-selection.js';

// The viewer (_spec/composition.md "Composition"): composed from a spec by `createSeqViewer`, as a Mol* plugin is: the
// context (registry, configuration, ports) first, then the models, the bindings and the behaviors, then the UI. Frames
// and time are `DomHost`'s. This module composes and wires; each concern is a collaborator beside it, given what it
// reads: the behaviors (`viewer-behaviors.ts`), the frame clock (`viewer-clock.ts`), motion, the frame slot
// and the viewports a frame reads as it shows them (`viewer-motion.ts`), the rails and navigators
// (`viewer-rails.ts`), the emphasis (`viewer-emphasis.ts`), what a selection moves (`viewer-selection.ts`) and the
// frame itself (`viewer-frame.ts`): the renderer lays the view out (or, for a hover, redraws the emphasis passes
// alone) and the Canvas2D backend draws what changed.

const NeverAborted = new AbortController().signal;

/** The registry's kinds the viewer reads itself (the rest the core's context composes). */
const ViewerKinds: ReadonlySet<string> = new Set(['header-action', 'card-provider', 'lens-picture']);

/** A command a behavior provides, with the context it runs in. */
export type ViewerCommand = CommandDefinition<any>;

/**
 * A command that ran (`commandRan`): its id, a count, and its message when it ran at once (a command that moves the
 * keyboard cursor and says where, `rondo:partner`'s, is said by the announcer).
 */
export interface CommandRan {
  readonly id: string;
  readonly n: number;
  readonly message?: string;
}

export class SeqViewer extends ReactiveModel {
  /** What it stands over (`SeqViewerSpec.over`): the first viewer, whose document this one shows. */
  readonly over: SeqViewerOver | undefined;
  readonly context: SeqContext;
  /** The spec's registry as listed: the core's entries and the viewer's own kinds (header entries). */
  readonly registry: readonly SeqViewerRegistryEntry[];
  readonly config: ViewerConfig;
  readonly spec: SpecModel;
  readonly view: ViewModel;
  readonly hover: HoverModel;
  readonly store: StoreModel;
  /** The selection (session state): what the selection pass draws. */
  readonly selection: SelectionModel;
  /** Named highlight channels (session state). */
  readonly highlight: HighlightModel;
  /** The legends (derived on settle), the hovered entry and the reader's color-blind substitution. */
  readonly legends: LegendModel;
  /** Addresses in the spec shown: resolved, acted on, linked; the refs; the selection and the focus as addresses. */
  readonly addresses: AddressModel;
  /**
   * Aborted when the viewer retires (_spec/composition.md "Composition", Retire), before its models are: what a helper over
   * the viewer (`linkStructure`) ends with.
   */
  readonly retiredSignal: AbortSignal;
  /** The binding table: the spec's, and a layer for each extension's bindings (`extend` makes it again). */
  bindings: BindingTable;
  readonly input: ViewerInput;
  /** The behaviors' handles by provider name. */
  readonly behaviors = new Map<string, any>();
  /** The commands the behaviors provide. */
  readonly commands: ViewerCommand[] = [];
  /** The layout's issues of the last frame (a color it cannot read, a layer it cannot draw). */
  readonly layoutIssues: ReadonlyState<readonly Issue[]>;
  /** The model's issues as the viewer says them: one of an address still pending held back (`model-issues.ts`). */
  readonly modelIssues: ReadonlyState<readonly Issue[]>;
  /**
   * Each section's hidden tracks from the spec, in its order (address, label, section); its change is the event. The
   * view draws nothing for them: the application lists and restores them (`mountHiddenTracks`, `track.show`).
   */
  readonly hiddenTracks: ReadonlyState<readonly HiddenTrackEntry[]>;
  /**
   * Each rows layer the spec orders by a column (layer, track, field, direction); its `listen` is the change event.
   * The view draws no control for it: the host lists it and clears it (`rows.unsort`).
   */
  readonly rowSort: ReadonlyState<readonly RowSortEntry[]>;
  /** The viewer's own: a gesture that needs a behavior the spec does not list, once each. */
  readonly behaviorIssues: ReadonlyState<readonly Issue[]>;
  /**
   * Moves once each time the picture comes to rest: when the frame laid out settled is drawn, `canvas.settleMs` after the
   * view's last move; or `canvas.settleMs` after the last layout that changed what is drawn while the view was still
   * (data arriving, the content's height): what follows the picture waits for it.
   */
  readonly rested: ReadonlyState<number>;
  /**
   * Moves (a new record each time) after each command has run, whether or not it changed anything: what says what a
   * key did when the state it moves stays (the announcements: a cursor key at the end of its axis).
   */
  readonly commandRan: ReadonlyState<CommandRan>;
  /** Moves at a press, the wheel, Esc and the focus leaving the canvas: what floats at the pointer goes. */
  readonly interrupted = new State(0);
  /** The canvas's element while it is mounted (`mountCanvas`): what a part over the canvas is put in. */
  readonly element = new State<HTMLElement | undefined>(undefined);
  /**
   * A part's state said once, politely (`notify`: a ring's links loading, why they failed): each a new record, so equal
   * words are said again; the announcer says it (_spec/behaviors.md "Input", Announcements).
   */
  readonly notice: ReadonlyState<{ readonly n: number; readonly text: string }>;

  /** Moves to the token table's version each time the tokens change (`setTokens`): what follows the picture redraws. */
  readonly tokensVersion: ReadonlyState<number>;
  /** The token table the frames and the SVG are drawn with: the context's, or the root's CSS when mounted. */
  tokens: SeqTokens;
  private _ownTokens: SeqTokens | undefined;

  /**
   * Whether what this viewer's picture reads has arrived: the store's own state, or over another viewer its own wants'
   * alone (_spec/composition.md "Composition", Over another viewer).
   */
  readonly settled: ReadonlyState<boolean>;
  /** Its part of the store's overlay (`StoreModel.overlaySlot`). @internal */
  readonly overlays: Pick<OverlaySlot, 'overlay' | 'holdShown'>;
  /** Over another viewer: its one want set, left out of the store's settled state. @internal */
  readonly ambient: Wanter | undefined;
  /** A backend draws it: its tokens are read from the page. */
  private _drawnTo = false;

  /** The canvas's size in CSS px (the data's width and the content's height by default). */
  width = 0;
  height = 0;
  /** The device pixel ratio of the last frame. */
  dpr = 1;
  /**
   * The section layouts by name, the spec's registry's (and its extensions'): one map the frames draw with and the
   * view's moves navigate by (a section naming another is laid out as tracks, and said).
   */
  get layouts(): RendererOptions['layouts'] {
    return this.context.layouts;
  }
  /** Frames drawn and layouts made: what a test or a profile reads. */
  readonly counts = { frames: 0, layouts: 0 };
  /** Bumped after every frame drawn: a navigator redraws over it. */
  readonly drawn: ReadonlyState<number>;
  /**
   * The ruler rails shown (_spec/composition.md "Composition", Navigators): the reader's session (the embedded layout's
   * corner button), never the spec; `navigator.form: none` draws none whatever it says.
   */
  readonly railsShown: ReadonlyState<boolean>;
  /** The participant face of the animation port: what the application's clock drives. */
  readonly animation: SeqAnimationParticipant;
  /**
   * The platform asks for reduced motion (the mounted UI's media query): under `view.motion: platform` every jump and
   * story step is a cut.
   */
  reducedMotion = false;
  /** Whether the host asks for reduced motion (a setting of its own app), read at each motion: as the platform's. */
  hostReducedMotion: () => boolean = () => false;

  /** Moves when the issues do, not with each layout: what follows them (a story's SVG export) runs once a change. */
  private readonly _issues = new State<readonly Issue[]>([], sameIssues);
  private readonly _behaviorIssues = new State<readonly Issue[]>([], sameIssues);
  private readonly _ran = new State<CommandRan>({ id: '', n: 0 });
  private readonly _notice = new State<{ readonly n: number; readonly text: string }>({ n: 0, text: '' });
  private readonly _tokensVersion = new State(0);
  /**
   * The collaborators, each a module beside this one given what it reads (the frame calls them without allocating):
   * one frame at a time and the rest, the motion, the frame slot and the viewports a frame reads, the rails and
   * navigators, the emphasis, the frame.
   */
  private readonly _clock: FrameClock;
  private readonly _motion: ViewerMotion;
  private readonly _rails: ViewerRails;
  private readonly _emphasis: ViewerEmphasis;
  private readonly _frame: ViewerFrame;
  private readonly _viewports: ViewerViewports;
  private _retired = false;
  /**
   * What `extend` (its chunk) reads: the extensions it registered with their counts, the bindings made with them, the
   * behaviors' context.
   * @internal
   */
  readonly _ext: ViewerExtensions;
  private _syncing: Promise<void> = Promise.resolve();
  private _viewportListeners: (() => void)[] = [];

  constructor(viewerSpec: SeqViewerSpec, target?: HTMLElement, fixedDpr?: number) {
    super();
    // (what the composition calls often, named once)
    const listen = <T>(source: Listenable<T>, fn: (value: T) => void) => this.listenPermanently(source, fn);
    const onRetire = (dispose: () => void) => this.registerPermanentDispose(dispose);
    const ended = new AbortController();
    this.retiredSignal = ended.signal;
    const schedule = () => this.schedule();
    // over another viewer: the document, its data and the session are the first's (`viewer-over.ts`)
    const over = (this.over = viewerSpec.over);
    const first = over?.viewer;
    const config = (this.config = first
      ? borrowedConfig(first.config, viewerSpec.config)
      : viewerConfigOf(viewerSpec.config));
    // the headless pieces first: the registry, the configuration and the ports
    // the registry as listed: what the canvas and the SVG draw (_spec/composition.md "Composition", Injected, opt in)
    // extensions (_spec/composition.md "Composition", Extensions): the core's checks and entries the context's, the viewer's
    // kinds after the spec's own
    const exts = (first ? [] : (viewerSpec.extensions ?? [])) as readonly SeqViewerExtension[];
    // each one's viewer parts added by its maker (`defineViewerExtension`; `defineExtension` refuses viewer parts)
    for (const e of exts) viewerSpec = e.composeViewer?.(viewerSpec) ?? viewerSpec;
    this.registry = first?.registry ?? viewerSpec.registry ?? [];
    const context = (this.context = first
      ? borrowedContext(first.context, viewerSpec.config)
      : composeSeqContext({
          // the core's kinds (the viewer's own, the header entries, are its behaviors')
          ...(viewerSpec.registry
            ? { registry: viewerSpec.registry.filter((e): e is SeqRegistryEntry => !ViewerKinds.has(e.kind)) }
            : {}),
          extensions: exts,
          ...(viewerSpec.config ? { config: viewerSpec.config } : {}),
          ...(viewerSpec.ports ? { ports: viewerSpec.ports } : {}),
        }));
    onRetire(() => context.retire());
    const clock = (this._clock = new FrameClock(this));
    const rails = (this._rails = new ViewerRails(this, viewerSpec.navigators, this._behaviorIssues, onRetire));
    this.layoutIssues = this._issues.asReadonly;
    this.behaviorIssues = this._behaviorIssues.asReadonly;
    this.rested = clock.rested;
    this.commandRan = this._ran.asReadonly;
    this.notice = this._notice.asReadonly;
    this.tokensVersion = this._tokensVersion.asReadonly;
    // a lens's rulers count as its viewer's do: drawn again when those change
    if (first) listen(first.rulerNumbering, schedule);
    this.railsShown = rails.shown;
    this.tokens = first?.tokens ?? context.tokens;

    const spec = (this.spec =
      first?.spec ??
      new SpecModel(
        createSeqSpec().build(),
        { runtimes: context.runtimes, config: context.resolveConfig },
        config,
        false,
        this._lengths.asReadonly,
        viewerSpec.story ? { story: viewerSpec.story } : {},
      ));
    const store = (this.store =
      first?.store ?? new StoreModel(config, { removed: (gone) => this.selection.dropGone(gone) }));
    if (first) {
      const slot = store.overlaySlot();
      onRetire(() => slot.dispose());
      const wanter = store.store.wanter({ ambient: true });
      onRetire(() => wanter.dispose());
      this.overlays = slot;
      this.ambient = wanter;
      this.settled = wanter.settled;
    } else {
      this.overlays = store;
      this.ambient = undefined;
      this.settled = store.store.settled;
    }
    // a section of a source's complex is resolved over the store's overlay, one a node version (core's _spec
    // "Overlay", Opened sources); a spec without one reads none
    // keyed as the frame's overlay: the node version and the runtimes (a late extension's)
    store.setRuntimes(context.runtimes);
    const overlay = first
      ? undefined
      : derive([spec.model, store.store.nodeVersion, store.runtimes], (m) =>
          opensComplexes(m) ? store.overlayOf(m) : EmptyOverlay,
        );
    const view = (this.view = new ViewModel(
      spec,
      config,
      context.kinds,
      overlay,
      over && { model: over.viewer.view.model, resolved: over.view },
    ));
    // a step back or forward over a change of the blocks shown writes them again (one step of the spec's history)
    view.setIncludeWriter((address, include) =>
      this.execute('section.include', include === undefined || include === null ? { address } : { address, include }),
    );
    // a section's moves are its layout's arithmetic over its placement in the last frame (_spec/models.md "ViewModel")
    view.setLayoutSource({
      placement: (section) => this.placementOf(section),
      // the context's, as `extend` leaves them
      get layouts() {
        return context.layouts;
      },
      minScale: textMinScale(context.renderConfig),
    });
    const hover = (this.hover = new HoverModel(view, config, store.regions, over?.lights === 'position'));
    this.modelIssues = first?.modelIssues ?? modelIssuesState(this);
    this.hiddenTracks = first?.hiddenTracks ?? hiddenTracksState(spec.model);
    this.rowSort = first?.rowSort ?? rowSortState(spec.model);
    // an element selected by an address and then toggled is drawn by its extent, resolved over what is shown
    const selection = (this.selection =
      first?.selection.shared() ??
      new SelectionModel(
        (els) => locationOfResult(spec.shown.value, this.addresses.queryModel(), { type: 'keys', keys: els }).location,
        {
          extendScope: config.selection.extendScope,
          acrossBreaks: config.selection.acrossBreaks,
          // a drag over nucleotides snaps to whole codons through the view's codon maps (EC-149)
          snap: snapOfCodons(() => view),
          // a unit's unobserved positions, when the host keeps them inert (`selection.unobserved`)
          ...(config.selection.unobserved === 'inert'
            ? { inert: (system: string) => unobservedRanges(spec.model.value, system) }
            : {}),
        },
      ));
    const emphasis = (this._emphasis = new ViewerEmphasis(this));
    const highlight = (this.highlight = first?.highlight ?? new HighlightModel());
    const legends = (this.legends = first?.legends ?? new LegendModel(config.theme.cvdSafe));
    const addresses = (this.addresses = new AddressModel(
      spec,
      view,
      store,
      hover,
      selection,
      highlight,
      config,
      context.renderConfig.maxNumberingPositions,
      first !== undefined,
    ));
    for (const m of first
      ? [addresses, selection, hover, view]
      : [addresses, highlight, selection, store, hover, view, spec])
      onRetire(() => m.retire());
    // the host's history, through Seq*'s port: the spec takes part in it (none headless unless the spec gives one)
    const history = first
      ? undefined
      : (viewerSpec.history ?? (target && viewerSpec.ui?.history ? viewerSpec.ui.history() : undefined));
    if (history) spec.attachHistory(history);

    const bind = (vs: SeqViewerSpec) =>
      bindingTable(vs.bindings?.preset ?? BindingPresets[config.bindings.preset], vs.bindings?.overrides ?? [], {
        actions: [...DefaultActions, ...listedActions(vs.behaviors), ...(vs.bindings?.actions ?? [])],
        keys: config.view.keys,
      });
    const bindings = (this.bindings = bind(viewerSpec));

    // behaviors, after the models; one of each name
    const behaviorContext: BehaviorContext = {
      spec,
      view,
      hover,
      store,
      selection,
      highlight,
      addresses,
      config,
      bindings,
      legends,
      layout: () => this._frame?.frame?.layout,
    };
    this._ext = {
      extended: new Map(),
      spec: viewerSpec,
      bind,
      context: behaviorContext,
      onRetire,
      create: createBehaviors,
    };
    try {
      createBehaviors(viewerSpec.behaviors, behaviorContext, this.behaviors, this.commands, onRetire);
      this.input = new ViewerInput(this);
    } catch (e) {
      // what was made is not left behind
      this.retire();
      throw e;
    }

    // what moves the picture asks for a frame
    if (first) {
      // its colors are read from the first's settled domains and, until it is drawn to a page, the first's tokens
      listen(first.rested, schedule);
      listen(first.tokensVersion, () => {
        if (!this._drawnTo) this.setTokens(first.tokens);
      });
    } else
      listen(spec.model, (model) => {
        // what the model no longer opens goes at once: no frame before the sync reads an edited source's old file
        store.detachStale(model);
        this._sync();
      });
    // a new version of the spec may be shorter: nothing past its ends stays hovered
    listen(spec.model, (model) => hover.cut(model));
    listen(hover.version, schedule);
    listen(selection.value, () => {
      // (over another viewer: the first holds the nodes, and a view over a place stays on it)
      if (!first) {
        holdSelection(this);
        revealLinked(this, emphasis.projector);
      }
      this.schedule();
    });
    listen(selection.cursor, schedule);
    listen(highlight.version, schedule);
    // the reader's substitution redraws (its frames are keyed by it); the hover moves the legend's entry
    listen(legends.cvdSafe, schedule);
    // a band's own scroll, row zoom and folds (a rows band's)
    listen(view.bands, schedule);
    if (!first) listen(hover.version, () => legends.updateHover(this._frame?.frame?.layout, hover.current));
    listen(store.store.version, () => {
      this._readLengths();
      this.schedule();
    });
    listen(this.settled, schedule);
    // the animation port (_spec/composition.md "Ports", Animation): the application's clock, the page's frames by default
    const motion = (this._motion = new ViewerMotion(
      this,
      clock,
      viewerSpec.story ?? viewerSpec.motion,
      viewerSpec.animation ?? frameAnimation(),
    ));
    const viewports = (this._viewports = new ViewerViewports(view, motion));
    this.animation = motion.participant;
    onRetire(() => motion.dispose());
    const frame = (this._frame = new ViewerFrame(
      this,
      fixedDpr,
      clock,
      motion,
      viewports,
      rails,
      emphasis,
      this._issues,
    ));
    this.drawn = frame.drawn;
    // a jump animates from the windows drawn to the model's (the model is there at once: hits read the frame drawn)
    listen(view.jumps, (n) => motion.jumped(n));
    // an edit, an undo or a load under a frame that changes the spec ends it: the frame was made from the old root
    if (!first) {
      listen(spec.head, () => motion.headMoved());
      // a story step entered by a command or a host is a transition too (its view is a snapshot's: a jump)
      listen(spec.step, () => motion.stepChanged());
    }
    let resolvedFor = spec.model.value;
    listen(view.resolved, () => {
      this._followViewports();
      this._applyWidths();
      // another view of the same model: what it asks the model to build (a ranges layer's links' ends, core's _spec
      // "Render", Layer types: ranges) is opened by a sync, as the model listener's is for a new model
      if (spec.model.value === resolvedFor) void this._sync();
      resolvedFor = spec.model.value;
      // a view with a bridge: its commands (the bridge chunk's, landed with the model)
      BridgeView.parts?.install(this);
      this.schedule();
    });
    this._followViewports();
    // the card's providers (_spec/composition.md "Hover card", Providers): the registry's, ordered; the announcer and the
    // card read the one describer
    composeCard(
      describerFor({ spec, store, addresses, view, layout: () => this.frame?.layout }),
      this.registry,
      config.hover.cardItems,
      (i) => this._behaviorIssues.set([...this._behaviorIssues.value, i]),
    );
    // what reads the commands of every behavior and the frame (the header entries' checks), before the UI
    try {
      for (const h of this.behaviors.values() as Iterable<BehaviorHandle | undefined>) h?.composed?.(this);
    } catch (e) {
      this.retire();
      throw e;
    }
    const ui = viewerSpec.ui;
    if (target && !first)
      onRetire(
        markElement(
          target,
          () => this,
          (o) => this.describe(o),
        ),
      );
    if (target && ui?.toolbar) onRetire(ui.toolbar(this, target));
    if (target && ui?.canvas) onRetire(mountCanvas(this, target));
    if (target && ui?.navigators) onRetire(ui.navigators(this, target));
    if (target && ui?.railToggle) onRetire(ui.railToggle(this, target));
    if (target && ui?.fitControl) onRetire(ui.fitControl(this, target));
    if (target && ui?.legends) onRetire(ui.legends(this, target));
    // registered last, so it runs first: everything after it (the UI's teardown, the behaviors, the models) is disposed
    // while the viewer is retired, and none of it asks for a frame
    onRetire(() => {
      this._retired = true;
      // a helper over the viewer ends first, while the models it clears still stand
      ended.abort();
      clock.dispose();
      frame.dispose();
      for (const u of this._viewportListeners) u();
      this._viewportListeners.length = 0;
    });
    // ends with the first: while its models still stand
    if (first) {
      const end = () => this.retire();
      first.retiredSignal.addEventListener('abort', end, { once: true });
      onRetire(() => first.retiredSignal.removeEventListener('abort', end));
    }
  }

  /**
   * The handle of a behavior by its provider or its name (what the input calls). One the spec does not list, or one of a
   * built-in's name whose handle lacks a method the viewer calls (`BehaviorShapes`: a host's provider under that name
   * with another shape), is reported once as an issue (`behaviorIssues`) and the gesture does nothing.
   */
  behavior<H>(provider: BehaviorProvider<any, H> | string): H | undefined {
    // by name: what the input asks for names no provider object, so a viewer bundles only the behaviors it lists
    return behaviorOf<H>(this.behaviors, typeof provider === 'string' ? provider : provider.name, this._behaviorIssues);
  }

  /**
   * The search (_spec/models.md "Search"): the `search` behavior's model (its query, hits, current hit, status), what a
   * host's box and results list read; undefined when the viewer does not list the behavior.
   */
  get search(): SearchModel | undefined {
    return (this.behaviors.get('search') as { model?: SearchModel } | undefined)?.model;
  }

  /**
   * The headers' geometry (_spec/behaviors.md "Behaviors", Headers): each shown header's boxes in the canvas's CSS px,
   * published when a layout moves them; undefined without the `headers` behavior.
   */
  get headers(): ReadonlyState<readonly HeaderGeometry[]> | undefined {
    return this.behaviors.get('headers')?.geometry;
  }

  /** Whether `retire` has run: a frame asked for before it does nothing. */
  get retired(): boolean {
    return this._retired;
  }

  // ---- the document ----

  /**
   * Shows a spec: sets the root and opens its sources. Resolves when they are open (their data arrives after: `settle`).
   * `view`: the view's address (the first by default).
   */
  async load(root: Node, options: { view?: string } = {}): Promise<void> {
    if (this.over) throw new Error('A viewer over another shows its document: load it there');
    // a new document: the story step shown was the old one's (and a full-state step refuses a whole root)
    this.spec.leaveStep();
    this._motion.forget();
    this._setRoot(root);
    this.view.show(options.view);
    this._checkView(options.view);
    this.legends.forget();
    // a new document: the view's history was the old one's (an edit of the same spec keeps it)
    this.view.clearHistory();
    await this._syncing;
  }

  /**
   * Shows a new version of the spec shown (a host's description made again): as `load`, but the document is the same, so
   * the view, its zoom and history, and the legends stay as they are (_spec/models.md "SpecModel", Whole roots).
   * It replaces the whole root, a person's edits included: a host that keeps them puts them in `root` (`SeqPatchOptions`).
   * With a history, it is a change outside it: the steps before stay listed and an undo of one is refused, saying why
   * (`unsafe`), as each would bring back the root before; a host whose own steps restore its description says so by its
   * port (`isActive`). A shown view the new root lacks is an issue until a root has it again.
   */
  async update(root: Node): Promise<void> {
    if (this.over) throw new Error('A viewer over another shows its document: update it there');
    this._setRoot(root);
    this._checkView(this.view.view.value);
    await this._syncing;
  }

  private _setRoot(root: Node): void {
    // a new root syncs the sources through the model's own listener: once
    const refused = this.spec.apply(root);
    if (refused === 'frozen-step') throw new Error('A story step of a full state is shown: leave it first');
    if (refused === 'out-of-bounds') {
      const issues = this.spec.boundsIssues.value;
      const why = issues[0] ? `: ${issues[0].message}${issues[0].hint ? `. ${issues[0].hint}` : ''}` : '';
      throw Object.assign(new Error(`The spec is not loaded${why}`), { issues });
    }
  }

  /** Says a view asked for that the spec does not have: nothing is drawn (an earlier document's is taken back). */
  private _checkView(asked: string | undefined): void {
    const code = 'seq.viewer.view.missing';
    const others = this._behaviorIssues.value.filter((i) => i.code !== code);
    if (others.length !== this._behaviorIssues.value.length) this._behaviorIssues.set(others);
    if (asked === undefined || this.view.resolved.value) return;
    const views = resolveViews(this.spec.model.value).map((v) => v.address!);
    // an id alone is a common slip: it is matched with the end of an address
    const near =
      views.find((v) => v.endsWith(`/${asked}`)) ?? nearest(asked.startsWith('/') ? asked : `/views/${asked}`, views);
    const meant = near === undefined ? '' : `: did you mean ${quoted(near)}?`;
    const hint = views.length ? views.slice(0, 20).join(', ') : 'The spec has no view';
    this.report(
      issueOf(ViewerIssues, code, `${quoted(asked)} is no view of the spec, so nothing is drawn${meant}`, { hint }),
    );
  }

  private _sync(): Promise<void> {
    // the sources are the first's: what this view asks the model to build is opened by its sync
    if (this.over) {
      if (!this._retired) this._applyWidths();
      return (this._syncing = this.over.viewer._sync());
    }
    if (this._retired) return this._syncing;
    this._applyWidths();
    this._syncing = this._syncing.then(() =>
      // the view's model: a held unit's letters (a section of a source's complex) are an inline plan of the opened
      // model's, attached as the spec's are
      this._retired ? undefined : this.store.sync(this.view.model.value, this.context.assets),
    );
    // an attach moves no entry: the lengths the opened sources give are read once they are in
    this._syncing = this._syncing.then(() => this._readLengths());
    this._syncing = this._syncing.then(() => this.schedule());
    return this._syncing;
  }

  /**
   * A source-backed system's length arrives with its source's coverage: the model is resolved again with it
   * (_spec/models.md "SpecModel"); an equal set of lengths is no change.
   */
  private _readLengths(): void {
    if (this._retired || this.over) return;
    // a coverage only from the source the model names as it is now (an edited source's old file gives none)
    const model = this.spec.model.value;
    this._lengths.set(sourceLengths(model, (s) => this.store.openedCoverage(model, s)));
  }

  /** The source-backed systems' lengths the spec's model is resolved with (`_readLengths`). */
  private readonly _lengths = new State<Lengths>(new Map(), mapsEqual);

  /**
   * Resolves once the picture is complete: the sources open, the behaviors' lazy chunks landed, the data the view
   * wants arrived, the view settled. A viewer with no size yet is given the default one. For tests, exports and
   * stories that wait for the picture.
   */
  async settle(timeoutMs = 10_000): Promise<boolean> {
    // a lazy part the spec needs (the genome chunk): its model resolves again when it lands, then syncs
    for (
      let seen = new Set<Promise<unknown>>(), m = this.spec.model.value;
      m.loading && !this._retired;
      m = this.spec.model.value
    ) {
      // each load once (a failed one is the model's issue: its next model holds no load)
      if (seen.has(m.loading)) break;
      seen.add(m.loading);
      await m.loading.catch(() => undefined);
      await this._syncing;
    }
    await this._syncing;
    // a chunk that failed to load is its behavior's (asked for again when next needed): the view settles without it
    for (const h of this.behaviors.values() as Iterable<BehaviorHandle | undefined>)
      await h?.loaded?.().catch(() => undefined);
    // the navigators' chunks (a square's) a view shows
    await this._rails.loaded()?.catch(() => undefined);
    const until = DomHost.now() + timeoutMs;
    this._clock.quiet = true;
    for (let round = 0; round < 8; round++) {
      const frame = this.draw();
      if (!frame) return true;
      this._frame.askNow();
      const left = Math.max(0, until - DomHost.now());
      if (!(await (this.ambient ?? this.store.store).whenSettled(left))) return false;
      if (!this.draw()?.rebuilt && !frame.rebuilt) break;
    }
    this.draw();
    return true;
  }

  // ---- size and frames ----

  /** Sets the canvas width (CSS px) and, for a fixed height, the height; the sections' widths follow. */
  resize(width: number, height?: number): void {
    if (this._retired) return;
    this.width = Math.max(0, Math.round(width));
    if (height !== undefined) this.height = Math.max(0, Math.round(height));
    this._applyWidths();
    this.schedule();
  }

  /** Attaches the Canvas2D backend (mounted UI), or none: the viewer then lays out and hit-tests without drawing. */
  useBackend(backend: CanvasBackend | undefined): void {
    this._drawnTo = backend !== undefined;
    this._frame.useBackend(backend);
    this.schedule();
  }

  /**
   * Sets the token table (a theme switch). A table equal to the current one, by its version, is no change; else the
   * renderer keeps its layout key's token version, the backend redraws and a frame is asked for. `own`: the table an
   * export is drawn with, where the canvas's is the reader's system colors (forced colors).
   */
  setTokens(tokens: SeqTokens, own: SeqTokens = tokens): boolean {
    this._ownTokens = own;
    if (this._retired || tokens.version === this.tokens.version) return false;
    this.tokens = tokens;
    this.context._round(tokens.radius);
    this._frame.setTokens(tokens);
    this._tokensVersion.set(tokens.version);
    this.schedule();
    return true;
  }

  /** Drops what was measured: a web font arrived. */
  invalidateText(): void {
    this.context.text.clear();
    this._column[0] = undefined;
    // the label column measured again: the data box's width with it
    this._applyWidths();
    this.schedule();
  }

  /** The data box's left edge: the page's inset, the label column (measured over the view's labels) and its gap. */
  get dataX(): number {
    const c = this.context.renderConfig;
    const view = this.view.resolved.value;
    if (this._column[0] !== view) {
      this._column[0] = view;
      this._column[1] = view ? labelColumnWidth(view, c, this.context.text) : c.labelWidth;
    }
    return c.inset + (this._column[1] as number) + c.labelGap;
  }
  /** The label column's width and the resolved view it was measured for. */
  private readonly _column: [unknown, number] = [undefined, 0];

  private _applyWidths(): void {
    const sections = this.view.resolved.value?.sections;
    if (!sections || this.width <= 0) return;
    const dataW = Math.max(1, this.width - this.dataX - this.context.renderConfig.inset);
    for (const s of sections) this.view.setWidth(s.address, dataW);
  }

  /** A frame is asked for by each section's viewport changing: listened to, again when the view's sections change. */
  private _followViewports(): void {
    for (const u of this._viewportListeners) u();
    this._viewportListeners.length = 0;
    for (const s of this.view.resolved.value?.sections ?? [])
      this._viewportListeners.push(
        this.view.viewport(s.address).listen(() => {
          // a move by hand ends a motion, a story's too, and clears a frame a host shows
          this._motion.handMoved();
          this._clock.moved();
          this.schedule();
        }),
      );
  }

  /** Asks for a frame: one a frame (`@molstar/ui/dom`'s frame callbacks, on `DomHost`), whatever asked; `retire` cancels it. */
  schedule(): void {
    // a re-hit's own hover change is drawn by the frame that made it
    this._clock.schedule();
  }

  /**
   * Stops a motion (a jump's, a story step's) or a host's frame where it is drawn (_spec/composition.md "Composition",
   * Motion): each leading section takes the viewport drawn now (a move, no step of the history), the spec shown is the
   * state again, and a frame is drawn, so the input that stopped it reads one picture: what it hits is what the model
   * shows. What every pointer and key input does first.
   */
  stopMotion(): void {
    this._motion.stop();
  }

  /**
   * Enters a story step, or leaves the step shown (`undefined`), as a transition (_spec/composition.md "Composition",
   * Stories): navigation, no commit, no history step. The step's state is shown, its view's sections placed (positions
   * to offsets, exactly), and a plan from what was drawn to it is made, timed by the step. `run` (true): the plan runs
   * on the animation port; false: its start is shown and the application drives it (`animation.progress`, then
   * `animation.clear()`). A cut under reduced motion, and with no `story` part listed (the step is not entered then: the
   * issue says so). The issue when the step is unknown.
   */
  playStep(id: string | undefined, options: { readonly run?: boolean } = {}): { plan?: TransitionPlan; issue?: Issue } {
    return this._motion.playStep(id, options);
  }

  /** Whether a motion (a jump's, a story step's) is drawing. */
  get moving(): boolean {
    return this._motion.moving;
  }

  /** The window the last frame drew (during a motion, between where it started and the model's), a copy. */
  get drawnViewport(): RenderViewport | undefined {
    const w = this._motion.drawnWindow;
    return Number.isNaN(w.start) ? undefined : { start: w.start, end: w.end };
  }

  /** Each leading section's viewport the last frame drew, by address (during a motion, the frame's), copies. */
  get drawnViewports(): Readonly<Record<string, StepViewport>> {
    return Object.fromEntries([...this._motion.drawnViews].map(([k, v]) => [k, { ...v }]));
  }

  /** A section's placement in the last frame (its strips, what its layout's arithmetic reads), by address. */
  placementOf(section: string): Placement | undefined {
    return this._frame?.placementOf(section);
  }

  /**
   * The window the renderer draws (`ViewerViewports.window`): the first leading section's, as the frame slot shows it
   * during a motion; a frame reads it once.
   */
  private _viewport(resolved: ResolvedView, eye = true): RenderViewport | undefined {
    return this._viewports.window(resolved, eye);
  }

  /** The viewport the last frame was drawn with, a copy (for the SVG and tests). */
  get viewport(): RenderViewport | undefined {
    const resolved = this.view.resolved.value;
    const v = resolved ? this._viewport(resolved, false) : undefined;
    return v ? { start: v.start, end: v.end } : undefined;
  }

  /**
   * Draws a frame now: lays the view out when anything it reads changed (else only the emphasis passes are redrawn, a
   * hover), asks the store for what the layout wants, and draws what changed. Undefined when there is nothing to draw
   * (no view, no width).
   */
  draw(): Frame | undefined {
    return this._frame.draw();
  }

  /** Shows or hides the ruler rails (the reader's session: the embedded layout's corner button). */
  setRailsShown(shown: boolean): void {
    this._rails.setShown(shown);
  }

  /**
   * The host's room for the view, px (_spec/composition.md "Composition", The host's text options): a text section with no
   * `height` fills it, its lines scrolling inside past it; undefined: capped by `section.maxPx` (the default).
   */
  fillHeight: number | undefined = undefined;
  /**
   * The most the view may take of its host, px, for a host that grows with it: a ring fits it, whole. Undefined (the
   * default): a ring goes by the width.
   */
  mostHeight: number | undefined = undefined;
  /** The host's text density: `compact` shorter lines; `regular` (the default). */
  textDensity: 'regular' | 'compact' = 'regular';

  /** Sets the host's room for a text (`fillHeight`); a frame follows when it changed. */
  setFillHeight(px: number | undefined): void {
    const v = px === undefined ? undefined : Math.max(0, Math.round(px));
    if (v === this.fillHeight) return;
    this.fillHeight = v;
    this.schedule();
  }

  /** Sets the most the view may take of its host (`mostHeight`); a frame follows when it changed. */
  setMostHeight(px: number | undefined): void {
    const v = px === undefined ? undefined : Math.max(0, Math.round(px));
    if (v === this.mostHeight) return;
    this.mostHeight = v;
    this.schedule();
  }

  /** Sets the host's text density (`textDensity`); a frame follows when it changed. */
  setTextDensity(density: 'regular' | 'compact'): void {
    if (density === this.textDensity) return;
    this.textDensity = density;
    this.schedule();
  }

  private readonly _rulerNumbering = new State<string | undefined>(undefined);
  /**
   * The numbering the host has the rulers count by (_spec/composition.md "Composition", The host's ruler numbering):
   * a numbering's id; undefined: ordinals (the default).
   */
  readonly rulerNumbering: ReadonlyState<string | undefined> = this._rulerNumbering.asReadonly;

  /**
   * Has the rulers that name no numbering of their own count by a numbering of their system's (`author`), every lens's
   * with them; a system without one keeps its ordinals. The view's, never the document's: in no spec, no history.
   */
  setRulerNumbering(id: string | undefined): void {
    if (id === this._rulerNumbering.value) return;
    this._rulerNumbering.set(id);
    this.schedule();
  }

  /** The emphasis the last frame drew (the selection, the highlights, the cursor): what a navigator's marks read. */
  get emphasis(): Emphasis {
    return this._emphasis.emphasis;
  }

  /**
   * A navigator's model by its id (a declared node of the view's, by id or address, or a host's): made once and kept
   * with the viewer. Undefined when there is none of that id, or the spec lists no navigators (`navigators`).
   */
  navigatorModel(id: string): NavigatorModel | undefined {
    return this._rails.model(id);
  }

  /**
   * A host's navigator (_spec/composition.md "Composition", Navigators): a definition of the `navigator` node's shape, never
   * saved in the spec (a Mol* plugin's strip over a user's spec); mounted by its id like a declared one. Throws when the
   * spec lists no navigators (`navigators`): a host that shows one composes them.
   */
  navigator(def: NavigatorDef): NavigatorModel {
    return this._rails.hosted(def);
  }

  /** The view's renderer (its image cache and held domains: a navigator's picture shares them). */
  get renderer(): Renderer | undefined {
    return this._renderer;
  }

  /** The renderer the frame made (made again when the model or the view changes). */
  private get _renderer(): Renderer | undefined {
    return this._frame.renderer;
  }

  /** The last frame: its layout is what hit-testing reads. */
  get frame(): Frame | undefined {
    return this._frame.frame;
  }

  /** What is under a point of the last frame's layout. */
  hit(x: number, y: number, touch = false): RenderHit | undefined {
    const frame = this._frame.frame;
    return frame ? hitView(frame.layout, x, y, touch, this._emphasis.hoverHit()) : undefined;
  }

  // ---- extensions ----

  /**
   * Registers an extension at run time (_spec/composition.md "Composition", Extensions) and resolves to its undo: the
   * context's checks and entries (nothing changed on an error), then its behaviors, commands and bindings; the view is
   * resolved again with the new layer kinds, so a layer drawn as its fallback is drawn as its type, and as the fallback
   * again after the undo (behaviors disposed, entries removed). The same descriptor again is counted. A lazy chunk:
   * registering late is rare, and a composition that never does bundles none of it.
   */
  async extend(extension: SeqExtension | SeqViewerExtension): Promise<() => void> {
    if (this.over) return this.over.viewer.extend(extension);
    const { extendViewer } = await import('./viewer-extend.js');
    return extendViewer(this, extension as SeqViewerExtension, this._ext);
  }

  // ---- commands ----

  /**
   * Runs a command a behavior provides; the message of its result, or why it could not run. A command that runs in
   * turn (an edit through the host's history) says nothing here: `execute` waits for its message.
   */
  runCommand(id: string, context: unknown): string {
    const r = this.execute(id, context);
    return typeof r === 'string' ? r : '';
  }

  /** Says a part's state once, politely (`notice`): what the announcer says, above the hover (never replaced by one). */
  notify(text: string): void {
    if (text && !this.retired) this._notice.set({ n: this._notice.value.n + 1, text });
  }

  /** Says an issue of a part made over the viewer, once (`behaviorIssues`). @internal */
  report(issue: Issue): void {
    const all = this._behaviorIssues.value;
    if (!all.some((i) => i.code === issue.code && i.address === issue.address))
      this._behaviorIssues.set([...all, issue]);
  }

  /** Runs a command; its message, at once for a command that runs at once, else when it has run. */
  execute(id: string, context: unknown): string | Promise<string> {
    const c = this.commands.find((x) => x.id === id);
    if (!c) {
      const near = nearest(
        id,
        this.commands.map((x) => x.id),
      );
      return `No command "${id}"${near === undefined ? '' : `: did you mean "${near}"?`}`;
    }
    const can = c.when?.(context);
    if (can !== undefined && can !== true) return typeof can === 'string' ? can : 'Not available';
    const r = c.run({}, context as never, NeverAborted);
    const message = r instanceof Promise ? undefined : r.message;
    this._ran.set(message ? { id, n: this._ran.value.n + 1, message } : { id, n: this._ran.value.n + 1 });
    return r instanceof Promise ? r.then((x: CommandResult) => x.message ?? '') : (r.message ?? '');
  }

  /**
   * Runs a link's actions (`!seq-focus=/refs/dbd`), each through the action its command runs, in order: undefined when
   * the text is no link or the viewer has no `addressing` behavior (reported in `behaviorIssues`).
   */
  runLink(text: string): LinkRun | undefined {
    if (this._retired) return undefined;
    return this.behavior<AddressingBehavior>('addressing')?.runLink(text);
  }

  /**
   * What is shown and what is wrong, as text (_spec/commands.md "Describing"); `{ can: true }`: what there is instead,
   * `{ can: 'track' }`: that of it. Its code is fetched when it is called; never a rejection.
   */
  async describe(
    options?: { readonly can?: boolean | string },
    /** @internal Asked by `mountSequence`'s view. */
    isMounted?: boolean,
  ): Promise<string> {
    if (this._retired) return 'Disposed: nothing is shown';
    try {
      return (await import('./viewer-describe.js')).describeSeq(this, options, isMounted);
    } catch (e) {
      return `Not described: ${(e as Error).message}`;
    }
  }

  // ---- export ----

  /**
   * The picture as an SVG string: the same view, size and window through the context's ports and this viewer's store
   * (data already loaded is shared), at the device pixel ratio of the last frame: the density steps are in device
   * pixels, so this is the picture the canvas shows (`dpr: 1` for a device independent export), never in forced colors.
   * A viewer over another exports the first's: its own view is a reader's tool, in no spec.
   */
  renderSvg(options: Partial<RenderSvgOptions> = {}): Promise<RenderSvgResult> {
    if (this.over) return this.over.viewer.renderSvg(options);
    const resolved = this.view.resolved.value;
    const viewports = resolved ? this._viewports.all(resolved, false) : undefined;
    // a section that scrolls inside its box (a text's, as its layout placed it) exports every line (the figure): the
    // picture is as tall as it, not the canvas's scrolled box; a text laid out as tracks (no text layout listed) is not
    const figure = resolved?.sections.some((s) => this.placementOf(s.address)?.clip === true) ?? false;
    // a track whose lanes scroll on the canvas exports every lane (`export.lanes`): the picture grows to hold them
    const lanes =
      this.context.renderConfig.export.lanes === 'all' &&
      (this.frame?.layout.sections.some((s) => s.lanesRails !== undefined) ?? false);
    const navigators = this._rails.part;
    return this.context.renderSvg(this.spec.shown.value, {
      size: { width: this.width, height: figure || lanes ? 'auto' : this.height },
      ...(resolved ? { view: resolved.address } : {}),
      ...(viewports ? { viewports } : {}),
      store: this.store.store,
      dpr: this.dpr,
      tokens: this._ownTokens ?? this.tokens,
      // the navigators as the parts draw them (an included one's zoom strip, its direction)
      navigator: {
        zoomStrip: this.config.navigator.zoomStrip,
        direction: this.config.navigator.direction,
        positionsRail: this.config.navigator.positionsRail,
      },
      // the navigators part: a viewer that lists none exports none (and says so when asked)
      ...(navigators ? { navigatorExport: navigators.svgExport } : {}),
      // what the canvas shows of the session: the selection, as its address when it has one (the export resolves it
      // over what it holds, and projects it onto the linked sections), else as its Location; the highlight channels
      ...this._emphasis.svgEmphasis(),
      // the headers' states as the canvas draws them (a figure lays out no slots)
      ...(this.rulerNumbering.value !== undefined ? { rulerNumbering: this.rulerNumbering.value } : {}),
      ...(this.behaviors.get('headers') ? { headers: this.behaviors.get('headers').partsOf } : {}),
      // `card` titles (the view's `export.titles`, or asked): the card its providers compose, an item each
      cardTitle: cardTitles(
        describerFor({
          spec: this.spec,
          store: this.store,
          addresses: this.addresses,
          view: this.view,
          layout: () => this.frame?.layout,
        }),
      ),
      ...options,
    });
  }
}

/**
 * Makes a viewer from a spec, as a Mol* plugin is made: its context first (registry, configuration, ports), then the
 * models, the bindings and the behaviors, then the UI mounted into `target` when there is one and the spec has a UI.
 * Without a target it is headless: models, commands, frames, SVG. `retire()` disposes what the viewer made, its owned
 * ports included, and leaves a host's.
 */
export function createSeqViewer(spec: SeqViewerSpec, target?: HTMLElement): SeqViewer {
  return new SeqViewer(spec, target);
}
