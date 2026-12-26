/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ActionSource } from '../components/action/action.js';
import { batch, derive, type ReadonlyState, State } from '@molstar/core/reactive';
import {
  isRefusal,
  findView,
  inRegion,
  layoutIndex,
  type DockTarget,
  type MoveRules,
  noPart,
  type Refusal,
  type Rect,
  raiseWindow,
  setRail,
  setWindowRect,
  type ShellLayout,
  validateLayout,
  type ViewRef,
} from './layout.js';

import { foldGroup, isFolded, restGroup, unfoldGroup, wakeGroup } from './folds.js';
import { giveWay } from './give-way.js';
import { Holds } from './holds.js';
import { LayoutChanges } from './layout-changes.js';
import { defaultLayoutOf, LayoutStore } from './layout-store.js';
import { PaneState } from './pane-state.js';
import { FreeRect, type GroupShows } from './free-rect.js';
import type { PaneRects } from './pane-rects.js';
import { paneNodeIn } from './region-sizes.js';
import { RegionSizing } from './region-sizing.js';
import { ShellChrome } from './shell-chrome.js';
import { frameShows } from './view-helpers.js';
import { DefaultShellLabels, type ShellLabels } from './shell-labels.js';
import { type PlacementHost, placeMissing, placementOf } from './view-placement.js';
import { reordered, ViewRegistry } from './view-registry.js';
import { ShellHolds } from './shell-holds.js';
import { ShellMoves } from './shell-moves.js';
import type { PlaceResult, StagePlacement, StagePlacements } from './placements.js';
import type { BandsModel, ShellBands } from './bands.js';
import type { LayersModel, ShellLayers } from './layers.js';
import { LayoutAside } from './layout-aside.js';
import { type ShellPart, ShellParts } from './shell-part.js';
import type { WindowsModel } from './windows.js';
import { ChangedViews } from './changed-views.js';
import { PersonActs } from './person-acts.js';
import { ViewState } from './view-state.js';
import { hasShown } from './view-helpers.js';
import {
  type ActOptions,
  type Docking,
  type GridShape,
  type HoldOptions,
  type Insets,
  keyOf,
  type LayoutBy,
  type LayoutChange,
  type LayoutHold,
  type NamedLayout,
  type OpenLayer,
  type PaneInsets,
  type PanePort,
  type PaneStatus,
  type RailItem,
  ruledByPerson,
  type ShellMode,
  type ShellOptions,
  type ShellSection,
  type ShellViewDef,
  type ShowOptions,
  type StageSide,
  viewIdOf,
  viewRef,
} from './shell-types.js';

export { DefaultShellLabels, type ShellLabels } from './shell-labels.js';
export {
  type ActOptions,
  type BandHeader,
  type BandOptions,
  type Docking,
  type HoldOptions,
  type Insets,
  keyOf,
  type LayoutBy,
  type LayoutChange,
  type LayoutHold,
  type NamedLayout,
  type OpenLayer,
  type PaneInsets,
  type PanePort,
  type PaneStatus,
  type RailItem,
  type ShellMode,
  type ShellOptions,
  type ShellSection,
  type ShellViewContext,
  type ShellViewDef,
  type ShowOptions,
  type StageSide,
  UnmeasuredArea,
  type ViewHome,
  type ViewPlacement,
  viewIdOf,
  viewRef,
} from './shell-types.js';

/**
 * What covers the main area's content (px, shell §2.1, The content share's insets): its four edges, and the bottom edge
 * from its two corners; each 0 when not given. What a stage takes as its `insets`.
 */
export interface ContentInsets {
  readonly top?: number;
  readonly right?: number;
  readonly bottom?: number;
  readonly left?: number;
  readonly bottomLeft?: number;
  readonly bottomRight?: number;
  readonly topRight?: number;
}

/** What the content's own chrome takes (px): a stage's line above and its bottom row (`onStageChrome`). */
export interface ContentChrome {
  readonly top: number;
  readonly bottom: number;
}

const NoChrome: ContentChrome = Object.freeze({ top: 0, bottom: 0 });

const sameInsets = (a: ContentInsets, b: ContentInsets) =>
  a.top === b.top &&
  a.right === b.right &&
  a.bottom === b.bottom &&
  a.left === b.left &&
  a.bottomLeft === b.bottomLeft &&
  a.bottomRight === b.bottomRight &&
  a.topRight === b.topRight;

/** No layer open: a shell without the part. */
const NoLayer = new State<OpenLayer | undefined>(undefined).asReadonly;

/** A number for each model (`ShellModel.uid`: ids of its elements unique on a page with several shells). */
let nextShellId = 1;

/**
 * The shell's state (shell §2), DOM-free: what is registered (views, sections, rail items), the layout (the value an app
 * saves and restores), what is open in the layers over it, the mode. Operations are named for what a person does; each
 * is one change of the layout.
 */
export class ShellModel {
  /** What is registered (`view-registry.ts`): the views and which are absent are read here. */
  readonly #registry: ViewRegistry;
  readonly #views: State<ReadonlyMap<string, ShellViewDef>>;
  readonly #absent: State<ReadonlySet<string>>;
  readonly #layout: State<ShellLayout>;
  readonly #chrome: ShellChrome;
  readonly #placement: PlacementHost;
  readonly #store: LayoutStore; // the layout as a value (`layout-store.ts`)
  readonly #moves: ShellMoves;
  /** The person's acts (`person-acts.ts`): the chosen views, the lock, the rules, the layout's undo. */
  readonly #acts: PersonActs;
  /** Who changes the layout and who is told (`layout-changes.ts`), what holds have of it (`holds.ts`, `shell-holds.ts`). */
  readonly #changes: LayoutChanges;
  readonly #holds = new Holds();
  readonly #held: ShellHolds;
  /** What the shell has beyond its core (shell §2.2, `shell-part.ts`), and what a layout has of a part it has not. */
  readonly #parts: ShellParts;
  readonly #aside: LayoutAside;
  /** The views changed out of sight (shell §3.2, `changed-views.ts`): `markChanged`'s, cleared when they show. */
  readonly changedViews: ChangedViews;
  /** A view's own state (`view-state.ts`): its subject and section focus. */
  readonly #viewState = new ViewState();
  /** The placed view a `show` named last, a new object per call (shell §3.7: the compact sheet picks it). */
  readonly #lastShow = new State<{ readonly ref: ViewRef } | undefined>(undefined);
  /** The panes' state (`pane-state.ts`); the model reads and writes the maximized and the active pane. */
  readonly #panes: PaneState;
  readonly #maximized: State<string | undefined>;
  /** The sizes of what is docked and of the region (`region-sizing.ts`). */
  readonly #sizing: RegionSizing;
  readonly #hiddenViews: ReadonlyState<readonly ViewRef[]>;
  readonly #railShown: ReadonlyState<boolean>;
  /** The shell's words (shell §6): the app's (`ShellOptions.labels`) over `DefaultShellLabels`, merged once. */
  readonly labels: ShellLabels;
  /** What reads the rail's items that name a command (`ShellOptions.source`). */
  readonly source: ActionSource | undefined;
  /** Unique among the models on a page: the view's element ids start with it (two shells, no clash). */
  readonly uid = `msui-shell-${nextShellId++}`;
  /** How folds draw (shell §3.3, §7: `ShellOptions.bottomFold`). */
  readonly folds: Readonly<Required<Pick<ShellOptions, 'bottomFold'>>>;
  /** What a drag dropped outside every target does (`ShellOptions.dropOutside`, shell §3.10). */
  readonly dropOutside: 'float' | 'cancel';
  /** Where the main area ends (`ShellOptions.docking`, shell §2.1), and whether a press on it focuses its content. */
  readonly docking: Docking;
  readonly focusOnPress: boolean;
  /** The part of the main area no docked part covers (shell §2.1, `free-rect.ts`): all of it in `beside`. */
  readonly free: ReadonlyState<Rect>;
  /** What the docked parts cover of each edge of the main area: `free`'s distance from them. */
  readonly freeInsets: ReadonlyState<Insets>;
  /** What the docked parts alone cover of them: what lies along the content (a band) is not in it. */
  readonly dockedInsets: ReadonlyState<Insets>;
  /** What `partDraws` reads. */
  readonly drawnByParts: readonly ReadonlyState<unknown>[];
  /** The content's share of the free rectangle (shell §2.1): `free` less the panes placed beside the content. */
  readonly contentRect: ReadonlyState<Rect>;
  /**
   * Where each pane of the main area lies (shell §2.1, The panes' rectangles), by `content` or the ref of the view it
   * shows, in the main area's px: a new map only when a pane moves, comes or goes. A pane
   * maximized in it is alone.
   */
  readonly paneRects: ReadonlyState<PaneRects>;
  // The content share's insets (shell §2.1)
  /**
   * The content's rectangle clear of every part and of the stage's chrome (shell §2.1, The content share's insets), from
   * the content's own box: the bands over it, in `over` the docked parts and the panes beside it, its bottom covers
   * (`bottomLeft`, `bottomRight`, its port's), the stage's line (`top`) and bottom row (`bottom`, `setStageChrome`). Where a
   * camera centres and a card lies.
   */
  readonly contentInsets: ReadonlyState<ContentInsets>;
  // A stage's slot insets (shell §2.1)
  /**
   * `contentInsets` less the stage's own line and bottom row (`stageChrome`): the insets a stage on the content takes,
   * its slots inside the content's clear rectangle and its own chrome not counted twice, under `beside` and `over` alike.
   * A new value only when an edge moves (a change of the stage's chrome moves none of them).
   */
  readonly stageInsets: ReadonlyState<ContentInsets>;
  /** The region's box (`FreeRect.frame`): its panes are kept within it, a grid is even over it. */
  readonly #frame: ReadonlyState<Rect>;
  readonly #stageChrome = new State<ContentChrome>(NoChrome, (a, b) => a.top === b.top && a.bottom === b.bottom);

  constructor(options: ShellOptions = {}) {
    const labels: ShellLabels = Object.freeze({ ...DefaultShellLabels, ...options.labels });
    const parts = new ShellParts(options.parts);
    this.#parts = parts;
    this.#chrome = new ShellChrome(
      options.mode ?? 'auto',
      options.compactWidth ?? 720,
      labels.fullscreenUnavailable,
      parts.list().some((p) => !!p.view?.compact),
    );
    this.source = options.source;
    this.labels = labels;
    this.#aside = new LayoutAside((id) => parts.has(id));
    this.folds = { bottomFold: parts.has('rail') ? (options.bottomFold ?? 'rail') : 'handle' };
    this.dropOutside = parts.has('windows') ? (options.dropOutside ?? 'float') : 'cancel';
    this.docking = options.docking ?? 'beside';
    this.focusOnPress = options.focusOnPress ?? this.docking === 'over';
    this.#registry = new ViewRegistry({
      place: (defs) =>
        this.#as('app', () => {
          const l = this.#layout.value;
          this.#setLayout(this.#aside.closed(placeMissing(this.#placement, l, defs), l));
        }),
      // contributions by state (shell §2): an order that changes moves the view's tabs only
      reorder: (id) => this.#as('app', () => this.#setLayout(reordered(this.#layout.value, id, (r) => this.view(r)))),
    });
    this.#views = this.#registry.views;
    this.#absent = this.#registry.absent;
    this.#placement = placementOf(
      (id) => this.view(id),
      options,
      { home: (id) => parts.home(id), hasPart: (id) => parts.has(id) },
      () => this.free.value,
    );
    this.#layout = new State(this.#aside.take(validateLayout(options.layout) ?? defaultLayoutOf(options.layouts)));
    if (this.#chrome.modeOptionState.value === 'embedded') this.#layout.set(setRail(this.#layout.value, false));
    this.#changes = new LayoutChanges(this.#layout, () => this.unheld);
    // A new list only when it changes (every layout write makes a new array).
    this.#hiddenViews = derive(
      this.#layout,
      (l) => l.hidden,
      (a, b) => a.length === b.length && a.every((v, i) => v === b[i]),
    );
    this.#railShown = derive(this.#layout, (l) => l.rail);
    this.#sizing = new RegionSizing({
      layout: this.#layout,
      area: this.#chrome.areaState,
      width: this.#chrome.widthState,
      holds: this.#holds,
      groupShows: this.#groupShows,
      rail: parts.has('rail'),
      setLayout: (l) => this.#setLayout(l),
      write: (op, fitted) => void this.#write(op, undefined, fitted),
      personAct: () => (this.#acts?.inStep ?? false) && !this.#holding,
      desktop: () => this.#chrome.modeState.value === 'desktop',
      unmaximize: () => this.#maximized.set(undefined),
      frame: () => this.#frame,
    });
    this.#panes = new PaneState({
      layout: this.#layout,
      views: this.#views,
      absent: this.#absent,
      hiddenViews: this.#hiddenViews,
      groupShows: this.#groupShows,
      view: (id) => this.view(id),
      mainTitle: this.labels.mainTitle,
      write: (op, reveal) => this.#write(op, reveal),
      float: (pane) => void this.float(pane),
      close: (pane) => this.close(pane),
    });
    this.#maximized = this.#panes.maximizedState;
    // the parts are made with the free rectangle: between what is docked, where they lie, and what they leave of it
    const f = new FreeRect(
      { docking: options.docking, rail: parts.has('rail') },
      this.#layout,
      this.#chrome,
      this.#registry,
      this.#groupShows,
      this.#maximized,
      (g) => (g.active && this.shows(g.active) ? g.active : g.views.find((v) => this.shows(v))),
      ({ docked, dockedInsets }) =>
        parts.start({
          shell: this,
          options,
          edit: (o, op) => this.#edit(o, op),
          docked,
          dockedInsets,
          groupShows: this.#groupShows,
          forget: (ref) => {
            this.#panes.forget(ref);
            this.#viewState.forget(ref);
          },
        }),
    );
    ({ free: this.free, contentRect: this.contentRect, insets: this.freeInsets, paneRects: this.paneRects } = f);
    this.#frame = f.frame;
    this.dockedInsets = f.dockedInsets;
    this.#panes.setBandsOver(derive(f.parts, (g) => g.over));
    this.stageInsets = derive(
      [f.contentBoxInsets, this.#panes.insets('content')],
      (b, covers): ContentInsets => ({
        top: b.top,
        right: b.right,
        bottom: b.bottom,
        left: b.left,
        bottomLeft: covers.bottomLeft,
        bottomRight: covers.bottomRight,
        ...(covers.topRight ? { topRight: covers.topRight } : {}),
      }),
      sameInsets,
    );
    this.contentInsets = derive(
      [this.stageInsets, this.#stageChrome],
      (i, c): ContentInsets => ({ ...i, top: (i.top ?? 0) + c.top, bottom: (i.bottom ?? 0) + c.bottom }),
      sameInsets,
    );
    this.#store = new LayoutStore(
      {
        layout: this.#layout,
        sizing: this.#sizing,
        placement: this.#placement,
        views: () => [...this.#views.value.values()],
        view: (id) => this.view(id),
        aside: this.#aside,
        holds: this.#holds,
        setLayout: (l, reveal) => this.#setLayout(l, reveal),
        write: (op, reveal) => this.#write(op, reveal),
        setWhole: (l) => this.#hold(this.#sizing.fitted(this.#holds.over(l))),
        move: (ref, target, rules) => this.#moves.move(ref, target, rules),
        dock: (ref, rules) => this.#moves.dock(ref, undefined, rules),
        clearSteps: () => this.#acts.clear(),
        forgetSession: () => {
          this.#moves.clearOver();
          this.#maximized.set(undefined);
        },
        embedded: () => this.#chrome.modeOptionState.value === 'embedded',
      },
      options.layouts,
      options.layout ? undefined : options.layouts?.[0]?.id,
    );
    // an undone value is placed as a restore places it (a view registered since keeps its place), the steps kept
    this.#acts = new PersonActs(
      {
        layout: this.#layout,
        moves: (r) => this.view(r)?.moves,
        removable: (r) => this.view(r)?.removable !== false,
        persisted: this.#store.kept,
        hasPart: (id) => parts.has(id),
        held: () => this.#holds.claimed(),
        taken: () => this.#holds.taken,
        unheld: () => this.unheld,
        apply: (l, held) => {
          this.#holds.recall(held);
          this.#store.apply(l);
        },
        edited: () => this.#store.edited(),
      },
      options,
    );
    this.#moves = new ShellMoves({
      layout: this.#layout,
      write: (op, reveal) => this.#write(op, reveal),
      unheld: () => this.unheld,
      view: (id) => this.view(id),
      placement: this.#placement,
      windows: () => this.#windows(),
      shows: (ref) => this.shows(ref),
      showPanes: () => {
        if (this.#chrome.expandedState.value) this.#chrome.expandedState.set(false);
        this.#maximized.set(undefined);
      },
    });
    giveWay(this.#layout, this.#absent, (l) => this.#setLayout(l)); // a conditional view gives way (`give-way.ts`)
    // the starting layout as the parts leave it (a cap per edge: shell §2.1)
    this.#setLayout(this.#layout.value);
    const drawn = (this.drawnByParts = parts.drawn());
    this.#held = new ShellHolds({
      layout: this.#layout,
      holds: this.#holds,
      changes: this.#changes,
      sizing: this.#sizing,
      write: (l) => this.#hold(l),
      fit: (l) => parts.fit(this.#aside.without(l)),
      here: (ref) =>
        !!this.view(ref) &&
        !this.#absent.value.has(viewIdOf(ref)) &&
        (parts.draws(ref) || (!!findView(this.#layout.value, ref) && !this.#layout.value.hidden.includes(ref))),
      sources: [this.#views, this.#absent, ...drawn],
    });
    this.changedViews = new ChangedViews({
      known: (ref) => !!this.view(ref),
      here: (ref) => !!this.view(ref) && (!!findView(this.#layout.value, ref) || parts.draws(ref)),
      sources: [this.#layout, this.#views, ...drawn],
    });
  }

  /** Whether the shell has a part (shell §2.2): `windows`, `bands`, `layers`, `placements`, `rail`, `compact`, `dragging`, an app's own. */
  hasPart(id: string): boolean {
    return this.#parts.has(id);
  }

  /** The shell's parts, in the order given (shell §2.2). */
  get parts(): readonly ShellPart[] {
    return this.#parts.list();
  }

  /** Whether a part draws `ref` outside the layout (a card, over the content, an app's own part); `drawnByParts` is what it reads. */
  partDraws(ref: ViewRef): boolean {
    return this.#parts.draws(ref);
  }

  /** What a part offers (`PartModel.api`), or none: it offers nothing, or is not there. */
  part<T>(id: string): T | undefined {
    return this.#parts.model(id)?.api as T | undefined;
  }

  #need<T>(id: string): T {
    const api = this.part<T>(id);
    if (!api) throw new Error(`The shell has no part "${id}" (ShellOptions.parts): ask hasPart first.`);
    return api;
  }

  /** The views placed on the stage (shell §2.1, `placements.ts`): `over`, the last placements, the motion. Its part's (§2.2). */
  get placements(): StagePlacements {
    return this.#need('placements');
  }

  /** The bands along the content's edges (shell §2.1, Bands; `bands.ts`): their mode, order, size and fold. Its part's (§2.2). */
  get bands(): ShellBands {
    return this.#need('bands');
  }

  get #layers(): ShellLayers | undefined {
    return this.#parts.model<LayersModel>('layers')?.api;
  }

  #windows(): WindowsModel | undefined {
    return this.#parts.model<WindowsModel>('windows');
  }

  /** What the shell says in the polite status (a view hidden by the person; a new object each time, so a repeat is heard). */
  get said(): ReadonlyState<{ readonly text: string } | undefined> {
    return this.#acts.said.asReadonly;
  }

  /** The layout fixed for the person (docking L1, Locks; `ShellOptions.locked`), settable; the app still moves views. */
  get locked(): State<boolean> {
    return this.#acts.locked;
  }

  /** Whether the person may move a view: not locked (unless `ignoreLock`), and the view chosen (`moves`, or `all`). */
  mayMove(ref: ViewRef, ignoreLock = false): boolean {
    return this.#acts.mayMove(ref, ignoreLock);
  }

  /** Opens one undo step of the person's over time (docking L2: a drag); returns its commit. It changes no rules. */
  layoutStep(): () => void {
    return this.#acts.step();
  }

  /** Runs `fn` under the rules of who does it (`ActOptions`): the person's is one undo step; `locks`: refused while locked. */
  #act<T>(options: ActOptions | undefined, fn: (rules: MoveRules) => T, locks = false): T | undefined {
    const person = ruledByPerson(options);
    if (locks && person && this.#acts.locked.value) return undefined;
    return this.#as(options?.by ?? 'app', () => this.#acts.act(person ? 'person' : 'app', fn));
  }

  /**
   * Several operations as one act (each says who does it too): one change told, one undo step when the person's. A
   * gesture over time is `layoutStep`.
   */
  act(options: ActOptions, fn: () => void): void {
    this.#act(options, fn);
  }

  /** Runs `fn` as an act of `by`'s: what it changes is told once, at its end (`onChange`). */
  #as<T>(by: LayoutBy, fn: () => T): T {
    return this.#changes.as(by, fn);
  }

  /** Takes the person's last layout step back (docking L2, Undo); false when there is none or the layout is locked. */
  undoLayout(options?: ActOptions): boolean {
    return this.#as(options?.by ?? 'app', () => this.#acts.undo());
  }

  /** Whether there is a layout step to take back (`layoutUndoDepth` kept; a `restore` clears them). */
  get canUndoLayout(): ReadonlyState<boolean> {
    return this.#acts.canUndo;
  }

  // ---------------------------------------------------------------------------------------------------------------
  // What is registered

  get views(): ReadonlyState<ReadonlyMap<string, ShellViewDef>> {
    return this.#views.asReadonly;
  }

  view(id: string): ShellViewDef | undefined {
    return this.#views.value.get(viewIdOf(id));
  }

  /** Views whose `visible` flag is false, or unregistered: their strips leave them out. */
  get absent(): ReadonlyState<ReadonlySet<string>> {
    return this.#absent.asReadonly;
  }

  /** Whether a view shows in its strip: registered, not hidden by the person, its flag not false. */
  shows(ref: ViewRef): boolean {
    return !!this.view(ref) && !this.#absent.value.has(viewIdOf(ref)) && !this.#layout.value.hidden.includes(ref);
  }

  get railItems(): ReadonlyState<readonly RailItem[]> {
    return this.#registry.railItems.asReadonly;
  }

  /**
   * Adds views; returns their undo (an extension unloads). A view with a docked home is placed there now, by its order
   * (unless the layout has it); one with another home waits for `show`. Registered again under its id, it replaces.
   */
  registerViews(defs: readonly ShellViewDef[]): () => void {
    return this.#registry.registerViews(defs);
  }

  /** The sections of a slot, by order. */
  sections(slot: string): ReadonlyState<readonly ShellSection[]> {
    return this.#registry.sections(slot);
  }

  registerSections(sections: readonly ShellSection[]): () => void {
    return this.#registry.registerSections(sections);
  }

  /** Adds the app's rail items; their `visible` flags are followed as views' are (`absent`, `item:<id>`). */
  registerRailItems(items: readonly RailItem[]): () => void {
    return this.#registry.registerRailItems(items);
  }

  /** Whether a section is open, as the person left it this session (`undefined`: not touched yet). */
  sectionOpen(view: string, section: string): boolean | undefined {
    return this.#registry.sectionOpen(view, section);
  }

  setSectionOpen(view: string, section: string, open: boolean): void {
    this.#registry.setSectionOpen(view, section, open);
  }

  // ---------------------------------------------------------------------------------------------------------------
  // The layout

  get layout(): ReadonlyState<ShellLayout> {
    return this.#layout.asReadonly;
  }

  /**
   * Tells `fn` every change of the layout, once an act, with who did it (shell §2, Who did it): after the act, whatever
   * it wrote on its way. Returns the removal.
   */
  onChange(fn: (change: LayoutChange) => void): () => void {
    return this.#changes.on(fn);
  }

  /**
   * Changes the layout for a while (shell §2, Holds): `change` is a function of the layout value (`layout.ts`,
   * `folds.ts`). Released, by its handle or with its owner, it gives back what it changed but what someone else changed
   * since; never saved, no undo step. Several last at once and are released in any order; one of a name that is held
   * already takes its place.
   */
  hold(name: string, change: (layout: ShellLayout) => ShellLayout, options?: HoldOptions): LayoutHold {
    return this.#held.hold(name, change, options);
  }

  /** The layout without what holds changed of it: what is saved. The layout itself when nothing is held. */
  get unheld(): ShellLayout {
    return this.#holds.given(this.#layout.value);
  }

  /** A write of what the holds made (their own change, a layout put under them): no part of it is taken from them. */
  #holding = false;
  #hold(layout: ShellLayout): void {
    const outer = this.#holding;
    this.#holding = true;
    try {
      this.#setLayout(layout);
    } finally {
      this.#holding = outer;
    }
  }

  /**
   * Writes an operation (`LayoutWrite`), the one way every operation of the shell's is written. What holds changed of
   * the layout may be as it asks already: it is asked of what they give back too (shell §2, Holds: `Holds.under`).
   */
  #write(op: (l: ShellLayout) => ShellLayout | Refusal, reveal?: ViewRef, fitted?: ShellLayout): Refusal | undefined {
    const l = this.#layout.value;
    const next = op(l);
    const refused = isRefusal(next) ? next : undefined;
    if (refused && refused.refused !== 'unchanged') return refused;
    if (this.#holds.active) this.#underHolds(l, op);
    if (refused) return refused;
    this.#setLayout(fitted ?? (next as ShellLayout), reveal, next as ShellLayout);
    return undefined;
  }

  /** Apart from `#write`: a write with nothing held makes no function for it (a drag's frames). */
  #underHolds(l: ShellLayout, op: (l: ShellLayout) => ShellLayout | Refusal): void {
    this.#holds.under(l, (x) => {
      const under = op(x);
      return isRefusal(under) ? x : under;
    });
  }

  /**
   * Every layout write (shell §2, §2.1): fitted by the parts; what refers to the layout follows it in the same batch.
   * `asked`: the layout as its writer asked for it, before what gave way to it (a held part that gave way stays held).
   */
  #setLayout(layout: ShellLayout, reveal?: ViewRef, asked = layout): void {
    // the shell's own, outside any act: what shows fitted
    if (this.#changes && this.#changes.by === undefined)
      return this.#as('fit', () => this.#setLayout(layout, reveal, asked));
    const prev = this.#layout.value;
    // as the parts leave it (a cap per edge, the windows inside the main area: shell §2.2)
    const fitted = this.#parts.fit(this.#aside.without(layout));
    if (!this.#holding) this.#holds.follow(prev, asked === layout ? fitted : asked, this.#changes.by !== 'fit');
    const next = this.#sizing.clampRegion(fitted);
    if (next === prev) return;
    batch(() => {
      this.#layout.set(next);
      this.#panes.follow(prev, next, reveal);
      const ix = layoutIndex(next);
      for (const ref of layoutIndex(prev).views.keys()) {
        if (ix.views.has(ref) || this.#parts.draws(ref)) continue;
        this.#panes.forget(ref);
        this.#viewState.forget(ref);
      }
    });
    this.#sizing.follow(next);
  }

  /** The layout as a value to keep (shell §2, Persistence; `LayoutStore.save`): the app stores it. */
  save(): ShellLayout {
    return this.#parts.saved(this.#store.save());
  }

  /** A stored layout back (validated: another version or a wrong shape is ignored); returns whether it was taken. */
  restore(value: unknown): boolean {
    return this.#as('restore', () => this.#store.restore(value));
  }

  /** The arrangements the app offers by name (`ShellOptions.layouts`); the first is the default. */
  get layouts(): readonly NamedLayout[] {
    return this.#store.layouts;
  }

  /** The id of the named layout the layout still is (the one applied last, the default at a fresh start or after a reset), none after the person's own edit (the app's writes keep it). */
  get currentLayout(): string | undefined {
    return this.#store.current();
  }

  /** A named layout taken: one undo step when the person's, views it lacks at their homes; why not when refused. */
  applyLayout(id: string, options?: ActOptions): Refusal | undefined {
    return this.#act(options, (rules) => this.#store.applyLayout(id, rules));
  }

  /** Whether a view is at its place in the default layout (`resetLocation` would change nothing). */
  atHome(ref: ViewRef): boolean {
    return this.#store.atHome(ref);
  }

  /** A view back at its place in the default layout, shown, the rest kept; one undo step when the person's. */
  resetLocation(ref: ViewRef, options?: ActOptions): Refusal | undefined {
    return this.#act(options, (rules) => this.#store.resetLocation(ref, rules));
  }

  /** Back to the default layout (shell §2, Reset; the person's: not while locked). */
  resetLayout(options?: ActOptions): Refusal | undefined {
    return this.#act(options, (rules) => this.#store.reset(rules));
  }

  // ---------------------------------------------------------------------------------------------------------------
  // What a person does

  /**
   * Shows a view (shell §2): a card, a page or a modal opens in its layer; a placed view becomes its group's active one
   * (the group opens, a window comes to the top, a hidden view comes back); a view not placed yet goes to its home, or
   * to `target`. With `section`, that section is brought into view.
   */
  show(id: string, options: ShowOptions = {}): void {
    const def = this.view(id);
    if (!def) return;
    const ref = viewRef(def.id, def.instances === 'many' ? (options.key ?? 'default') : undefined);
    this.#act(options, (rules) =>
      batch(() => {
        if ('subject' in options) this.#viewState.subjectOf(ref).set(options.subject);
        if (options.section !== undefined) this.#viewState.focusOf(ref).set(options.section);
        const home = options.target ? undefined : this.#parts.home(def.home);
        if (home?.open) {
          home.open(ref, def, options);
          return;
        }
        // Opening a docked view (or a window) leaves Expand: what it opens must show.
        if (this.#chrome.expandedState.value) this.#chrome.expandedState.set(false);
        // Opening a docked view leaves what a part has over it (a card: it shows in the card's place).
        if (!options.target) this.#parts.shown(ref);
        this.#moves.show(ref, def, options, rules);
        this.#lastShow.set({ ref });
      }),
    );
  }

  /**
   * The placed view (docked, in a window, a pane) a `show` named last: a new object per call, so a show that changes no
   * layout (a view already active in an open group) is still heard (shell §3.7: the compact sheet picks it). A layer's
   * view (a card, a page, a modal) is not here: it opens in its layer.
   */
  get lastShow(): ReadonlyState<{ readonly ref: ViewRef } | undefined> {
    return this.#lastShow.asReadonly;
  }

  /** A press on a strip button: shows the view, or folds its open docked group (a pane's or a window's tab never folds). */
  select(ref: ViewRef, options?: ActOptions): void {
    const l = this.#layout.value;
    const place = findView(l, ref);
    if (place?.group.active === ref && !place.group.fold && !place.window && !inRegion(l, place.group.id)) {
      this.#edit(options, (l) => foldGroup(l, place.group.id));
      return;
    }
    // a press that unfolds is the person's act, a step as every unfold (the edge's, the rail's); one that only shows a
    // view in an open group is none (an instance as itself)
    const unfolds = !!place && !place.window && isFolded(l, place.group.id);
    this.show(viewIdOf(ref), { key: keyOf(ref), ...options, ...(!unfolds && ({ under: 'app' } as const)) });
  }

  /** A write of a pure layout operation (folds, `folds.ts`; bands) through the one write; who acts is the caller's. */
  #edit(options: ActOptions | undefined, op: (l: ShellLayout) => ShellLayout): void {
    this.#act(options, () => this.#write(op));
  }

  /** The person's fold of a group, from open only (its edge, the rail, its header or its button shows). */
  fold(group: string, options?: ActOptions): void {
    this.#edit(options, (l) => foldGroup(l, group));
  }

  /** Unfolds a group whoever folded it (its column too when it is under a folded one), showing `ref` in it. */
  unfold(group: string, ref?: ViewRef, options?: ActOptions): void {
    this.#edit(options, (l) => unfoldGroup(l, group, ref));
  }

  /** Folds a group, or unfolds it (`fold`, `unfold`). */
  toggleFold(group: string, options?: ActOptions): void {
    // one or the other, by what shows
    if (isFolded(this.#layout.value, group)) this.unfold(group, undefined, options);
    else this.fold(group, options);
  }

  /** The part's own fold: it has nothing to show (an open group rests; `wake` unfolds it). */
  rest(group: string, options?: ActOptions): void {
    this.#edit(options, (l) => restGroup(l, group));
  }

  /** The part's content came back: a group it rested unfolds; one the person folded stays folded. */
  wake(group: string): void {
    this.#edit(undefined, (l) => wakeGroup(l, group));
  }

  /** An action needs this view: back if hidden, its group (and column) unfolded whoever folded it, active; raised. */
  reveal(ref: ViewRef, options?: ActOptions): void {
    this.show(viewIdOf(ref), { key: keyOf(ref), ...options });
  }

  /**
   * Closes a view where it is (shell §2, close; docking L2, one close rule): a card, page or modal leaves its layer; a
   * placed view is hidden in its place, kept wherever it is (`show` puts it back there), one with a docked home placed on
   * the stage goes home; an instance leaves the layout.
   * Refused for the person when the view is `removable: false` (`Refusal`).
   */
  close(ref: ViewRef, options?: ActOptions): Refusal | undefined {
    return batch(() => {
      // a layer's view, one placed with a docked home (shell §2.1): its part closes it
      if (this.#parts.close(ref, options)) return undefined;
      const person = ruledByPerson(options);
      const refused = this.#acts.closeRefusal(ref, person ? 'person' : 'app');
      const title = this.paneTitle(ref).value;
      if (!refused) this.#act(options, () => this.#moves.close(ref));
      if (!refused && person) {
        const alone = this.#chrome.modeState.value !== 'compact' && !frameShows(this, this.#layout.value);
        this.#acts.say(this.labels.hiddenMessage(title, alone));
      }
      return refused;
    });
  }

  /**
   * Moves a view (shell §2, docking L2: the one way a view changes place): `moveTarget` through the one layout write.
   * Undefined when it moved, else why not (`Refusal`: the rules, a target not there, nothing changed).
   */
  move(ref: ViewRef, target: DockTarget, options?: ActOptions): Refusal | undefined {
    return this.#act(options, (rules) => this.#moves.move(ref, target, rules));
  }

  /** Moves a group's views as one, its active view kept (docking L2, `moveGroup`). */
  moveGroup(group: string, target: DockTarget, options?: ActOptions): Refusal | undefined {
    return this.#act(options, (rules) => this.#moves.moveGroup(group, target, rules));
  }

  /** Pops a view out into a window of its own (at its last place this session, beside `anchorRect`, or cascaded); why not. */
  float(ref: ViewRef, anchorRect?: Rect, options?: ActOptions): Refusal | undefined {
    return this.#act(options, (rules) => this.#moves.float(ref, anchorRect, rules));
  }

  /** A view docked (from a window or the region): into `into` (a group's id; `RightGroup`), default its home. */
  dock(ref: ViewRef, into?: string, options?: ActOptions): void {
    this.#act(options, (rules) => this.#moves.dock(ref, into, rules));
  }

  /** A window's views into another group (a window docked whole). */
  merge(fromGroup: string, intoGroup: string, options?: ActOptions): void {
    this.#act(options, (rules) => this.#moves.merge(fromGroup, intoGroup, rules));
  }

  // ---------------------------------------------------------------------------------------------------------------
  // What is open over the layout (shell §3.6), the frame and its sizes (§3.7, §3.9)

  get card(): ReadonlyState<OpenLayer | undefined> {
    return this.#layers?.card ?? NoLayer;
  }

  get page(): ReadonlyState<OpenLayer | undefined> {
    return this.#layers?.page ?? NoLayer;
  }

  get modal(): ReadonlyState<OpenLayer | undefined> {
    return this.#layers?.modal ?? NoLayer;
  }

  /** Where a card's Back goes: the first card in its chain still registered; none hides Back (shell §3.6). */
  backTarget(open: OpenLayer | undefined): OpenLayer | undefined {
    return this.#layers?.backTarget(open);
  }

  /** The card's Back (shell §3.6): the card it came from opens again in its place; false when it came from none. */
  back(): boolean {
    return this.#layers?.back() ?? false;
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Expand and Fullscreen (shell §3.9)

  /** Expanded (shell §3.9): the shell's chrome away, the main area takes the shell; not saved, left by a docked show. */
  get expanded(): ReadonlyState<boolean> {
    return this.#chrome.expandedState.asReadonly;
  }

  /** Expands (`true`), steps back (`false`), or toggles (no argument). */
  toggleExpanded(on = !this.#chrome.expandedState.value): void {
    this.#chrome.expandedState.set(on);
  }

  /** Whether the shell is fullscreen now (the view writes back what the browser did, its own Esc included). */
  get fullscreen(): ReadonlyState<boolean> {
    return this.#chrome.fullscreen;
  }

  /** What was asked of fullscreen (the view does it, then writes the result); undefined: nothing pending. */
  get fullscreenRequest(): ReadonlyState<boolean | undefined> {
    return this.#chrome.fullscreenRequest;
  }

  /** Whether fullscreen can be asked for here, or why not (an iframe that forbids it; headless: no screen). */
  get fullscreenAvailable(): ReadonlyState<true | string> {
    return this.#chrome.fullscreenAvailable;
  }

  /** Asks for fullscreen (or out of it); nothing where it is not available. */
  requestFullscreen(on?: boolean): void {
    this.#chrome.requestFullscreen(on);
  }

  /** The view's: what the browser did (and the request is done). */
  setFullscreen(on: boolean): void {
    this.#chrome.setFullscreen(on);
  }

  /** The view's: whether fullscreen can be asked for, or why not. */
  setFullscreenAvailable(available: true | string): void {
    this.#chrome.setFullscreenAvailable(available);
  }

  get area(): ReadonlyState<{ width: number; height: number }> {
    return this.#chrome.areaState.asReadonly;
  }

  /** The shell's own measured width (px; 0 while unmeasured, headless). */
  get width(): ReadonlyState<number> {
    return this.#chrome.widthState.asReadonly;
  }

  get mode(): ReadonlyState<ShellMode> {
    return this.#chrome.modeState;
  }

  /** The mode asked for (`ShellOptions.mode`, then `setModeOption`): `auto` follows the width. */
  get modeOption(): ReadonlyState<'auto' | ShellMode> {
    return this.#chrome.modeOptionState.asReadonly;
  }

  /** The mode from now on (shell §3.7): `auto` (by the width), `desktop` or `compact`, as a person picks it. Not saved. */
  setModeOption(mode: 'auto' | ShellMode): void {
    this.#chrome.modeOptionState.set(mode);
  }

  // ---------------------------------------------------------------------------------------------------------------
  // The main area's region (shell §2.1)

  /** The main area's panes as a grid (shell §2.1): equal cells, `columns` defaulting to the square root of the panes. */
  arrangeGrid(columns?: number, options?: ActOptions): void {
    this.#act(options, () => this.#sizing.arrangeGrid(columns), true);
  }

  /** The pane shown alone in the main area (its id: `content` or a view's ref; shell §2.1); undefined: every pane. */
  get maximized(): ReadonlyState<string | undefined> {
    return this.#panes.maximizedState.asReadonly;
  }

  /** Shows a pane alone, or every pane (`PaneState.maximize`); no undo step (a view under a tab is shown for it). */
  maximize(pane: string | undefined, options?: ActOptions): void {
    this.#act({ ...options, under: 'app' }, () => this.#panes.maximize(pane));
  }

  toggleMaximize(pane: string, options?: ActOptions): void {
    this.#act({ ...options, under: 'app' }, () => this.#panes.toggleMaximize(pane));
  }

  /** The pane of the region a person or an agent last worked in: `content` or a view's ref (shell §2.1). */
  get activePane(): ReadonlyState<string> {
    return this.#panes.activeState.asReadonly;
  }

  setActivePane(pane: string): void {
    this.#panes.setActive(pane);
  }

  /** A pane's status (shell §2.1; `PaneState.status`). */
  paneStatus(pane: string): ReadonlyState<PaneStatus> {
    return this.#panes.status(pane);
  }

  /** A pane's port (shell §2.1; `PaneState.port`). */
  panePort(pane: string): PanePort {
    return this.#panes.port(pane);
  }

  /** A pane's own title (`PaneState.setTitle`). Returns the undo. */
  setPaneTitle(pane: string, title: string | ReadonlyState<string>): () => void {
    return this.#panes.setTitle(pane, title);
  }

  /** A pane's title: its own (`setPaneTitle`), else its view's (the app's content: "Main"). */
  paneTitle(pane: string): ReadonlyState<string> {
    return this.#panes.title(pane);
  }

  /** What of a pane's bottom edge the shell's chrome covers (`PaneState.insets`). */
  paneInsets(pane: string): ReadonlyState<PaneInsets> {
    return this.#panes.insets(pane);
  }

  /** The widths of the shell's chrome over the main area's bottom corners (`ShellView`'s `over`): the view's input. */
  setOverChrome(chrome: PaneInsets): void {
    this.#panes.setOverChrome(chrome);
  }

  /** The width of what the main area's corner shows (Put back, the rail's toggle): the view's input. */
  setCornerChrome(width: number): void {
    this.#panes.setCornerChrome(width);
  }

  /** The pane the pointer is over (`content`, a view's ref), or none: the view's input. */
  setPaneHovered(pane: string | undefined): void {
    this.#panes.setHovered(pane);
  }

  /** The pane the focus is in, or none: the view's input. */
  setPaneFocused(pane: string | undefined): void {
    this.#panes.setFocused(pane);
  }

  /** The region node a pane is in (`content`, or the group of a view's ref), if it is in the region. */
  paneNode(pane: string): string | undefined {
    return paneNodeIn(this.#layout.value, pane);
  }

  /** A docked view into a new group under its own (Split below). */
  splitBelow(ref: ViewRef, options?: ActOptions): void {
    this.#act(options, (rules) => this.#moves.splitBelow(ref, rules));
  }

  /** A docked view into the group above or below its own in its column. */
  moveInColumn(ref: ViewRef, dir: -1 | 1, options?: ActOptions): void {
    this.#act(options, (rules) => this.#moves.moveInColumn(ref, dir, rules));
  }

  /**
   * Fits a docked node to its content (a splitter's double-click, shell §3.3): a view of it that fits itself (`setFitter`)
   * does it; else the node takes `measured` (`fitSize`), clamped as a resize. Whether either did.
   */
  fit(nodeId: string, measured?: number, options?: ActOptions): boolean {
    return !!this.#act(options, () => this.#sizing.fit(nodeId, measured), true);
  }

  /** How a view fits its node to its content (`fit`): true when it did. Returns the removal. */
  setFitter(ref: ViewRef, fit: () => boolean): () => void {
    return this.#sizing.setFitter(ref, fit);
  }

  /**
   * A docked node's size: at least `MinGroupSize`, at most what leaves the main area `MinMainSize` (the shell's width
   * known); a pane of the main area's region at least `MinPaneSize`, at most what leaves the content its least size
   * (`clampRegion`, the main area's size known).
   */
  resize(nodeId: string, size: number, options?: ActOptions): void {
    this.#act(options, () => this.#sizing.resize(nodeId, size), true);
  }

  /**
   * A pane's length across its side the person keeps (shell §2.1, A pane as long as its content), px, at least
   * `MinAcrossSize` and at most the side's; `undefined` fits it to its content again. One undo step for the person.
   */
  resizeAcross(groupId: string, px: number | undefined, options?: ActOptions): void {
    this.#act(options, () => this.#sizing.resizeAcross(groupId, px), true);
  }

  /** `auto`'s mode follows this (the shell's own width, px). */
  setWidth(width: number): void {
    this.#sizing.setWidth(width);
  }

  /**
   * The main area's size: windows open and stay inside it (`fitWindows`), the region's panes give way. `rtl`: the page
   * runs right to left, so the left column and what else is docked lie mirrored (the free rectangle with them, shell §2.1).
   */
  setArea(width: number, height: number, rtl = false): void {
    batch(() => {
      this.#chrome.rtlState.set(rtl);
      this.#sizing.setArea(width, height);
    });
  }

  /**
   * `ref` beside a node of the main area's region (`of`: the app's content, a region group's id, or a view's ref: its
   * group), on `side`, `size` px (default `DefaultGroupSize`, at least `MinPaneSize`). A view opened anew comes in; a
   * placed one moves (from the right column, a window, another pane). Ends Expand and a maximize.
   */
  split(ref: ViewRef, side: StageSide, of = 'content', size?: number, options?: ActOptions): void {
    this.#act(options, (rules) => batch(() => this.#moves.split(ref, side, of, size, rules)));
  }

  /**
   * Places a view on the stage (shell §2.1): `beside` the content at `side`, `replace` it, `over` it, or `off`; `home`,
   * back in its tab (A docked home).
   */
  place(ref: ViewRef, placement: StagePlacement | 'home', side?: StageSide, options?: ActOptions): PlaceResult {
    const p = this.part<StagePlacements>('placements');
    if (!p) return this.#noPlacements();
    const go = () => this.#act(options, (rules) => p.place(ref, placement, side, rules))!;
    // the bands the edge's cap folded to make room said (shell §2.1, A cap per edge)
    const [r, folded] = this.#parts.model<BandsModel>('bands')?.collectFolds(go) ?? [go(), []];
    return r.ok && folded.length ? { ...r, folded } : r;
  }

  #noPlacements(): PlaceResult {
    return { ok: false, reason: this.labels.noPart('placements'), refusal: noPart('placements') };
  }

  /** Whether a group has a view that shows (registered, not flagged off, not hidden): a pane that shows. */
  readonly #groupShows: GroupShows = (g, l) => hasShown(this, g, l);

  /** A window's rectangle: at least its views' least size, inside the main area (`fitWindows`); the person's not while locked. */
  setWindowRect(groupId: string, rect: Rect, options?: ActOptions): void {
    this.#act(options, () => this.#write((l) => setWindowRect(l, groupId, rect)), true);
  }

  /** A window on top of the others; no undo step, whoever's. */
  raise(groupId: string, options?: ActOptions): void {
    this.#as(options?.by ?? 'app', () => this.#write((l) => raiseWindow(l, groupId)));
  }

  /** Marks `ref` changed out of sight (shell §3.2): a dot on its rail button and tab until it shows; none while it shows. */
  markChanged(ref: ViewRef): void {
    this.changedViews.mark(ref);
  }

  /** The views out of view by the person's choice (`close` of a docked single view; `show` brings one back). */
  get hiddenViews(): ReadonlyState<readonly ViewRef[]> {
    return this.#hiddenViews;
  }

  /** Shows or hides the rail (and the docked column with it); why not in a shell without it (the column always shows). */
  toggleRail(shown = !this.#layout.value.rail, options?: ActOptions): Refusal | undefined {
    if (!this.hasPart('rail')) return noPart('rail');
    this.#edit(options, (l) => setRail(l, shown));
    return undefined;
  }

  get railShown(): ReadonlyState<boolean> {
    return this.#railShown;
  }

  /** What an instance is about (`show`'s `subject`). */
  subject(ref: ViewRef): ReadonlyState<unknown> {
    return this.#viewState.subject(ref);
  }

  /** The section a `show` asked for (a new value each time it asks). */
  focus(ref: ViewRef): ReadonlyState<string | undefined> {
    return this.#viewState.focus(ref);
  }

  // The content share's insets (shell §2.1)

  /** What the stage's line and bottom row take (`Stage`'s `onStageChrome`): `contentInsets` keeps clear of them. */
  setStageChrome(chrome: ContentChrome): void {
    this.#stageChrome.set({ top: Math.max(0, chrome.top), bottom: Math.max(0, chrome.bottom) });
  }

  /**
   * The content and `refs` as the cells of a grid (shell §2.1, A grid over the free rectangle), in one call and one undo
   * step: `2x1` side by side, `1x2` one over the other, `2x2` four; the content first, then `refs` in their order (as
   * many as the shape has cells). The other panes beside the content are closed. Refused (a view that may not lie beside
   * the content), nothing changes.
   */
  grid(refs: readonly ViewRef[], shape: GridShape, options?: ActOptions): PlaceResult {
    const p = this.part<StagePlacements>('placements');
    if (!p) return this.#noPlacements();
    return this.#act(options, (rules) =>
      p.grid(refs, shape, rules, (columns, order) => this.#sizing.arrangeGrid(columns, order)),
    )!;
  }

  /** The stage's chrome as last told (`setStageChrome`). */
  get stageChrome(): ReadonlyState<ContentChrome> {
    return this.#stageChrome.asReadonly;
  }
}
