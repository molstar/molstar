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
import { fitWindows } from './region-sizes.js';
import { RegionSizing } from './region-sizing.js';
import { ShellChrome } from './shell-chrome.js';
import { ShellRegion } from './shell-region.js';
import { DefaultShellLabels, type ShellLabels } from './shell-labels.js';
import { type PlacementHost, placeMissing, placementOf } from './view-placement.js';
import { reordered, ViewRegistry } from './view-registry.js';
import { ShellHolds } from './shell-holds.js';
import { ShellMoves } from './shell-moves.js';
import { type PlaceResult, type StagePlacement, StagePlacements } from './placements.js';
import { BandCap, ShellBands } from './bands.js';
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
  isLayerHome,
  keyOf,
  type LayoutBy,
  type LayoutChange,
  type LayoutHold,
  type NamedLayout,
  type RailItem,
  ruledByPerson,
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
  a.bottomRight === b.bottomRight;

/** A number for each model (`ShellModel.uid`: ids of its elements unique on a page with several shells). */
let nextShellId = 1;

/**
 * The shell's state (shell §2), DOM-free: what is registered (views, sections, rail items), the layout (the value an app
 * saves and restores), what is open in the layers over it, the mode. Operations are named for what a person does; each
 * is one change of the layout.
 */
export class ShellModel extends ShellRegion {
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
  /** The views placed on the stage (shell §2.1, `placements.ts`): `over`, the last placements, the motion. */
  readonly placements: StagePlacements;
  /** The bands along the content's edges (shell §2.1, Bands; `bands.ts`): their mode, order, size and fold. */
  readonly bands: ShellBands;
  /** The cap per edge (shell §2.1, A cap per edge; `bands.ts`): every write capped; `place` says what it folded. */
  readonly #cap: BandCap;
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
  /** Each view's last window rectangle this session (a window closed and opened again comes back there). */
  readonly #lastRects = new Map<ViewRef, Rect>();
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
  /** The content's share of the free rectangle (shell §2.1): `free` less the panes placed beside the content. */
  readonly contentRect: ReadonlyState<Rect>;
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
  /** The part of the main area no docked part covers (the region's box: a grid is even over it). */
  readonly #docked: ReadonlyState<Rect>;
  readonly #stageChrome = new State<ContentChrome>(NoChrome, (a, b) => a.top === b.top && a.bottom === b.bottom);

  constructor(options: ShellOptions = {}) {
    const labels: ShellLabels = Object.freeze({ ...DefaultShellLabels, ...options.labels });
    // the chrome first: the base reads it (`ShellPresentation`); its lookup of a view is this model's, once made
    let self: ShellModel | undefined;
    const view = (id: string) => self?.view(id);
    const chrome = new ShellChrome(
      options.mode ?? 'auto',
      options.compactWidth ?? 720,
      labels.fullscreenUnavailable,
      view,
    );
    // the main area's panes and sizes (`shell-region.ts`): the base's operations over the parts made below
    super(chrome, {
      panes: () => self!.#panes,
      sizing: () => self!.#sizing,
      moves: () => self!.#moves,
      layout: () => self!.#layout.value,
      act: (options, fn, locks) => self!.#act(options, fn, locks),
    });
    this.source = options.source;
    self = this;
    this.#chrome = chrome;
    this.labels = labels;
    this.folds = { bottomFold: options.bottomFold ?? 'rail' };
    this.dropOutside = options.dropOutside ?? 'float';
    this.docking = options.docking ?? 'beside';
    this.focusOnPress = options.focusOnPress ?? this.docking === 'over';
    this.#registry = new ViewRegistry({
      place: (defs) => this.#as('app', () => this.#setLayout(placeMissing(this.#placement, this.#layout.value, defs))),
      dropLayers: (removed) => this.#chrome.dropViews(removed),
      // contributions by state (shell §2): an order that changes moves the view's tabs only
      reorder: (id) => this.#as('app', () => this.#setLayout(reordered(this.#layout.value, id, (r) => this.view(r)))),
    });
    this.#views = this.#registry.views;
    this.#absent = this.#registry.absent;
    this.#placement = placementOf(
      (id) => this.view(id),
      options,
      () => this.free.value,
    );
    this.#layout = new State(validateLayout(options.layout) ?? defaultLayoutOf(options.layouts));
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
      setLayout: (l) => this.#setLayout(l),
      write: (op, fit) => void this.#write(op, undefined, fit),
      personAct: () => (this.#acts?.inStep ?? false) && !this.#holding,
      desktop: () => this.#chrome.modeState.value === 'desktop',
      unmaximize: () => this.#maximized.set(undefined),
      gridArea: () => this.#docked.value,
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
      float: (pane) => this.float(pane),
      close: (pane) => this.close(pane),
    });
    this.#maximized = this.#panes.maximizedState;
    const f = new FreeRect(options, this.#layout, this.#chrome, this.#registry, this.#groupShows, this.#maximized);
    ({ free: this.free, contentRect: this.contentRect, insets: this.freeInsets } = f);
    this.#docked = f.docked;
    this.#panes.setBandsOver(derive(f.geometry, (g) => g.over));
    this.stageInsets = derive(
      [f.contentBoxInsets, this.#panes.insets('content')],
      (b, covers): ContentInsets => ({
        top: b.top,
        right: b.right,
        bottom: b.bottom,
        left: b.left,
        bottomLeft: covers.bottomLeft,
        bottomRight: covers.bottomRight,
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
        lastRects: this.#lastRects,
        holds: this.#holds,
        setLayout: (l, reveal) => this.#setLayout(l, reveal),
        write: (op, reveal) => this.#write(op, reveal),
        setWhole: (l) => this.#hold(this.#sizing.fitted(this.#holds.over(l))),
        move: (ref, target, rules) => this.#moves.move(ref, target, rules),
        dock: (ref, rules) => this.#moves.dock(ref, undefined, rules),
        clearSteps: () => this.#acts.clear(),
        forgetSession: () => {
          this.#lastRects.clear();
          this.#moves.clearOver();
          this.#maximized.set(undefined);
        },
        embedded: () => this.#chrome.modeOptionState.value === 'embedded',
      },
      options.layouts,
      options.layout ? undefined : options.layouts?.[0]?.id,
    );
    // an undone value is placed as a restore places it (a view registered since keeps its place), the steps kept
    const persisted = () => this.#sizing.persisted(this.#layout.value);
    this.#acts = new PersonActs(
      {
        layout: this.#layout,
        moves: (r) => this.view(r)?.moves,
        removable: (r) => this.view(r)?.removable !== false,
        persisted,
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
      area: this.#chrome.areaState,
      mode: this.#chrome.modeState,
      lastRects: this.#lastRects,
      shows: (ref) => this.shows(ref),
      showPanes: () => {
        if (this.#chrome.expandedState.value) this.#chrome.expandedState.set(false);
        this.#maximized.set(undefined);
      },
    });
    giveWay(this.#layout, this.#absent, (l) => this.#setLayout(l)); // a conditional view gives way (`give-way.ts`)
    this.placements = new StagePlacements(this, (ref) => {
      this.#panes.forget(ref);
      this.#viewState.forget(ref);
    });
    this.bands = new ShellBands(this, f, (o, op) => this.#edit(o, op), options.band);
    // a cap per edge (shell §2.1): the starting layout capped too
    this.#cap = new BandCap(this, this.bands.maxOpen, (o, op) => this.#edit(o, op));
    this.#setLayout(this.#layout.value);
    const layered = (ref: ViewRef) => this.#chrome.layered(ref) || this.placements.holds(ref);
    const layers = [this.card, this.page, this.modal, this.placements.over, this.placements.inPlace];
    this.#held = new ShellHolds({
      layout: this.#layout,
      holds: this.#holds,
      changes: this.#changes,
      sizing: this.#sizing,
      write: (l) => this.#hold(l),
      capped: (l) => this.#cap.capped(l),
      here: (ref) =>
        !!this.view(ref) &&
        !this.#absent.value.has(viewIdOf(ref)) &&
        (layered(ref) || (!!findView(this.#layout.value, ref) && !this.#layout.value.hidden.includes(ref))),
      sources: [this.#views, this.#absent, ...layers],
    });
    this.changedViews = new ChangedViews({
      known: (ref) => !!this.view(ref),
      here: (ref) => !!this.view(ref) && (!!findView(this.#layout.value, ref) || layered(ref)),
      sources: [this.#layout, this.#views, ...layers],
    });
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
  #write(
    op: (l: ShellLayout) => ShellLayout | Refusal,
    reveal?: ViewRef,
    fit?: (l: ShellLayout) => ShellLayout,
  ): Refusal | undefined {
    const l = this.#layout.value;
    const next = op(l);
    const refused = isRefusal(next) ? next : undefined;
    if (refused && refused.refused !== 'unchanged') return refused;
    if (this.#holds.active)
      this.#holds.under(l, (x) => {
        const under = op(x);
        return isRefusal(under) ? x : under;
      });
    if (refused) return refused;
    this.#setLayout(fit ? fit(next as ShellLayout) : (next as ShellLayout), reveal, next as ShellLayout);
    return undefined;
  }

  /**
   * Every layout write (shell §2, §2.1): the windows fitted; what refers to the layout follows it in the same batch.
   * `asked`: the layout as its writer asked for it, before what gave way to it (a held part that gave way stays held).
   */
  #setLayout(layout: ShellLayout, reveal?: ViewRef, asked = layout): void {
    // the shell's own, outside any act: what shows fitted
    if (this.#changes && this.#changes.by === undefined)
      return this.#as('fit', () => this.#setLayout(layout, reveal, asked));
    const prev = this.#layout.value;
    const area = this.#chrome.areaState.value;
    // a cap per edge (shell §2.1): kept by every write (the bands are made after the first writes)
    const capped = this.#cap ? this.#cap.capped(layout) : layout;
    if (!this.#holding) this.#holds.follow(prev, asked === layout ? capped : asked, this.#changes.by !== 'fit');
    const next = this.#sizing.clampRegion(fitWindows(capped, area, (r) => this.view(r)?.minSize));
    if (next === prev) return;
    batch(() => {
      this.#layout.set(next);
      this.#panes.follow(prev, next, reveal);
      const ix = layoutIndex(next);
      for (const ref of layoutIndex(prev).views.keys()) {
        if (ix.views.has(ref) || this.#chrome.layered(ref) || this.placements.holds(ref)) continue;
        this.#panes.forget(ref);
        this.#viewState.forget(ref);
      }
    });
  }

  /** The layout as a value to keep (shell §2, Persistence; `LayoutStore.save`): the app stores it. */
  save(): ShellLayout {
    return this.placements.saved(this.#store.save());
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
        if (!options.target && isLayerHome(def.home)) {
          this.#chrome.open(ref, def, options.anchor);
          return;
        }
        // Opening a docked view (or a window) leaves Expand: what it opens must show.
        if (this.#chrome.expandedState.value) this.#chrome.expandedState.set(false);
        // Opening a docked view leaves a card (it shows in the card's place).
        if (this.#chrome.cardState.value && !options.target) this.#chrome.cardState.set(undefined);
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
      if (this.#chrome.closeLayer(ref)) return undefined;
      // placed with a docked home (shell §2.1, A docked home): closed, it goes home, as `off` does
      const p = this.placements;
      if (
        p.homeBound(ref) &&
        !p.holds(ref) &&
        p.placementOf(ref) !== 'off' &&
        !p.refusal(ref, 'home', undefined, ruledByPerson(options) ? 'person' : 'app')
      ) {
        this.place(ref, 'home', undefined, options);
        return undefined;
      }
      const person = ruledByPerson(options);
      const refused = this.#acts.closeRefusal(ref, person ? 'person' : 'app');
      const title = this.paneTitle(ref).value;
      if (!refused) this.#act(options, () => this.#moves.close(ref));
      if (!refused && person) this.#acts.say(this.labels.hiddenMessage(title));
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

  /** Pops a view out into a window of its own (at its last place this session, beside `anchorRect`, or cascaded). */
  float(ref: ViewRef, anchorRect?: Rect, options?: ActOptions): void {
    this.#act(options, (rules) => this.#moves.float(ref, anchorRect, rules));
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
  // The main area's region (shell §2.1)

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
    // the bands the edge's cap folded to make room said (shell §2.1, A cap per edge)
    const [r, folded] = this.#cap.collectFolds(
      () => this.#act(options, (rules) => this.placements.place(ref, placement, side, rules))!,
    );
    return r.ok && folded.length ? { ...r, folded } : r;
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

  /** Shows or hides the rail (and the docked column with it). */
  toggleRail(shown = !this.#layout.value.rail, options?: ActOptions): void {
    this.#edit(options, (l) => setRail(l, shown));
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
    return this.#act(options, (rules) =>
      this.placements.grid(refs, shape, rules, (columns, order) => this.#sizing.arrangeGrid(columns, order)),
    )!;
  }

  /** The stage's chrome as last told (`setStageChrome`). */
  get stageChrome(): ReadonlyState<ContentChrome> {
    return this.#stageChrome.asReadonly;
  }
}
