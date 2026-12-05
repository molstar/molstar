/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { batch, derive, type ReadonlyState, State } from '@molstar/core/reactive';
import {
  allGroups,
  DefaultBottomSize,
  DefaultColumnSize,
  defaultLayout,
  findView,
  type GroupNode,
  inRegion,
  inRightColumn,
  layoutIndex,
  type DockTarget,
  isRefusal,
  type MoveRules,
  moveTarget,
  type Refusal,
  moveView,
  type Rect,
  raiseWindow,
  removeView,
  selectView,
  setFold,
  setRail,
  setWindowRect,
  type ShellLayout,
  unfoldStranded,
  validateLayout,
  type ViewRef,
} from './layout.js';

import { PaneState } from './pane-state.js';
import { fitWindows, followPane, paneNodeIn } from './region-sizes.js';
import { RegionSizing } from './region-sizing.js';
import { ShellChrome } from './shell-chrome.js';
import { DefaultShellLabels, type ShellLabels } from './shell-labels.js';
import { newWindowRect, type PlacementHost, placeAtHome, placeMissing, type WindowHost } from './view-placement.js';
import { ViewRegistry } from './view-registry.js';
import { ShellMoves } from './shell-moves.js';
import { ViewState } from './view-state.js';
import {
  isLayerHome,
  keyOf,
  type OpenLayer,
  type PaneInsets,
  type PanePort,
  type PaneStatus,
  type RailItem,
  type ShellMode,
  type ShellOptions,
  type ShellSection,
  type ShellViewDef,
  type ShowOptions,
  type StageSide,
  type TopMode,
  viewIdOf,
  viewRef,
} from './shell-types.js';

export { DefaultShellLabels, type ShellLabels } from './shell-labels.js';
export {
  keyOf,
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
  type TopMode,
  UnmeasuredArea,
  type ViewHome,
  type ViewPlacement,
  viewIdOf,
  viewRef,
} from './shell-types.js';

/** The person's fold (shell D2): a press on the open view, the fold's button, `collapse`. */
const PersonFold = { by: 'person' } as const;

/** A number for each model (`ShellModel.uid`: ids of its elements unique on a page with several shells). */
let nextShellId = 1;

/**
 * The shell's state (shell §2), DOM-free: what is registered (views, sections, rail items), the layout (a `State` of
 * a `ShellLayout`, the value an app saves and restores), what is open in the layers over it (a card, a page, a modal),
 * the mode. Operations are named for what a person does (show, select, move, float, dock, close); each is one
 * change of the layout.
 */
export class ShellModel {
  /** What is registered (`view-registry.ts`): the views and which are absent are read here. */
  readonly #registry: ViewRegistry;
  readonly #views: State<ReadonlyMap<string, ShellViewDef>>;
  readonly #absent: State<ReadonlySet<string>>;
  readonly #layout: State<ShellLayout>;
  readonly #defaultLayout: ShellLayout;
  /** The layers and the frame's chrome (`shell-chrome.ts`); the model reads and writes its states. */
  readonly #chrome: ShellChrome;
  readonly #card: State<OpenLayer | undefined>;
  readonly #page: State<OpenLayer | undefined>;
  readonly #modal: State<OpenLayer | undefined>;
  readonly #width: State<number>;
  readonly #area: State<{ width: number; height: number }>;
  readonly #modeOption: State<'auto' | ShellMode>;
  readonly #mode: ReadonlyState<ShellMode>;
  /** Expanded (shell §3.9): the shell's chrome away, the main area takes the shell. */
  readonly #expanded: State<boolean>;
  /** What placing a view reads (`view-placement.ts`): the edge containers' sizes when made (`ShellOptions.sizes`). */
  readonly #placement: PlacementHost;
  /** The moves (`shell-moves.ts`): each builds a `DockTarget` and writes through `#setLayout`. */
  readonly #moves: ShellMoves;
  /** Which views the person may move (`ShellOptions.moves`), and the layout fixed for them (docking L1). */
  readonly #movable: 'chosen' | 'all';
  readonly #locked: State<boolean>;
  /** Inside the person's act (`asPerson`): the moves are under the person's rules. */
  #person = 0;
  /** A view's own state (`view-state.ts`): its subject and section focus. */
  readonly #viewState = new ViewState();
  /** The panes' state (`pane-state.ts`); the model reads and writes the maximized and the active pane. */
  readonly #panes: PaneState;
  readonly #maximized: State<string | undefined>;
  readonly #activePane: State<string>;
  /** The sizes of what is docked and of the region (`region-sizing.ts`). */
  readonly #sizing: RegionSizing;
  readonly #top: TopMode;
  readonly #hiddenViews: ReadonlyState<readonly ViewRef[]>;
  readonly #railShown: ReadonlyState<boolean>;
  /** Each view's last window rectangle this session (a window closed and opened again comes back there). */
  readonly #lastRects = new Map<ViewRef, Rect>();
  /** The shell's words (shell §6): the app's (`ShellOptions.labels`) over `DefaultShellLabels`, merged once. */
  readonly labels: ShellLabels;
  /** Unique among the models on a page: the view's element ids start with it (two shells, no clash). */
  readonly uid = `msui-shell-${nextShellId++}`;

  constructor(options: ShellOptions = {}) {
    this.labels = Object.freeze({ ...DefaultShellLabels, ...options.labels });
    this.#registry = new ViewRegistry({
      place: (defs) => this.#setLayout(placeMissing(this.#placement, this.#layout.value, defs)),
      dropLayers: (removed) => this.#chrome.dropViews(removed),
    });
    this.#views = this.#registry.views;
    this.#absent = this.#registry.absent;
    this.#chrome = new ShellChrome(
      options.mode ?? 'auto',
      options.compactWidth ?? 720,
      this.labels.fullscreenUnavailable,
      (id) => this.view(id),
    );
    this.#card = this.#chrome.cardState;
    this.#page = this.#chrome.pageState;
    this.#modal = this.#chrome.modalState;
    this.#width = this.#chrome.widthState;
    this.#area = this.#chrome.areaState;
    this.#modeOption = this.#chrome.modeOptionState;
    this.#mode = this.#chrome.modeState;
    this.#expanded = this.#chrome.expandedState;
    this.#top = options.top ?? 'split';
    const sizes = options.sizes;
    this.#placement = {
      view: (id) => this.view(id),
      sizes: {
        left: sizes?.left ?? DefaultColumnSize,
        right: sizes?.right ?? DefaultColumnSize,
        bottom: sizes?.bottom ?? DefaultBottomSize,
      },
      top: this.#top,
    };
    this.#movable = options.moves ?? 'chosen';
    this.#locked = new State(options.locked ?? false);
    this.#defaultLayout = defaultLayout();
    this.#layout = new State(validateLayout(options.layout) ?? this.#defaultLayout);
    if (this.#modeOption.value === 'embedded') this.#layout.set(setRail(this.#layout.value, false));
    // A new list only when it changes (every layout write makes a new array).
    this.#hiddenViews = derive(
      this.#layout,
      (l) => l.hidden,
      (a, b) => a.length === b.length && a.every((v, i) => v === b[i]),
    );
    this.#railShown = derive(this.#layout, (l) => l.rail);
    this.#sizing = new RegionSizing({
      layout: this.#layout,
      area: this.#area,
      width: this.#width,
      groupShows: this.#groupShows,
      setLayout: (l) => this.#setLayout(l),
      unmaximize: () => this.#maximized.set(undefined),
    });
    this.#panes = new PaneState({
      layout: this.#layout,
      views: this.#views,
      absent: this.#absent,
      hiddenViews: this.#hiddenViews,
      groupShows: this.#groupShows,
      view: (id) => this.view(id),
      mainTitle: this.labels.mainTitle,
      setLayout: (l) => this.#setLayout(l),
      float: (pane) => this.float(pane),
      close: (pane) => this.close(pane),
    });
    this.#maximized = this.#panes.maximizedState;
    this.#activePane = this.#panes.activeState;
    this.#moves = new ShellMoves({
      layout: this.#layout,
      setLayout: (l, reveal) => this.#setLayout(l, reveal),
      view: (id) => this.view(id),
      placement: this.#placement,
      windowHost: () => this.#windowHost(),
      lastRects: this.#lastRects,
      shows: (ref) => this.shows(ref),
      rules: () => this.#rules(),
      showPanes: () => {
        if (this.#expanded.value) this.#expanded.set(false);
        this.#maximized.set(undefined);
      },
    });
  }

  /**
   * The rules a move is under now (docking L1, Whose moves the locks govern): a view's `moves` for every move; the lock
   * and the chosen views only for the person's (`asPerson`).
   */
  #rules(): MoveRules {
    const moves = (r: ViewRef) => this.view(r)?.moves;
    if (!this.#person) return { moves };
    const chosen = this.#movable === 'all' ? undefined : (r: ViewRef) => this.view(r)?.moves !== undefined;
    return { locked: this.#locked.value, chosen, moves };
  }

  /**
   * The layout fixed for the person (docking L1, Locks; `ShellOptions.locked`), settable: no layout rows and no drag,
   * the person's layout commands refused; the app's own calls still move views.
   */
  get locked(): State<boolean> {
    return this.#locked;
  }

  /** Whether the person may move a view: the layout not locked, and the view chosen (`moves`, or `moves: 'all'`). */
  mayMove(ref: ViewRef): boolean {
    return !this.#locked.value && (this.#movable === 'all' || this.view(ref)?.moves !== undefined);
  }

  /**
   * Runs `fn` as the person's act (a menu row, a header's button, a command run by the person): its moves are checked
   * as the person's (docking L1, Whose moves the locks govern). An app's own call is not wrapped.
   */
  asPerson<T>(fn: () => T): T {
    this.#person++;
    try {
      return fn();
    } finally {
      this.#person--;
    }
  }

  // ---------------------------------------------------------------------------------------------------------------
  // What is registered

  get views(): ReadonlyState<ReadonlyMap<string, ShellViewDef>> {
    return this.#views.asReadonly;
  }

  view(id: string): ShellViewDef | undefined {
    return this.#views.value.get(viewIdOf(id));
  }

  /** Views whose `visible` flag is false: their strips leave them out. */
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
   * (unless the layout has it already: a stored layout keeps where the person put it); a view with another home waits
   * for `show`. A view registered again under its id replaces the one before (its `visible` flag followed instead);
   * the undo of the one before then leaves it.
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

  /** What a new window's rectangle reads, as it is now. */
  #windowHost(): WindowHost {
    return { area: this.#area.value, lastRects: this.#lastRects, mode: this.#mode.value, layout: this.#layout.value };
  }

  // ---------------------------------------------------------------------------------------------------------------
  // The layout

  get layout(): ReadonlyState<ShellLayout> {
    return this.#layout.asReadonly;
  }

  /**
   * Every layout write (shell §2, §2.1): the windows fitted (their views' least sizes, inside the main area), and what
   * refers to the layout follows it in the same batch. The maximized and the active pane follow what their region
   * group shows (a tab switch); a maximize ends when its pane is no longer one (closed, docked out of the main area)
   * and when `reveal` (a view shown or moved) lands in the region outside it (it would stay hidden behind the
   * maximize); the active pane falls back to `content` when its ref is no longer a pane. What was kept for a ref that
   * left the layout and every layer goes (its port's states, its title, its subject and section focus; a port an app
   * holds keeps working, and a new one is made on demand).
   */
  #setLayout(layout: ShellLayout, reveal?: ViewRef): void {
    const prev = this.#layout.value;
    const next = this.#sizing.clampRegion(fitWindows(layout, this.#area.value, (r) => this.view(r)?.minSize));
    if (next === prev) return;
    batch(() => {
      this.#layout.set(next);
      const ix = layoutIndex(next);
      const m = this.#maximized.value;
      if (m !== undefined) {
        // Out of its window into the region, or out of the region into a window: no longer the pane maximized.
        const moved = m !== 'content' && !!layoutIndex(prev).views.get(m)?.window !== !!ix.views.get(m)?.window;
        this.#maximized.set(moved ? undefined : followPane(ix, m, true, reveal));
      }
      const active = this.#activePane.value;
      if (active !== 'content') this.#activePane.set(followPane(ix, active, false) ?? 'content');
      const before = layoutIndex(prev).views;
      for (const ref of before.keys()) {
        if (ix.views.has(ref) || this.#chrome.layered(ref)) continue;
        this.#panes.forget(ref);
        this.#viewState.forget(ref);
      }
    });
  }

  /**
   * The layout as a value to keep (shell §2, persistence): views whose geometry is not to be remembered
   * (`remember: false`) and instances whose key the app maps back on restore are left as they are; the app stores it.
   */
  save(): ShellLayout {
    // the person's sizes, not what a narrower shell made of them for now (`#clampSizes`)
    let l = this.#sizing.persisted(this.#layout.value);
    for (const ref of allGroups(l).flatMap((g) => g.views)) {
      // an on-demand view is not opened by a restore (it opens when asked): left out, placed at its home hidden
      const def = this.view(ref);
      if (def?.remember === false || def?.onDemand) l = removeView(l, ref);
    }
    return l;
  }

  /**
   * A stored layout back (validated: another version or a wrong shape is ignored, and the current one stays); the views
   * it does not have go to their homes. Returns whether it was taken.
   */
  restore(value: unknown): boolean {
    const l = validateLayout(value);
    if (!l) return false;
    this.#sizing.reset();
    this.#setLayout(
      this.#sizing.clampSizes(unfoldStranded(placeMissing(this.#placement, l, [...this.#views.value.values()]))),
    );
    return true;
  }

  /** Back to the default layout: every view at its home, nothing hidden, windows closed, the rail shown. */
  resetLayout(): void {
    batch(() => {
      this.#lastRects.clear();
      this.#sizing.reset();
      this.#moves.clearOver();
      this.#maximized.set(undefined);
      const l = placeMissing(this.#placement, this.#defaultLayout, [...this.#views.value.values()]);
      // Embedded keeps its rail hidden (the host page drives it).
      this.#setLayout(this.#modeOption.value === 'embedded' ? setRail(l, false) : l);
    });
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
    batch(() => {
      if ('subject' in options) this.#viewState.subjectOf(ref).set(options.subject);
      if (options.section !== undefined) this.#viewState.focusOf(ref).set(options.section);
      if (!options.target && isLayerHome(def.home)) {
        this.#chrome.open(ref, def, options.anchor);
        return;
      }
      // Opening a docked view (or a window) leaves Expand: what it opens must show.
      if (this.#expanded.value) this.#expanded.set(false);
      // Opening a docked view leaves a card (it shows in the card's place).
      if (this.#card.value && !options.target) this.#card.set(undefined);
      let l = this.#layout.value;
      const place = findView(l, ref);
      if (def.onDemand && place && !options.target) this.#moves.noteOver(ref, l);
      if (place && !options.target) {
        l = selectView(l, ref);
        if (place.window) l = raiseWindow(l, place.window.group.id);
      } else if (options.target) {
        // the app's move, checked as every move is (docking L1); refused, the view shows where it is or at home
        const moved = moveTarget(l, ref, options.target, this.#rules());
        l = !isRefusal(moved) ? moved : place ? selectView(l, ref) : placeAtHome(this.#placement, l, ref, def, true);
      } else if (def.home === 'float') {
        l = moveView(l, ref, { kind: 'float', rect: newWindowRect(this.#windowHost(), ref, def, options.anchorRect) });
      } else {
        l = placeAtHome(this.#placement, l, ref, def, true);
      }
      // Shown in the right column while the rail (and the column with it) is hidden: the rail comes back.
      const now = findView(l, ref);
      this.#setLayout(l.rail || !now || now.window || !inRightColumn(l, now.group.id) ? l : setRail(l, true), ref);
    });
  }

  /** Where a card's Back goes: the first card in its chain still registered; none hides Back (shell §3.6). */
  backTarget(open: OpenLayer | undefined): OpenLayer | undefined {
    return this.#chrome.backTarget(open);
  }

  /**
   * The card's Back (shell §3.6): the card it was opened from opens again in its place (with the one that card came
   * from). False when the card came from no other (a registration gone since is skipped).
   */
  back(): boolean {
    return this.#chrome.back();
  }

  /**
   * A press on a view's button in its strip: shows it, or, when it is already the open one of an open group docked
   * beside the main area, folds the group (a rail's panel closes to the rail). A pane's tab (in the main area's region,
   * on its top) and a window's never fold: a pane has no strip to fold to.
   */
  select(ref: ViewRef): void {
    const l = this.#layout.value;
    const place = findView(l, ref);
    // Not placed: shown as what it is (an instance keeps its key).
    if (!place) return this.show(viewIdOf(ref), { key: keyOf(ref) });
    if (place.group.active === ref && !place.group.fold && !place.window && !inRegion(l, place.group.id)) {
      this.#setLayout(setFold(this.#layout.value, place.group.id, PersonFold));
      return;
    }
    this.show(viewIdOf(ref), { key: keyOf(ref) });
  }

  /** Folds a group to its strip (by the person, shell D2), or opens it. */
  collapse(groupId: string, collapsed = true): void {
    this.#setLayout(setFold(this.#layout.value, groupId, collapsed ? PersonFold : undefined));
  }

  /**
   * Closes a view where it is (shell §2, close): a card, page or modal leaves its layer; a single view docked beside the
   * main area is hidden (its place kept); one with a docked home closed from a window goes back home, hidden. Any other
   * leaves the layout: a view in the main area's region or on its top, an instance, and a view whose home places it at
   * `show` (`float`, `stage`, `top`); shown again, it goes to its home.
   */
  close(ref: ViewRef): void {
    batch(() => {
      for (const layer of [this.#card, this.#page, this.#modal]) {
        if (layer.value?.ref === ref) {
          layer.set(undefined);
          return;
        }
      }
      this.#moves.close(ref);
    });
  }

  /**
   * Moves a view (shell §2, docking L2: the one way a view changes place): `moveTarget` through the one layout write.
   * Undefined when it moved, else why not (`Refusal`: the rules, a target not there, nothing changed).
   */
  move(ref: ViewRef, target: DockTarget): Refusal | undefined {
    return this.#moves.move(ref, target);
  }

  /** Moves a group's views as one, its active view kept (docking L2, `moveGroup`). */
  moveGroup(group: string, target: DockTarget): Refusal | undefined {
    return this.#moves.moveGroup(group, target);
  }

  /** Pops a view out into a window of its own (at its last place this session, beside `anchorRect`, or cascaded). */
  float(ref: ViewRef, anchorRect?: Rect): void {
    this.#moves.float(ref, anchorRect);
  }

  /**
   * A view docked (from a window, the main area's region, another group): into `into` (a docked group's id, made at its
   * side or beside the main area on its right when it is not there; Dock right is `RightGroup`), default its home.
   */
  dock(ref: ViewRef, into?: string): void {
    this.#moves.dock(ref, into);
  }

  /** A window's views into another group (a window docked whole). */
  merge(fromGroup: string, intoGroup: string): void {
    this.#moves.merge(fromGroup, intoGroup);
  }

  /** Closes a docked group that is not the rail's: its views back into the rail's group (`ShellMoves.closeGroup`). */
  closeGroup(groupId: string): void {
    this.#moves.closeGroup(groupId);
  }

  // ---------------------------------------------------------------------------------------------------------------
  // The main area's region (shell §2.1)

  /**
   * `ref` beside a node of the main area's region (`of`: the app's content, a region group's id, or a view's ref: its
   * group), on `side`, `size` px (default `DefaultGroupSize`, at least `MinPaneSize`). A view opened anew comes in; a
   * placed one moves (from the right column, a window, another pane). Ends Expand and a maximize.
   */
  split(ref: ViewRef, side: StageSide, of = 'content', size?: number): void {
    batch(() => this.#moves.split(ref, side, of, size));
  }

  /**
   * The main area's panes as a grid (shell §2.1, `arrangeGrid`): equal cells over the main area, lined up (a line across
   * moves as one) when the panes fill it. `columns` defaults to the square root of the panes, rounded up.
   */
  arrangeGrid(columns?: number): void {
    this.#sizing.arrangeGrid(columns);
  }

  /** `ref` overlaid on the top of the main area's content (shell §2.1): the app places it (a stage's band slot). */
  toTop(ref: ViewRef): void {
    this.#moves.toTop(ref);
  }

  /** The shell's `top` option: where a `top` view goes. */
  get top(): TopMode {
    return this.#top;
  }

  /** The pane shown alone in the main area (its id: `content` or a view's ref; shell §2.1); undefined: every pane. */
  get maximized(): ReadonlyState<string | undefined> {
    return this.#maximized.asReadonly;
  }

  /** Shows a pane alone, or every pane (`PaneState.maximize`). */
  maximize(pane: string | undefined): void {
    this.#panes.maximize(pane);
  }

  toggleMaximize(pane: string): void {
    this.#panes.toggleMaximize(pane);
  }

  /** The pane of the region a person or an agent last worked in: `content` or a view's ref (shell §2.1). */
  get activePane(): ReadonlyState<string> {
    return this.#activePane.asReadonly;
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

  /** Whether a group has a view that shows (registered, not flagged off, not hidden): a pane that shows. */
  readonly #groupShows = (g: GroupNode): boolean => {
    for (const v of g.views) if (this.shows(v)) return true;
    return false;
  };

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
  splitBelow(ref: ViewRef): void {
    this.#moves.splitBelow(ref);
  }

  /** A docked view into the group above or below its own in its column. */
  moveInColumn(ref: ViewRef, dir: -1 | 1): void {
    this.#moves.moveInColumn(ref, dir);
  }

  /**
   * Fits a docked node to its content (a resize bar's double-click, shell §3.3): a view of it that fits itself
   * (`setFitter`: a band that follows its content) does it; else the node takes `measured`, the size its content needs
   * as the view measured it (`fitSize`), clamped as a resize.
   */
  fit(nodeId: string, measured?: number): void {
    this.#sizing.fit(nodeId, measured);
  }

  /**
   * How a view fits its node to its content (`fit`): true when it did. Returns the removal.
   */
  setFitter(ref: ViewRef, fit: () => boolean): () => void {
    return this.#sizing.setFitter(ref, fit);
  }

  /**
   * A docked node's size: at least `MinGroupSize`, at most what leaves the main area `MinMainSize` (the shell's width
   * known); a pane of the main area's region at least `MinPaneSize`, at most what leaves the content its least size
   * (`clampRegion`, the main area's size known).
   */
  resize(nodeId: string, size: number): void {
    this.#sizing.resize(nodeId, size);
  }

  /** A window's rectangle: at least its views' least size, inside the main area (`fitWindows`). */
  setWindowRect(groupId: string, rect: Rect): void {
    this.#setLayout(setWindowRect(this.#layout.value, groupId, rect));
  }

  raise(groupId: string): void {
    this.#setLayout(raiseWindow(this.#layout.value, groupId));
  }

  /** The views out of view by the person's choice (`close` of a docked single view; `show` brings one back). */
  get hiddenViews(): ReadonlyState<readonly ViewRef[]> {
    return this.#hiddenViews;
  }

  /** Shows or hides the rail (and the docked column with it). */
  toggleRail(shown = !this.#layout.value.rail): void {
    this.#setLayout(setRail(this.#layout.value, shown));
  }

  get railShown(): ReadonlyState<boolean> {
    return this.#railShown;
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Layers

  get card(): ReadonlyState<OpenLayer | undefined> {
    return this.#chrome.card;
  }

  get page(): ReadonlyState<OpenLayer | undefined> {
    return this.#chrome.page;
  }

  get modal(): ReadonlyState<OpenLayer | undefined> {
    return this.#chrome.modal;
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Expand and Fullscreen (shell §3.9)

  /**
   * Expanded: the shell's own chrome steps away (the rail, the docked column, the windows: hidden, paused) and the main
   * area takes the shell, showing what it shows (every pane, or the maximized one); the layers (card, page, modal) still
   * open over it. The shell's presentation, not a pane's: a pane alone is `maximize` (shell §2.1); an app wanting both
   * from one button calls both. What is open, not the layout: not saved. Showing a docked view or a window leaves it.
   */
  get expanded(): ReadonlyState<boolean> {
    return this.#expanded.asReadonly;
  }

  /** Expands (`true`), steps back (`false`), or toggles (no argument). */
  toggleExpanded(on = !this.#expanded.value): void {
    this.#expanded.set(on);
  }

  /** Whether the shell is fullscreen now (the view writes back what the browser did, its own Esc included). */
  get fullscreen(): ReadonlyState<boolean> {
    return this.#chrome.fullscreen;
  }

  /** What was asked of fullscreen (the view does it, then writes the result); undefined: nothing pending. */
  get fullscreenRequest(): ReadonlyState<boolean | undefined> {
    return this.#chrome.fullscreenRequest;
  }

  /** Whether fullscreen can be asked for here, and if not, why (an iframe that forbids it; headless: no screen). */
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

  // ---------------------------------------------------------------------------------------------------------------
  // A view's own state

  /** What an instance is about (`show`'s `subject`). */
  subject(ref: ViewRef): ReadonlyState<unknown> {
    return this.#viewState.subject(ref);
  }

  /** The section a `show` asked for (a new value each time it asks). */
  focus(ref: ViewRef): ReadonlyState<string | undefined> {
    return this.#viewState.focus(ref);
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Size and mode

  /** `auto`'s mode follows this (the shell's own width, px). */
  setWidth(width: number): void {
    this.#sizing.setWidth(width);
  }

  /** The main area's size: windows open and stay inside it (`fitWindows`), the region's panes give way. */
  setArea(width: number, height: number): void {
    this.#sizing.setArea(width, height);
  }

  get area(): ReadonlyState<{ width: number; height: number }> {
    return this.#area.asReadonly;
  }

  /** The shell's own measured width (px; 0 while unmeasured, headless). */
  get width(): ReadonlyState<number> {
    return this.#width.asReadonly;
  }

  get mode(): ReadonlyState<ShellMode> {
    return this.#mode;
  }

  /** The mode asked for (`ShellOptions.mode`, then `setModeOption`): `auto` follows the width. */
  get modeOption(): ReadonlyState<'auto' | ShellMode> {
    return this.#modeOption.asReadonly;
  }

  /**
   * The mode from now on (shell §3.7): `auto` (by the width), `desktop` (docked beside the main area) or `compact` (the
   * bottom sheet), as a person picks it (an app's layout menu: v5's controls display). Not saved: the layout is.
   */
  setModeOption(mode: 'auto' | ShellMode): void {
    this.#modeOption.set(mode);
  }
}
