/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ReadonlyState } from '@molstar/core/reactive';
import type { MoveRules, ShellLayout, ViewRef } from './layout.js';
import type { PaneState } from './pane-state.js';
import { paneNodeIn } from './region-sizes.js';
import type { RegionSizing } from './region-sizing.js';
import type { ShellLayers } from './layers.js';
import type { ShellChrome } from './shell-chrome.js';
import type { ShellMoves } from './shell-moves.js';
import { ShellPresentation } from './shell-presentation.js';
import type { ActOptions, PaneInsets, PanePort, PaneStatus } from './shell-types.js';

/** What `ShellRegion` reads of the model (its parts, made after the base; read only once it is built). */
export interface ShellRegionParts {
  panes(): PaneState;
  sizing(): RegionSizing;
  moves(): ShellMoves;
  layout(): ShellLayout;
  layers(): ShellLayers | undefined;
  /** The model's `#act`: who does it decides the rules, the person's one undo step; `locks`: refused while locked. */
  act<T>(options: ActOptions | undefined, fn: (rules: MoveRules) => T, locks?: boolean): T | undefined;
}

/**
 * The main area's panes and the sizes of what is docked (shell §2.1; `PaneState`, `RegionSizing`): a base of
 * `ShellModel`, so it stays one object, its operations over the model's parts.
 */
export class ShellRegion extends ShellPresentation {
  readonly #p: ShellRegionParts;

  constructor(chrome: ShellChrome, parts: ShellRegionParts) {
    super(chrome, () => parts.layers());
    this.#p = parts;
  }

  /** The main area's panes as a grid (shell §2.1): equal cells, `columns` defaulting to the square root of the panes. */
  arrangeGrid(columns?: number, options?: ActOptions): void {
    this.#p.act(options, () => this.#p.sizing().arrangeGrid(columns), true);
  }

  /** The pane shown alone in the main area (its id: `content` or a view's ref; shell §2.1); undefined: every pane. */
  get maximized(): ReadonlyState<string | undefined> {
    return this.#p.panes().maximizedState.asReadonly;
  }

  /** Shows a pane alone, or every pane (`PaneState.maximize`); no undo step (a view under a tab is shown for it). */
  maximize(pane: string | undefined, options?: ActOptions): void {
    this.#p.act({ ...options, under: 'app' }, () => this.#p.panes().maximize(pane));
  }

  toggleMaximize(pane: string, options?: ActOptions): void {
    this.#p.act({ ...options, under: 'app' }, () => this.#p.panes().toggleMaximize(pane));
  }

  /** The pane of the region a person or an agent last worked in: `content` or a view's ref (shell §2.1). */
  get activePane(): ReadonlyState<string> {
    return this.#p.panes().activeState.asReadonly;
  }

  setActivePane(pane: string): void {
    this.#p.panes().setActive(pane);
  }

  /** A pane's status (shell §2.1; `PaneState.status`). */
  paneStatus(pane: string): ReadonlyState<PaneStatus> {
    return this.#p.panes().status(pane);
  }

  /** A pane's port (shell §2.1; `PaneState.port`). */
  panePort(pane: string): PanePort {
    return this.#p.panes().port(pane);
  }

  /** A pane's own title (`PaneState.setTitle`). Returns the undo. */
  setPaneTitle(pane: string, title: string | ReadonlyState<string>): () => void {
    return this.#p.panes().setTitle(pane, title);
  }

  /** A pane's title: its own (`setPaneTitle`), else its view's (the app's content: "Main"). */
  paneTitle(pane: string): ReadonlyState<string> {
    return this.#p.panes().title(pane);
  }

  /** What of a pane's bottom edge the shell's chrome covers (`PaneState.insets`). */
  paneInsets(pane: string): ReadonlyState<PaneInsets> {
    return this.#p.panes().insets(pane);
  }

  /** The widths of the shell's chrome over the main area's bottom corners (`ShellView`'s `over`): the view's input. */
  setOverChrome(chrome: PaneInsets): void {
    this.#p.panes().setOverChrome(chrome);
  }

  /** The pane the pointer is over (`content`, a view's ref), or none: the view's input. */
  setPaneHovered(pane: string | undefined): void {
    this.#p.panes().setHovered(pane);
  }

  /** The pane the focus is in, or none: the view's input. */
  setPaneFocused(pane: string | undefined): void {
    this.#p.panes().setFocused(pane);
  }

  /** The region node a pane is in (`content`, or the group of a view's ref), if it is in the region. */
  paneNode(pane: string): string | undefined {
    return paneNodeIn(this.#p.layout(), pane);
  }

  /** A docked view into a new group under its own (Split below). */
  splitBelow(ref: ViewRef, options?: ActOptions): void {
    this.#p.act(options, (rules) => this.#p.moves().splitBelow(ref, rules));
  }

  /** A docked view into the group above or below its own in its column. */
  moveInColumn(ref: ViewRef, dir: -1 | 1, options?: ActOptions): void {
    this.#p.act(options, (rules) => this.#p.moves().moveInColumn(ref, dir, rules));
  }

  /**
   * Fits a docked node to its content (a splitter's double-click, shell §3.3): a view of it that fits itself (`setFitter`)
   * does it; else the node takes `measured` (`fitSize`), clamped as a resize. Whether either did.
   */
  fit(nodeId: string, measured?: number, options?: ActOptions): boolean {
    return !!this.#p.act(options, () => this.#p.sizing().fit(nodeId, measured), true);
  }

  /** How a view fits its node to its content (`fit`): true when it did. Returns the removal. */
  setFitter(ref: ViewRef, fit: () => boolean): () => void {
    return this.#p.sizing().setFitter(ref, fit);
  }

  /**
   * A docked node's size: at least `MinGroupSize`, at most what leaves the main area `MinMainSize` (the shell's width
   * known); a pane of the main area's region at least `MinPaneSize`, at most what leaves the content its least size
   * (`clampRegion`, the main area's size known).
   */
  resize(nodeId: string, size: number, options?: ActOptions): void {
    this.#p.act(options, () => this.#p.sizing().resize(nodeId, size), true);
  }

  /**
   * A pane's length across its side the person keeps (shell §2.1, A pane as long as its content), px, at least
   * `MinAcrossSize` and at most the side's; `undefined` fits it to its content again. One undo step for the person.
   */
  resizeAcross(groupId: string, px: number | undefined, options?: ActOptions): void {
    this.#p.act(options, () => this.#p.sizing().resizeAcross(groupId, px), true);
  }

  /** `auto`'s mode follows this (the shell's own width, px). */
  setWidth(width: number): void {
    this.#p.sizing().setWidth(width);
  }

  /** The main area's size: windows open and stay inside it (`fitWindows`), the region's panes give way. */
  setArea(width: number, height: number): void {
    this.#p.sizing().setArea(width, height);
  }
}
