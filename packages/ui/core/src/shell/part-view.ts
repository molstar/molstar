/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a part draws (shell §2.2): `ShellView` has named places and fills each with what the shell's parts put there, in the
// parts' order. It names no part, so an app's own is drawn as the shell's are, and one not given is not loaded.

import type { EscapeRung } from '../commands/escape.js';
import type { Child } from '../dom/index.js';
import type { ShellModel } from './shell-model.js';
import type { ShellViewProps } from './shell-view.js';
import type { ViewBodies } from './view-bodies.js';

/** What a part draws with. */
export interface PartViewHost {
  readonly shell: ShellModel;
  /** The shell's element. */
  readonly root: HTMLElement;
  /** Its main area, one element in every mode, and the app's content in it. */
  readonly main: HTMLElement;
  readonly content: HTMLElement;
  /** The views' bodies, each kept while it moves: a part that shows a view takes it from here (`KeptFrame`). */
  readonly bodies: ViewBodies;
  /** What the app gave `ShellView`. */
  readonly props: ShellViewProps;
}

/** Made once each time its place is, in the place's scope: what it follows or listens to ends with it. */
export type PartSlot = (host: PartViewHost) => Child;

/** Where a part is drawn; each is optional. */
export interface PartView {
  // In the main area, in every mode
  /** Over the content and its panes, under the app's chrome (`ShellViewProps.over`). */
  readonly content?: PartSlot;
  /** Over the app's chrome (windows), under the folded bottom group's button. */
  readonly main?: PartSlot;
  /** Over all of that, covering it (a maximized pane, a page). */
  readonly cover?: PartSlot;
  /** In its top corner that no docked part covers, over the covers, after Put back (the rail's toggle). */
  readonly corner?: PartSlot;
  // In the desktop layout
  /** In the docked tree's box, over its columns. */
  readonly dock?: PartSlot;
  /** Beside the docked tree, at the shell's end edge. */
  readonly beside?: PartSlot;
  /** In place of the desktop layout while the mode is `compact`: it holds the main area. The first part's that has it;
   * without any the shell stays in its desktop mode at every width. */
  readonly compact?: PartSlot;
  /** Over the whole shell. */
  readonly over?: PartSlot;
  /**
   * What Escape ends of the part's (shell §4), before Expand and a maximized pane; the focus then goes to what shows in
   * the main area.
   */
  escape?(shell: ShellModel): EscapeRung;
}
