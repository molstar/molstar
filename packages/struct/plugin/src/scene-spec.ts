/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What says a whole scene in a page (plugin › Loading › A scene in a page): MolViewSpec is one. A page's `mount`
// (`@molstar/struct-viewer/mount`) is made of these. No contract yet: a second document format settles it.

import type { Area } from '@molstar/core/util/areas-in-words';
import type { StructPlugin } from './plugin-types.js';
import type { Place, PlaceComponent } from './selection/place.js';
import type { StructPluginSpec } from './spec.js';

/** Something of a scene that is not as it was said, for the page's code: a sentence, and what to do about it. */
export interface ViewIssue {
  readonly code: string;
  readonly message: string;
  readonly hint?: string;
  /** The scene is shown as said: something to look at, not a problem. */
  readonly isHint?: true;
}

/** What a mount or an update came to: a value, never a rejection. */
export interface ViewResult {
  /** All of it is shown. */
  readonly ok: boolean;
  readonly issues: readonly ViewIssue[];
  /** A later update took its place before it was shown. */
  readonly overtaken?: true;
}

/** Whose reads a document's addresses are (plugin › Loading › A document of an app, Whose reads). */
export type ReadAs = 'url' | 'person' | 'host';

/** What is under the pointer, for a page's own tooltip. */
export interface TooltipEvent {
  /** In the author's numbers; none of a volume, a label or a measurement. */
  readonly at: Place | undefined;
  /** In the file's own names (MolViewSpec's). */
  readonly component: PlaceComponent | undefined;
  /** What Mol* would say, plain text, a line each. */
  readonly label: string;
}

/**
 * The tooltip beside the pointer: Mol*'s own (`true`), none (`false`), or the page's: a text (a line each, the first the
 * title) or an element of its own; nothing given back, no tooltip there.
 */
export type Tooltip = boolean | ((e: TooltipEvent) => string | Element | null | undefined | false);

export interface SceneHost {
  /** The page's plugin, made with what the scene needs; the same one every time. */
  plugin(needs?: Pick<StructPluginSpec, 'features' | 'extensions'>): Promise<StructPlugin>;
  /** Who asks: the page's own code, or an address somebody else may have written. */
  readonly origin: 'host' | 'url';
  /** The picture's width by its height, as it is now. */
  aspect?(): number;
  /** Calls `then` once, as the reader first takes hold of the picture. Returns its end. */
  touched?(then: () => void): () => void;
  /** What the tooltip says; undefined: as the page's mount has it. */
  tooltip?(how: Tooltip | undefined): void;
}

export interface ShowWhen {
  readonly retry?: boolean;
  /** Whose reads this scene's addresses are; none: a file's. */
  readonly readAs?: ReadAs;
  /** The scene shown last, again: an undo or a redo may have taken some of it. */
  readonly restored?: true;
}

export interface Scene<T> {
  /** The whole scene as `values` say it. Values are read in the call; what fails is an issue. */
  show(values: readonly T[], when: ShowWhen): Promise<ViewResult>;
  /** What the page said of a structure of the plugin's scene, for `describe()`: its name, where it was put. */
  about?(ref: string): string | undefined;
  /** What it said of the picture that no node shows, a line each. */
  readonly beside?: readonly string[];
}

export interface SceneSpec<T> {
  readonly id: string;
  /** Its own values, told by their shape without loading its code. */
  is(value: unknown): value is T;
  /** The line to write, for one who passed something else. */
  readonly example: string;
  open(host: SceneHost): Scene<T>;
  /** What a scene is written with, for `describe({ can })`: its parts, its nodes. Its code is loaded when it is asked. */
  areas?(): Promise<readonly Area[]>;
}
