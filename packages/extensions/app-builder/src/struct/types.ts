/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The shapes of `export.app` (the package's `_spec`, From the viewer).

import type { StructFile } from '@molstar/struct-plugin';

declare module '@molstar/struct-plugin/commands/table' {
  interface StructCommandTable {
    /** The scene as a web page of its own: made, not saved. */
    'export.app': { args: AppExportArgs; result: AppPackage };
  }
}

export interface AppExportArgs {
  /** `zip`: a folder with its files; `html`: all of it in one page. */
  readonly format?: 'zip' | 'html';
  /** The page's heading; none: the story's name, else what is loaded. */
  readonly title?: string;
}

/** A file that goes into the package. */
export interface AppItem {
  readonly name: string;
  readonly size: number;
  /** `scene`: the saved scene; `file`: what it reads; `molstar`: what draws it. */
  readonly kind: 'scene' | 'file' | 'molstar';
  /** Where it was read from; none: it was on somebody's disk. */
  readonly address?: string;
  /** From a person's own disk or paste: whoever has the package has it. */
  readonly isOwn?: true;
  /** The address's parameters that look like a key, by name: they are in the package too. */
  readonly keys?: readonly string[];
}

/** What the page will not show, or only with a network. */
export interface AppGap {
  readonly what: string;
  readonly why: string;
}

export interface AppPackage {
  /** The package, not saved yet: whoever asked saves it. */
  readonly file: StructFile;
  readonly title: string;
  /** Snapshots told as a story; none: a page around one scene. */
  readonly steps: number;
  readonly items: readonly AppItem[];
  readonly gaps: readonly AppGap[];
}

export interface AppExportOptions {
  /**
   * The folder with Mol*'s files for a page (`molstar/molstar-view.global.js`, `mvs-story/mvs-story.global.js` and the
   * `….light.global.js` of each), from the page the viewer is in; none: jsDelivr, at this version.
   */
  readonly runtime?: string;
}
