/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/command-language-extension/mount` (_spec §12): the scripts (`scripts.ts`) and a page's `mount` of them,
// composed.

import { MolViewSpec, type MvsScene } from '@molstar/struct-plugin/mvs';
import { createMount, type Mount } from '@molstar/struct-viewer/mount';
import { type Script, Scripts } from './scripts.js';

export { createMVSBuilder, mvs } from '@molstar/struct-viewer/mount';
export type {
  MountOptions,
  PickEvent,
  PickedEvent,
  SceneReads,
  UpdateOptions,
  View,
  ViewIssue,
  ViewResult,
} from '@molstar/struct-viewer/mount';
export * from './scripts.js';

/** A MolViewSpec document as `mount` takes it here: a text that is no address of one is no scene (`'fetch 1cbs'`). */
export type MvsDocument = Exclude<MvsScene, string> | `${string}.mvsj` | `${string}.mvsx`;

/** A picture in the page: `mount('app', pymol('fetch 1cbs; as cartoon; color red, resn REA'))`. */
export const mount = createMount([Scripts, MolViewSpec]) as unknown as Mount<Script | MvsDocument>;
