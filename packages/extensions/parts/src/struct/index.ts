/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/parts-extension`: the parts (`parts-only.ts`) and a page's `mount` of them, composed.

import { ModelArchive } from '@molstar/model-archive-extension/struct-plugin';
import { MolViewSpec, type MvsScene } from '@molstar/struct-plugin/mvs';
import { createMount, type Mount } from '@molstar/struct-viewer/mount';
import type { Part } from './parts-only.js';
import { Parts } from './parts-only.js';

/** Mol*'s query language in code, for a place no text says (`MS` in Mol*'s own code). */
export { MolScriptBuilder } from '@molstar/struct-query-language/language/builder';
export { createMVSBuilder, mvs } from '@molstar/struct-viewer/mount';
export type {
  AtomRow,
  MountOptions,
  PickEvent,
  PickedEvent,
  ResidueRow,
  SceneReads,
  Tooltip,
  TooltipEvent,
  UpdateOptions,
  View,
  ViewIssue,
  ViewResult,
} from '@molstar/struct-viewer/mount';
export * from './parts-only.js';

/** A MolViewSpec document as `mount` takes it here: a text that is no address of one is no scene (`structure('1cbs')`). */
export type MvsDocument = Exclude<MvsScene, string> | `${string}.mvsj` | `${string}.mvsx`;

/**
 * A picture in the page: `mount('app', structure('1cbs', show('cartoon', 'polymer'), show('sticks', 'ligand')))`.
 * A prediction is colored by its confidence.
 */
export const mount: Mount<Part | MvsDocument> = createMount([Parts, MolViewSpec], {
  extensions: [ModelArchive],
});
