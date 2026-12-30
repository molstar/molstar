/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the module and the plain script both have.

import { ModelArchive } from '@molstar/model-archive-extension/struct-plugin';
import { type MvsDocument, type Part, Parts } from '@molstar/parts-extension';
// (its own entry: from `/default` every feature would be in the start)
import { Sequence } from '@molstar/struct-plugin/features/sequence';
import { createMount, MolViewSpec, type Mount } from '@molstar/struct-viewer/mount';

export * from '@molstar/parts-extension';
export { createMount, MolViewSpec, Sequence };
export { mountSequence, type SequenceView } from '@molstar/struct-viewer/mount-sequence';
export { files } from '@molstar/struct-plugin/packed-files';
export { PLUGIN_VERSION as version } from '@molstar/engine/version';

/** The parts' `mount`, whose view `mountSequence` can show the sequence of. */
export const mount: Mount<Part | MvsDocument> = createMount([Parts, MolViewSpec], {
  extensions: [ModelArchive],
  features: [Sequence],
});

/**
 * The plugin's features, to add to a mount: `const { Tools, Measurement } = await features()`, then
 * `createMount([Parts, MolViewSpec], { features: [Tools, Measurement] })`. One that needs another says which.
 */
export const features = () => import('@molstar/struct-plugin/default');
