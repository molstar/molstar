/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Model Archive's quality part (the extension's `_spec`, Plugin part; the PAE plot is `Viewer/Extensions/PAE`), over the
// real plugin with the part lazy as the app composes it: the AlphaFold DB model of p53 (the repository's
// `AF-P04637-F1-model_v6.bcif`, its pLDDT in the B-factor column) colored by v5's "Quality Assessment (pLDDT)" preset,
// the confidence track in the sequence band, and the "Confident pLDDT" keyword in the selection language.

import { ConfidenceTrackId } from '@molstar/model-archive-extension/struct-plugin';
import type { Meta } from '@storybook/web-components-vite';
import { ExtensionEntries } from '../support/extension-entries.js';
import { type ExtensionContext, extensionStory } from '../support/extension-story.js';

const meta: Meta = { title: 'Viewer/Extensions/Model Archive quality', parameters: { layout: 'fullscreen' } };
export default meta;

const entry = ExtensionEntries.modelArchiveQuality;
const model = { example: 'AF-P04637-F1-model_v6.bcif' };

const colored = async (c: ExtensionContext) => {
  await c.plugin.extensions.load('model-archive');
  await c.viewer.run('structure.apply-preset', {
    preset: 'ext:model-archive-plddt',
    mode: 'replace',
    target: { structures: [c.structure()], select: { all: true } },
  });
  await c.viewer.run('sequence.show', { structure: c.structure() });
  await c.viewer.run('sequence.set-tracks', { tracks: ['ruler', 'letters', ConfidenceTrackId] });
  await c.tick();
};

/** The preset applied: the model in pLDDT's four bands, the confidence track under the letters. */
export const Plddt = extensionStory({ entry, load: model, steps: colored }, [
  'check: the model colored by pLDDT: dark blue (very high), light blue, yellow and orange (very low), the disordered tails orange; the sequence band shows "Confidence" under the letters in the same bands.',
]);

/** Narrow: the sheet. */
export const Narrow = extensionStory({ entry, load: model, width: '380px', height: '720px', steps: colored }, [
  'check: at 380 px the canvas and the band fit; nothing overflows.',
]);
