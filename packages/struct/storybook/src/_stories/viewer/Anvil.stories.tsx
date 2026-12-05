/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// ANVIL's Scene other row "Membrane" (the extension's `_spec`, Viewer part), over the real plugin with both parts lazy as
// the app composes them: 1CBS (a protein of 137 residues, what ANVIL places a membrane around) and the membrane
// computed in the page: nothing is read. A structure of no protein chain of that length (the small molecule) has no row.

import type { Meta } from '@storybook/web-components-vite';
import { ExtensionEntries } from '../support/extension-entries.js';
import { type ExtensionContext, extensionStory, revealOtherRow } from '../support/extension-story.js';

const meta: Meta = { title: 'Viewer/Extensions/ANVIL', parameters: { layout: 'fullscreen' } };
export default meta;

const entry = ExtensionEntries.anvil;
const rowId = 'anvil.row.membrane';

async function toTheRow(ctx: ExtensionContext, pick: boolean) {
  const row = await revealOtherRow(ctx, rowId);
  if (pick) row?.click();
  await ctx.tick();
}

const row = [
  'check: Other, opened: "Membrane" with the layers icon, its line "Loads when opened" until the part loads; nothing is computed until it is shown.',
];

/** The row of a protein structure, the part not yet loaded. */
export const Row = extensionStory({ entry, load: { fixture: '1cbs_full.bcif' }, steps: (c) => toTheRow(c, false) }, [
  ...row,
  'check: the extension is a stub here: the row is its declaration until it is first used.',
]);

/** Picked: the row's body, the part loaded. */
export const Picked = extensionStory({ entry, load: { fixture: '1cbs_full.bcif' }, steps: (c) => toTheRow(c, true) }, [
  ...row,
  'check: the inspector says "Show places the membrane around the protein: computed here with ANVIL, it may take a moment."; no network.',
]);

/** Shown: the membrane placed by the algorithm and drawn around the protein. */
export const Shown = extensionStory(
  {
    entry,
    load: { fixture: '1cbs_full.bcif' },
    steps: async (c) => {
      await toTheRow(c, true);
      await c.plugin.extensions.load('anvil');
      await c.viewer.run('anvil.show', { structure: c.structure() });
      await c.plugin.settle();
      await c.tick();
    },
  },
  [
    ...row,
    'check: the membrane\'s two planes drawn about the protein; the row\'s eye on; the inspector: "Membrane 20 Å thick", Planes, Rims, Dashed rims, Opacity, Fit and Select embedded residues; a "Membrane Orientation" node under Extras.',
  ],
);

/** Narrow: the sheet (the tree shows three rows at a time there, so the membrane is placed by the command). */
export const Narrow = extensionStory(
  {
    entry,
    load: { fixture: '1cbs_full.bcif' },
    width: '380px',
    height: '720px',
    steps: async (c) => {
      await c.viewer.run('view.open', { view: 'scene' });
      await c.plugin.extensions.load('anvil');
      await c.viewer.run('anvil.show', { structure: c.structure() });
      await c.tick();
    },
  },
  ['check: at 380 px the Scene sheet and the canvas fit, the membrane drawn about the protein; nothing overflows.'],
);
