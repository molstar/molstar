/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// PDBe's Struct* entries (the extension's `_spec`), over the real plugin with the part lazy as the app composes it:
// the structure quality report as a color theme of a PDB entry (1TQN's few atoms: the methionine and the heme), its
// report read from PDBe's API, a stand-in in the asset manager answering in the service's shape (the residue-wise
// outliers; a failure; never): no network. Its commands (the preferred assembly, the domains) are the palette's.

import { QualityThemeName } from '@molstar/pdbe-extension/struct-plugin';
import { hemeCif } from '@molstar/struct-plugin/testing-cifs';
import type { Meta } from '@storybook/web-components-vite';
import { ExtensionEntries } from '../support/extension-entries.js';
import { extensionStory, type ServiceMode, standInService } from '../support/extension-story.js';

const meta: Meta = { title: 'Viewer/Extensions/PDBe', parameters: { layout: 'fullscreen' } };
export default meta;

const entry = ExtensionEntries.pdbe;
const Api = 'https://www.ebi.ac.uk/pdbe/api/';

/** PDBe's residue-wise outliers for 1TQN's methionine (author 23, entity 1, chain A). */
const Outliers = {
  '1tqn': {
    molecules: [
      {
        entity_id: 1,
        chains: [
          {
            struct_asym_id: 'A',
            models: [
              {
                model_id: 1,
                residues: [
                  {
                    author_residue_number: 23,
                    author_insertion_code: '',
                    outlier_types: ['clashes', 'sidechain-outliers'],
                  },
                ],
              },
            ],
          },
        ],
      },
    ],
  },
};

const service = (mode: ServiceMode) =>
  standInService(
    mode,
    (url) => (url.includes('/residuewise_outlier_summary/') ? JSON.stringify(Outliers) : undefined),
    [Api],
  );

const story = (mode: ServiceMode, notes: readonly string[], size?: [string, string]) =>
  extensionStory(
    {
      entry,
      assets: service(mode),
      load: { data: hemeCif().replace(/HEME/g, '1TQN'), format: 'mmcif' },
      ...(size ? { width: size[0], height: size[1] } : {}),
      steps: async (c) => {
        // the theme as a pick of Look's color-by would apply it: the report read for the entry
        await c.viewer.run('representation.color-by', { target: 'all', theme: QualityThemeName });
        await c.tick();
      },
    },
    notes,
  );

/** Colored by the quality report: the residue with outliers marked. */
export const Quality = story('answers', [
  'check: the methionine\'s atoms orange (its clash and side-chain outlier) and the heme and the water green (no outliers); the stage\'s status pill says "Colored by Structure Quality Report"; the ran strip lists representation.color-by.',
]);

/** Reading: PDBe never answers here. */
export const Fetching = story('never', [
  'check: the stage\'s status pill "Color by" with a spinner and a cancel while PDBe is awaited; the structure keeps its element colors.',
]);

/** PDBe failing: the pill names it. */
export const Failed = story('fails', [
  'check: PDBe answered 503, yet the pill still ends "Colored by Structure Quality Report" and the structure keeps its element colors: the failure shows only in the browser console (an extension gap, reported).',
]);

/** Narrow: the sheet. */
export const Narrow = story(
  'answers',
  ['check: at 380 px the canvas and the panel fit; nothing overflows.'],
  ['380px', '720px'],
);
