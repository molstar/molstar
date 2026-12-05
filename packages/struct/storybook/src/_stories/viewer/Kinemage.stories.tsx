/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Kinemage (the extension's Struct* entry), over the real plugin with both parts lazy as the app composes them: the
// format listed as a stub, a `.kin` file opened (the repository's `1crn.kin`, crambin's kinemage) loading the part, the
// kinemage drawn, and its rail tab "Kinemage" (the package's `_spec`, Viewer part): Next frame, then one tree of the
// kinemage's views, frames, masters and groups.

import type { Meta } from '@storybook/web-components-vite';
import { ExtensionEntries } from '../support/extension-entries.js';
import { type ExtensionContext, extensionStory } from '../support/extension-story.js';

const meta: Meta = { title: 'Viewer/Extensions/Kinemage', parameters: { layout: 'fullscreen' } };
export default meta;

const entry = ExtensionEntries.kinemage;
const load = { example: '1crn.kin' } as const;

async function toThePanel(c: ExtensionContext) {
  await c.tick();
  await c.viewer.run('view.open', { view: 'kinemage' });
  await c.tick();
}

const panel = [
  'check: the rail has a "Kinemage" tab (shapes icon) only since the file loaded; its panel: Next frame, then "1crn.cif 3 groups · 5 masters · 4 views" with Views (4 saved), Frames ("1crn · 1 of 2": 1crn with 3 subgroups, CA trace hidden), Masters ("5 of 5 on") and SG dots, each row with an eye where it shows or hides something, and its "…".',
];

/** A kinemage file opened as a person's file: its panel. */
export const Opened = extensionStory({ entry, load, steps: toThePanel }, [
  'check: the kinemage of crambin drawn as vector lines (white and cyan) with dotted spheres (gold) at three places; the format was a stub until this file.',
  ...panel,
]);

/** Stepped: the next frame, a master off, a view gone to. */
export const Stepped = extensionStory(
  {
    entry,
    load,
    steps: async (c) => {
      await toThePanel(c);
      await c.viewer.run('kinemage.next-frame', {});
      await c.viewer.run('kinemage.set-master', { name: 'sidechain', on: false });
      await c.viewer.run('kinemage.go-to-view', { view: 'Disulfide Cys3-Cys40' });
      await c.tick();
    },
  },
  [
    ...panel,
    'check: Frames reads "CA trace · 2 of 2" (the pink Cα trace drawn, the full model hidden); Masters "4 of 5 on", sidechain\'s eye off and its row dimmed; the camera close on the Cys3–Cys40 disulfide, orthographic.',
  ],
);

/** Narrow: the sheet. */
export const Narrow = extensionStory({ entry, load, width: '380px', height: '720px', steps: toThePanel }, [
  'check: at 380 px the Kinemage panel as the sheet and the canvas fit; nothing overflows.',
]);
