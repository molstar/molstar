/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The geometry export (the extension's Struct* entry, `export.geometry`), over the real plugin with the extension composed
// as the app composes it: the Export tab's Geometry section (the format, the options), which the plugin without the
// extension replaces by a note of whose it is (`Export › Files`). The exporters are chunks loaded at the first export.

import type { Meta } from '@storybook/web-components-vite';
import { ExtensionEntries } from '../support/extension-entries.js';
import { type ExtensionContext, extensionStory, waitFor } from '../support/extension-story.js';

const meta: Meta = { title: 'Viewer/Extensions/Geometry export', parameters: { layout: 'fullscreen' } };
export default meta;

const entry = ExtensionEntries.geoExport;

/** The Export tab, then the Geometry section unfolded (the person's click on its header). */
const open = async (c: ExtensionContext) => {
  await c.viewer.run('view.export');
  await c.tick();
  const header = await waitFor(() =>
    [...c.host.querySelectorAll<HTMLElement>('button')].find((b) => b.textContent?.trim() === 'Geometry'),
  );
  if (header?.getAttribute('aria-expanded') === 'false') header.click();
  await c.tick();
  header?.scrollIntoView({ block: 'nearest' });
};

/** The section: the formats and the options, Export the scene. */
export const Section = extensionStory({ entry, load: { fixture: '1cbs_full.bcif' }, steps: open }, [
  'check: Export, Geometry open: Format (glTF first: "What the canvas shows, as a 3D file…") and Export; no note that the extension is missing.',
]);

/** Narrow: the sheet. */
export const Narrow = extensionStory(
  { entry, load: { fixture: '1cbs_full.bcif' }, width: '380px', height: '720px', steps: open },
  ['check: at 380 px the section fits; nothing overflows.'],
);
