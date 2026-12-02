/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The backgrounds' styles (the extension's Struct* entry), over the real plugin with the extension composed as the app
// composes it: v5's four styles offered as the canvas background's Presets in Settings › Canvas, and one applied. The
// images are read by the engine only when a style that names them is drawn.

import type { Meta } from '@storybook/web-components-vite';
import { ExtensionEntries } from '../support/extension-entries.js';
import { type ExtensionContext, extensionStory } from '../support/extension-story.js';

const meta: Meta = { title: 'Viewer/Extensions/Backgrounds', parameters: { layout: 'fullscreen' } };
export default meta;

const entry = ExtensionEntries.backgrounds;

const toCanvas = async (c: ExtensionContext) => {
  await c.viewer.run('view.open', { view: 'core.tab.settings', section: 'canvas' });
  await c.tick();
};

/** Settings › Canvas › Background: the presets. */
export const Presets = extensionStory({ entry, load: { fixture: '1cbs_full.bcif' }, steps: toCanvas }, [
  'check: Canvas › Background open: Color, Transparent and Presets (reading "Off", Environment "Off"); the Presets menu lists Off, Light Radial Gradient, Normal Cells Image and Purple Nebula Skybox.',
]);

/** A style applied: the Purple Nebula skybox behind the structure. */
export const Skybox = extensionStory(
  {
    entry,
    load: { fixture: '1cbs_full.bcif' },
    steps: async (c) => {
      await toCanvas(c);
      const style = c.plugin.models.canvas?.backgroundStyles.value.find((s) => s.id === 'backgrounds.nebula');
      if (style) await c.viewer.run('canvas.set', { look: { background: { style: style.style } } });
      await c.tick();
    },
  },
  [
    'check: Presets reads "Purple Nebula Skybox" with Environment "Skybox"; the nebula (purple, dark) drawn behind the structure and turning with the camera.',
  ],
);

/** Narrow: the sheet. */
export const Narrow = extensionStory(
  { entry, load: { fixture: '1cbs_full.bcif' }, width: '380px', height: '720px', steps: toCanvas },
  ['check: at 380 px the presets and the params fit; nothing overflows.'],
);
