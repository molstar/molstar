/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Debug helpers' Settings section (the extension's `_spec`, Viewer part), over the real plugin with both parts lazy as the
// app composes them: the section folded in Settings, its form (what the helpers draw), and a helper on over 1CBS. The
// helpers' chunk loads when the section is first shown.

import type { Meta } from '@storybook/web-components-vite';
import { ExtensionEntries } from '../support/extension-entries.js';
import { type ExtensionContext, extensionStory, waitFor } from '../support/extension-story.js';

const meta: Meta = { title: 'Viewer/Extensions/Debug helpers', parameters: { layout: 'fullscreen' } };
export default meta;

const entry = ExtensionEntries.debugHelpers;

/** Settings opened, the section found by its title (a click opens it). */
async function toSection(ctx: ExtensionContext, unfold: boolean) {
  await ctx.viewer.run('view.open', { view: 'core.tab.settings' });
  await ctx.tick();
  const section = await waitFor(() =>
    [...ctx.host.querySelectorAll<HTMLElement>('button')].find((b) => b.textContent?.trim() === 'Debug helpers'),
  );
  if (unfold && section?.getAttribute('aria-expanded') === 'false') section.click();
  await ctx.tick();
  section?.scrollIntoView({ block: 'nearest' });
}

const common = [
  'check: Settings, after Behaviors: "Debug helpers" is a section of the preferences, a form in its body.',
];

/** Folded: the section among the others. */
export const Folded = extensionStory(
  { entry, load: { fixture: '1cbs_full.bcif' }, steps: (c) => toSection(c, false) },
  [...common, 'check: folded, with nothing drawn; the helpers are not loaded until it is opened.'],
);

/** Open: the form of the helpers. */
export const Open = extensionStory({ entry, load: { fixture: '1cbs_full.bcif' }, steps: (c) => toSection(c, true) }, [
  ...common,
  'check: the form lists the eight helpers (scene, visible scene, object and instance bounding spheres, clip objects, mesh normals, image edges, direct volume edges), each off.',
]);

/** Two helpers on: the scene's and the objects' bounding spheres drawn. */
export const SpheresOn = extensionStory(
  {
    entry,
    load: { fixture: '1cbs_full.bcif' },
    steps: async (c) => {
      await toSection(c, true);
      await c.viewer.run('debug-helpers.set', { sceneBoundingSpheres: true, objectBoundingSpheres: true });
      await c.tick();
    },
  },
  [
    ...common,
    "check: the scene's bounding sphere and each object's drawn as wire spheres over the structure; their switches on in the form.",
  ],
);

/** Narrow: the sheet. */
export const Narrow = extensionStory(
  { entry, load: { fixture: '1cbs_full.bcif' }, width: '380px', height: '720px', steps: (c) => toSection(c, true) },
  [...common, 'check: at 380 px the form fits; nothing overflows.'],
);
