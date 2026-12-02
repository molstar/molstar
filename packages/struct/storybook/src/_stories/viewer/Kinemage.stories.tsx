/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Kinemage (the extension's Struct* entry), over the real plugin with the part lazy as the app composes it: the format
// listed as a stub, a `.kin` file opened (the repository's `1crn.kin`, crambin's kinemage) loading the part, and the
// kinemage drawn: its dots, vectors and balls. No panel yet (the spec's Viewer part is empty).

import type { Meta } from '@storybook/web-components-vite';
import { ExtensionEntries } from '../support/extension-entries.js';
import { extensionStory } from '../support/extension-story.js';

const meta: Meta = { title: 'Viewer/Extensions/Kinemage', parameters: { layout: 'fullscreen' } };
export default meta;

const entry = ExtensionEntries.kinemage;

/** A kinemage file opened as a person's file. */
export const Opened = extensionStory({ entry, load: { example: '1crn.kin' }, steps: (c) => c.tick() }, [
  'check: the kinemage of crambin drawn as vector lines (white and cyan) with dotted spheres (gold) at three places; the structure line reads "3 items"; the format was a stub until this file.',
]);

/** Narrow: the sheet. */
export const Narrow = extensionStory(
  { entry, load: { example: '1crn.kin' }, width: '380px', height: '720px', steps: (c) => c.tick() },
  ['check: at 380 px the canvas and the panel fit; nothing overflows.'],
);
