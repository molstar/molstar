/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { addons } from 'storybook/manager-api';
import { create } from 'storybook/theming/create';

// The manager's own theme (Storybook's chrome, not the stories': the toolbar's theme is the preview's): the Mol*
// wordmark (public/, the outline of `MolstarWordmark` in the logo's colors) in the variant that reads on the
// system's color scheme.
const dark = typeof matchMedia === 'function' && matchMedia('(prefers-color-scheme: dark)').matches;

addons.setConfig({
  theme: create({
    base: dark ? 'dark' : 'light',
    brandTitle: 'Mol*',
    brandUrl: '.',
    brandImage: dark ? './molstar-logo-dark.svg' : './molstar-logo-light.svg',
    brandTarget: '_self',
  }),
});
