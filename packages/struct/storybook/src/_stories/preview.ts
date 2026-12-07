/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The preview module of the Struct* stories (storybook/packages.ts): the toolbar's theme on the document root as
// `data-msui-theme`, as the @molstar/ui stories do. Styles come with the stories' roots. Struct*'s glyphs
// registered once, as the plugin registers them (plugin › Commands, Icons): a mock draws before any plugin.
import { registerStructIcons } from '@molstar/struct-plugin/commands/icons';
import type { Decorator } from '@storybook/web-components-vite';

registerStructIcons();

export const decorators: Decorator[] = [
  (story, context) => {
    document.documentElement.dataset.msuiTheme = context.globals.theme ?? 'light';
    return story();
  },
];
