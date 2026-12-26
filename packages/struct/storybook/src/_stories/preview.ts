/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The preview module of the Struct* stories (storybook/packages.ts): the toolbar's theme on the document root as
// `data-msui-theme`, as the @molstar/ui stories do. Styles come with the stories' roots. Struct*'s glyphs and label
// words added once, as the plugin adds them (plugin › Commands, Icons, Label words): a mock draws before any plugin.
import { registerStructIcons, addStructLabelWords } from '@molstar/struct-plugin';
import type { Decorator } from '@storybook/web-components-vite';

registerStructIcons();
addStructLabelWords();

export const decorators: Decorator[] = [
  (story, context) => {
    document.documentElement.dataset.msuiTheme = context.globals.theme ?? 'light';
    return story();
  },
];
