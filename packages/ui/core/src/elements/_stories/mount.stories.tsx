/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Button } from '../../components/button/button.js';
import { openMenu } from '../../components/context-menu/open-menu.js';
import { TextInput } from '../../components/text-input/text-input.js';
import { state } from '../../state.js';
import type { ThemeName } from '../../styles/theme.js';
import { mountUi } from '../mount.js';

const meta: Meta = { title: 'Foundations/In a page' };
export default meta;

const Colors = {
  light: { bg: '#fdf6e3', fg: '#3b2f1e', accent: '#b5410a' },
  dark: { bg: '#2b2015', fg: '#f0e2c4', accent: '#ffa94d' },
};

function Content() {
  const picked = state('nothing yet');
  return (
    <div style="display: grid; gap: var(--msui-space-3); justify-items: start; padding: var(--msui-space-4);">
      <Button
        aria-haspopup="menu"
        title="What to do with the sample"
        onClick={(e) =>
          openMenu({ below: e.currentTarget as Element }, [
            { id: 'open', label: 'Open', run: () => picked.set('Open') },
            { id: 'remove', label: 'Remove', danger: true, separated: true, run: () => picked.set('Remove') },
          ])
        }
      >
        Sample
      </Button>
      <div class="msui-surface" style="padding: var(--msui-space-3); width: 200px; box-sizing: border-box;">
        <TextInput search aria-label="Find" placeholder="On a surface" />
      </div>
      <span>Picked: {picked}</span>
    </div>
  );
}

/** A page of its own look, and the element in it the UI is put in (`mountUi`), in the page's colors or the theme's. */
function hostPage(theme: ThemeName & keyof typeof Colors, own: boolean): HTMLElement {
  const { bg, fg, accent } = Colors[theme];
  const page = document.createElement('section');
  page.style.cssText = `padding: 16px; background: ${bg}; color: ${fg}; font: 17px Georgia, serif;`;
  const slot = document.createElement('div');
  slot.style.border = `2px solid ${accent}`;
  if (own) slot.style.cssText += `--msui-bg: ${bg}; --msui-fg: ${fg}; --msui-accent: ${accent};`;
  page.append(own ? 'Its colors, as tokens on the element' : "The theme's colors", slot);
  return page;
}

/**
 * `mountUi` in a host's page (styles §9.1), light and dark: at the left with the theme's colors, at the right with the
 * page's as three tokens on the element (§1): its ground, surfaces, controls and menus follow. The page around it is
 * untouched.
 */
export const InAPage: StoryObj = {
  render: () => {
    const all = document.createElement('div');
    all.style.cssText = 'display: grid; grid-template-columns: repeat(2, 300px);';
    for (const theme of ['light', 'dark'] as const)
      for (const own of [false, true]) {
        const page = hostPage(theme, own);
        all.append(page);
        // once Storybook has put it in the page
        requestAnimationFrame(
          () => page.isConnected && mountUi(page.lastElementChild as HTMLElement, Content, { theme }),
        );
      }
    return all;
  },
};
