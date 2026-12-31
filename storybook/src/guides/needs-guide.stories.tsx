/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { type Child, defineElements } from '@molstar/ui/dom';
import { UiElement } from '@molstar/ui/elements/ui-element';
import { PackedGuide } from './packed-page.js';
import { HelixPage } from './helix-page.js';
import { NeedsSlides } from './needs-slides.js';

class NeedsGuide extends UiElement<true> {
  static readonly tag = 'needs-slides';
  protected render(): Child {
    return <PackedGuide slides={NeedsSlides} page={HelixPage} />;
  }
}

defineElements([NeedsGuide]);

const meta: Meta = {
  title: 'Build with Mol*/Publishing/Only what the app needs',
  parameters: { layout: 'fullscreen' },
};
export default meta;

/** Named as its title: one entry in the sidebar, no folder. */
export const Guide_: StoryObj = {
  name: 'Only what the app needs',
  render: () => {
    const el = document.createElement(NeedsGuide.tag) as NeedsGuide;
    el.model = true;
    return el;
  },
};
