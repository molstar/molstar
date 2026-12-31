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
import { ExhibitPage } from './exhibit-page.js';
import { PublishSlides } from './publish-slides.js';

class PublishGuide extends UiElement<true> {
  static readonly tag = 'publish-slides';
  protected render(): Child {
    return <PackedGuide slides={PublishSlides} page={ExhibitPage} />;
  }
}

defineElements([PublishGuide]);

const meta: Meta = {
  title: 'Build with Mol*/Publishing/Send it, or put it on the web',
  parameters: { layout: 'fullscreen' },
};
export default meta;

/** Named as its title: one entry in the sidebar, no folder. */
export const Guide_: StoryObj = {
  name: 'Send it, or put it on the web',
  render: () => {
    const el = document.createElement(PublishGuide.tag) as PublishGuide;
    el.model = true;
    return el;
  },
};
