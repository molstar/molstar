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
import { TalkPage } from './talk-page.js';
import { TalkSlides } from './talk-slides.js';

class TalkGuide extends UiElement<true> {
  static readonly tag = 'talk-slides';
  protected render(): Child {
    return <PackedGuide slides={TalkSlides} page={TalkPage} />;
  }
}

defineElements([TalkGuide]);

const meta: Meta = {
  title: 'Build with Mol*/Making an app/A presentation with live molecules',
  parameters: { layout: 'fullscreen' },
};
export default meta;

/** Named as its title: one entry in the sidebar, no folder. */
export const Guide_: StoryObj = {
  name: 'A presentation with live molecules',
  render: () => {
    const el = document.createElement(TalkGuide.tag) as TalkGuide;
    el.model = true;
    return el;
  },
};
