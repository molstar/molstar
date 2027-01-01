/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { type Child, defineElements } from '@molstar/ui/dom';
import { UiElement } from '@molstar/ui/elements/ui-element';
import { ViewerGuideView } from './viewer-page.js';
import { ViewerSlides } from './viewer-slides.js';

class ViewerGuide extends UiElement<true> {
  static readonly tag = 'viewer-slides';
  protected render(): Child {
    return <ViewerGuideView slides={ViewerSlides} />;
  }
}

defineElements([ViewerGuide]);

const meta: Meta = {
  title: 'Build with Mol*/The standard viewer',
  parameters: { layout: 'fullscreen' },
};
export default meta;

/** Named as its title: one entry in the sidebar, no folder. */
export const Guide_: StoryObj = {
  name: 'The standard viewer',
  render: () => {
    const el = document.createElement(ViewerGuide.tag) as ViewerGuide;
    el.model = true;
    return el;
  },
};
