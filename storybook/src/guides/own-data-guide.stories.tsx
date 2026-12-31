/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { type Child, defineElements } from '@molstar/ui/dom';
import { UiElement } from '@molstar/ui/elements/ui-element';
import { OwnDataView } from './own-data-page.js';
import { OwnDataSlides } from './own-data-slides.js';

class OwnDataGuide extends UiElement<true> {
  static readonly tag = 'own-data-slides';
  protected render(): Child {
    return <OwnDataView slides={OwnDataSlides} />;
  }
}

defineElements([OwnDataGuide]);

const meta: Meta = {
  title: 'Build with Mol*/Making an app/Your own data beside a structure',
  parameters: { layout: 'fullscreen' },
};
export default meta;

/** Named as its title: one entry in the sidebar, no folder. */
export const Guide_: StoryObj = {
  name: 'Your own data beside a structure',
  render: () => {
    const el = document.createElement(OwnDataGuide.tag) as OwnDataGuide;
    el.model = true;
    return el;
  },
};
