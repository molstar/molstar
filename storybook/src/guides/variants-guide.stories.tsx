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
import { VariantsPage } from './variants-page.js';
import { VariantsSlides } from './variants-slides.js';

class VariantsGuide extends UiElement<true> {
  static readonly tag = 'variants-slides';
  protected render(): Child {
    return <PackedGuide slides={VariantsSlides} page={VariantsPage} />;
  }
}

defineElements([VariantsGuide]);

const meta: Meta = {
  title: 'Build with Mol*/Making an app/An app of your own around a molecule',
  parameters: { layout: 'fullscreen' },
};
export default meta;

/** Named as its title: one entry in the sidebar, no folder. */
export const Guide_: StoryObj = {
  name: 'An app of your own around a molecule',
  render: () => {
    const el = document.createElement(VariantsGuide.tag) as VariantsGuide;
    el.model = true;
    return el;
  },
};
