/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { type Child, defineElements } from '@molstar/ui/dom';
import { UiElement } from '@molstar/ui/elements/ui-element';
import { AntibodyView } from './antibody-page.js';
import { AntibodySlides } from './antibody-slides.js';

class AntibodyGuide extends UiElement<true> {
  static readonly tag = 'antibody-slides';
  protected render(): Child {
    return <AntibodyView slides={AntibodySlides} />;
  }
}

defineElements([AntibodyGuide]);

const meta: Meta = {
  title: 'Build with Mol*/Making an app/Comparing six antibody formats',
  parameters: { layout: 'fullscreen' },
};
export default meta;

/** Named as its title: one entry in the sidebar, no folder. */
export const Guide_: StoryObj = {
  name: 'Comparing six antibody formats',
  render: () => {
    const el = document.createElement(AntibodyGuide.tag) as AntibodyGuide;
    el.model = true;
    return el;
  },
};
