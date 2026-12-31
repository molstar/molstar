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
import { TourPage } from './tour-page.js';
import { ExportSlides } from './export-slides.js';

class ExportGuide extends UiElement<true> {
  static readonly tag = 'export-slides';
  protected render(): Child {
    return <PackedGuide slides={ExportSlides} page={TourPage} />;
  }
}

defineElements([ExportGuide]);

const meta: Meta = {
  title: 'Build with Mol*/Making an app/From the viewer to an app',
  parameters: { layout: 'fullscreen' },
};
export default meta;

/** Named as its title: one entry in the sidebar, no folder. */
export const Guide_: StoryObj = {
  name: 'From the viewer to an app',
  render: () => {
    const el = document.createElement(ExportGuide.tag) as ExportGuide;
    el.model = true;
    return el;
  },
};
