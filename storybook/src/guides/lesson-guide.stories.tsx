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
import { LessonPage } from './lesson-page.js';
import { LessonSlides } from './lesson-slides.js';

class LessonGuide extends UiElement<true> {
  static readonly tag = 'lesson-slides';
  protected render(): Child {
    return <PackedGuide slides={LessonSlides} page={LessonPage} />;
  }
}

defineElements([LessonGuide]);

const meta: Meta = {
  title: 'Build with Mol*/Making an app/A lesson about vitamin A, one request at a time',
  parameters: { layout: 'fullscreen' },
};
export default meta;

/** Named as its title: one entry in the sidebar, no folder. */
export const Guide_: StoryObj = {
  name: 'A lesson about vitamin A, one request at a time',
  render: () => {
    const el = document.createElement(LessonGuide.tag) as LessonGuide;
    el.model = true;
    return el;
  },
};
