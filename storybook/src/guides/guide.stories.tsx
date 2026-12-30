/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A guide in slides: how an app on Mol* is built with an agent, a request at a time. One live app
// (`PocketApp`) stands beside the slides and grows with them (`GuideFrame`).

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { State } from '@molstar/core/reactive';
import { type Child, defineElements, onCleanup } from '@molstar/ui/dom';
import { UiElement } from '@molstar/ui/elements/ui-element';
import { GuideFrame } from './guide-frame.js';
import { LessonFrame, Structure } from './lesson-view.js';
import { type AppState, PocketApp, type StepId } from './pocket-app.js';
import { Slides } from './slides.js';

function Guide(): Child {
  // a slide without the app leaves it as it was
  let asked: AppState = { step: 'carrier', made: 'quiz' };
  const state = new State(asked);
  /** The reader goes to another step of the lesson; back at the slide's own, it is as the slide wants it. */
  const toStep = (step: StepId) => {
    const { made, sequence, look } = asked;
    state.set(step === asked.step ? asked : { step, made, sequence, look });
  };

  const stage = (<div />) as HTMLElement;
  const band = (<div />) as HTMLElement;
  const app = new PocketApp(stage, band, Structure);
  let shown: { unsubscribe(): void } | undefined;
  onCleanup(() => {
    shown?.unsubscribe();
    app.dispose();
  });

  return (
    <GuideFrame
      slides={Slides}
      app={app}
      show={(s) => {
        if (s.app) state.set((asked = s.app));
        shown ??= state.subscribe((x) => void app.show(x));
      }}
      kindOf={(s) =>
        s.code === 'live'
          ? 'The app is live. The code is its own.'
          : s.code
            ? 'The app is live. The address in the code is not there yet.'
            : s.layout === 'side'
              ? 'The app is live.'
              : ''
      }
    >
      <LessonFrame app={app} state={state} toStep={toStep} stage={stage} band={band} />
    </GuideFrame>
  );
}

class GuideSlides extends UiElement<true> {
  static readonly tag = 'guide-slides';
  protected render(): Child {
    return <Guide />;
  }
}

defineElements([GuideSlides]);

const meta: Meta = {
  title: 'Guides/Building an app with Mol* and an agent',
  parameters: { layout: 'fullscreen' },
};
export default meta;

/** Named as its title: one entry in the sidebar, no folder. */
export const Guide_: StoryObj = {
  name: 'Building an app with Mol* and an agent',
  render: () => {
    const el = document.createElement(GuideSlides.tag) as GuideSlides;
    el.model = true;
    return el;
  },
};
