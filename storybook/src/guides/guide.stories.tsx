/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A guide in slides: how an app on Mol* is built with an agent, a request at a time. One live app
// (`PocketApp`) stands beside the slides and grows with them. Arrows or Page Up and Down move; N shows the notes.

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { derive, State } from '@molstar/core/reactive';
import { type Child, defineElements, onCleanup } from '@molstar/ui/dom';
import { UiElement } from '@molstar/ui/elements/ui-element';
import { LessonFrame, Structure } from './lesson-view.js';
import { type AppState, PocketApp, type StepId } from './pocket-app.js';
import { Slides } from './slides.js';
import { Styles } from './styles.js';

function Guide(): Child {
  const fromHash = Slides.findIndex((s) => `#${s.id}` === location.hash);
  const at = new State(Math.max(0, fromHash));
  const notes = new State(false);
  const slide = derive(at, (i) => Slides[i]);
  // a slide without the app leaves it as it was
  let asked: AppState = slide.value.app ?? { step: 'carrier', made: 'quiz' };
  const state = new State(asked);
  /** The reader goes to another step of the lesson; back at the slide's own, it is as the slide wants it. */
  const toStep = (step: StepId) => {
    const { made, sequence, look } = asked;
    state.set(step === asked.step ? asked : { step, made, sequence, look });
  };

  const stage = (<div />) as HTMLElement;
  const band = (<div />) as HTMLElement;
  const app = new PocketApp(stage, band, Structure);

  const go = (i: number) => {
    const next = Math.min(Slides.length - 1, Math.max(0, i));
    if (next === at.value) return;
    at.set(next);
    const s = Slides[next];
    if (s.app) state.set((asked = s.app));
    history.replaceState(null, '', `#${s.id}`);
  };
  const shown = state.subscribe((s) => void app.show(s));
  const key = (e: KeyboardEvent) => {
    if (e.defaultPrevented || e.metaKey || e.ctrlKey || e.altKey) return;
    const el = e.target instanceof Element ? e.target : undefined;
    if (el?.closest('input, textarea, .pa-band')) return;
    const step = { ArrowRight: 1, PageDown: 1, ArrowLeft: -1, PageUp: -1 }[e.key];
    if (step) go(at.value + step);
    else if (e.key === ' ' && !el?.closest('button')) go(at.value + (e.shiftKey ? -1 : 1));
    else if (e.key === 'Home') go(0);
    else if (e.key === 'End') go(Slides.length - 1);
    else if (e.key === 'n' || e.key === 'N') notes.set(!notes.value);
    else return;
    e.preventDefault();
  };
  document.addEventListener('keydown', key);
  onCleanup(() => {
    document.removeEventListener('keydown', key);
    shown.unsubscribe();
    app.dispose();
  });

  return (
    <div class={derive(slide, (s) => `gt gt-${s.layout === 'app' ? 'whole' : s.layout}`)}>
      <style>{Styles}</style>
      <div class="gt-stage">
        {derive(slide, (s) => () => (
          <section class="gt-slide" aria-label={`Slide ${Slides.indexOf(s) + 1}`}>
            <h2>{s.title}</h2>
            {s.body(app)}
          </section>
        ))}
        <div class="gt-app" inert={derive(slide, (s) => s.layout === 'text')}>
          <LessonFrame app={app} state={state} toStep={toStep} stage={stage} band={band} />
        </div>
      </div>
      <div class="gt-notes" hidden={derive(notes, (on) => !on)}>
        <p>{derive(slide, (s) => s.notes)}</p>
      </div>
      <nav class="gt-bar" aria-label="Slides">
        <button
          type="button"
          aria-label="Previous slide"
          disabled={derive(at, (i) => i === 0)}
          onClick={() => go(at.value - 1)}
        >
          ←
        </button>
        <span class="gt-count">{derive(at, (i) => `${i + 1} of ${Slides.length}`)}</span>
        <button
          type="button"
          aria-label="Next slide"
          disabled={derive(at, (i) => i === Slides.length - 1)}
          onClick={() => go(at.value + 1)}
        >
          →
        </button>
        <span class="gt-kind">
          {derive(slide, (s) =>
            s.code === 'live'
              ? 'The app is live. The code is its own.'
              : s.code
                ? 'The app is live. The address in the code is not there yet.'
                : s.layout === 'side'
                  ? 'The app is live.'
                  : '',
          )}
        </span>
        <button type="button" aria-pressed={derive(notes, String)} onClick={() => notes.set(!notes.value)}>
          Notes
        </button>
      </nav>
    </div>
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
