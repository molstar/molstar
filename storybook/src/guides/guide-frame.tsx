/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What every guide in slides is in: the slide's words, one live app beside them that is as each slide wants it, notes and
// the address. Arrows or Page Up and Down move; N shows the notes.

import { derive, State } from '@molstar/core/reactive';
import { type Child, onCleanup } from '@molstar/ui/dom';
import { Styles } from './styles.js';

export interface SlideOf<A> {
  readonly id: string;
  /** Where the app is: behind the cover, beside the words, the whole slide, or not there. */
  readonly layout: 'cover' | 'side' | 'app' | 'text';
  readonly title: string;
  readonly body: (app: A) => Child;
  /** What one may want to know besides (N). */
  readonly notes: string;
}

export function GuideFrame<A, S extends SlideOf<A>>(props: {
  slides: readonly S[];
  app: A;
  /** The app as this slide wants it; called for the first one too. */
  show: (slide: S) => void;
  /** What of the slide is live, said in the bar. */
  kindOf: (slide: S) => string;
  /** The app itself. */
  children?: Child;
}): Child {
  const { slides, app } = props;
  const fromHash = slides.findIndex((s) => `#${s.id}` === location.hash);
  const at = new State(Math.max(0, fromHash));
  const notes = new State(false);
  const slide = derive(at, (i) => slides[i]);

  const go = (i: number) => {
    const next = Math.min(slides.length - 1, Math.max(0, i));
    if (next === at.value) return;
    at.set(next);
    props.show(slides[next]);
    history.replaceState(null, '', `#${slides[next].id}`);
  };
  props.show(slides[at.value]);
  const key = (e: KeyboardEvent) => {
    if (e.defaultPrevented || e.metaKey || e.ctrlKey || e.altKey) return;
    const el = e.target instanceof Element ? e.target : undefined;
    if (el?.closest('input, textarea, .pa-band')) return;
    const step = { ArrowRight: 1, PageDown: 1, ArrowLeft: -1, PageUp: -1 }[e.key];
    if (step) go(at.value + step);
    else if (e.key === ' ' && !el?.closest('button, a')) go(at.value + (e.shiftKey ? -1 : 1));
    else if (e.key === 'Home') go(0);
    else if (e.key === 'End') go(slides.length - 1);
    else if (e.key === 'n' || e.key === 'N') notes.set(!notes.value);
    else return;
    e.preventDefault();
  };
  document.addEventListener('keydown', key);
  onCleanup(() => document.removeEventListener('keydown', key));

  return (
    <div class={derive(slide, (s) => `gt gt-${s.layout === 'app' ? 'whole' : s.layout}`)}>
      <style>{Styles}</style>
      <div class="gt-stage">
        {derive(slide, (s) => () => (
          <section class="gt-slide" aria-label={`Slide ${slides.indexOf(s) + 1}`}>
            <h2>{s.title}</h2>
            {s.body(app)}
          </section>
        ))}
        <div class="gt-app" inert={derive(slide, (s) => s.layout === 'text')}>
          {props.children}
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
        <span class="gt-count">{derive(at, (i) => `${i + 1} of ${slides.length}`)}</span>
        <button
          type="button"
          aria-label="Next slide"
          disabled={derive(at, (i) => i === slides.length - 1)}
          onClick={() => go(at.value + 1)}
        >
          →
        </button>
        <span class="gt-kind">{derive(slide, props.kindOf)}</span>
        <button type="button" aria-pressed={derive(notes, String)} onClick={() => notes.set(!notes.value)}>
          Notes
        </button>
      </nav>
    </div>
  );
}
