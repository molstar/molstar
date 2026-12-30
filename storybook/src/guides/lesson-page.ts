/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The app of the guide "A lesson about vitamin A, one request at a time", as its slides use it.

import lesson from 'virtual:packed-app/vitamin-a-lesson';
import type { PageOf } from './packed-page.js';

const Steps = ['carrier', 'pocket', 'water', 'chain', 'question'] as const;
type Step = (typeof Steps)[number];

export interface LessonState {
  readonly step: Step;
  /** The last step there is so far; all without it. */
  readonly made?: Step;
  /** The question's answer, by its residue. */
  readonly answer?: 111 | 132 | 134;
  readonly isDark?: boolean;
  /** On the cover: the picture, with nothing else of the page. */
  readonly bare?: boolean;
}

/** What is not made yet: the steps after the last one, and the way there. */
const notMade = Steps.map(
  (step, i) => `
html[data-made='${step}'] #steps button:nth-child(n + ${i + 2}) { display: none; }
html[data-made='${step}']:has(#steps button:nth-child(${i + 1})[aria-current]) #next { display: none; }`,
).join('');

type Triple = readonly [number, number, number];
type Camera = { readonly position: Triple; readonly target: Triple };
type Mounted = Element & {
  molstar?: {
    app?: { plugin: Promise<{ commands: { run(id: string, args: object): Promise<unknown> } } | undefined> };
  };
};
/** Closer than the reset, whose sphere has room to spare around this protein. */
const Closer = 0.78;
function frameAgain(page: Document) {
  // (once the slide has given the window its size)
  setTimeout(async () => {
    const commands = (await page.querySelector<Mounted>('#picture')?.molstar?.app?.plugin)?.commands;
    if (!commands || !page.querySelector('[data-step="carrier"][aria-current]')) return;
    await commands.run('camera.reset', { durationMs: 0 });
    const seen = (await commands.run('camera.snapshot', {})) as { readonly ok: boolean; readonly value: Camera };
    if (!seen.ok) return;
    const { position, target } = seen.value;
    const nearer = target.map((t, i) => t + (position[i] - t) * Closer);
    await commands.run('camera.set', { camera: { position: nearer }, durationMs: 0 });
  }, 100);
}

/** `examples/vitamin-a-lesson`. */
export const LessonPage: PageOf<LessonState> = {
  title: 'How a protein holds on to vitamin A',
  address: lesson.modules.address,
  first: { step: 'carrier' },
  css: `${notMade}
html[data-made='carrier'] #steps { visibility: hidden; }
html[data-bare] :is(header, .lesson, #back) { display: none; }
html[data-bare] main { display: block; } html[data-bare] .stage { height: 100vh; }`,
  isFilled: (page) => !!page.querySelector('#steps button'),
  apply(page, { step, made = 'question', answer, isDark = false, bare }) {
    const root = page.documentElement;
    root.dataset.made = made;
    root.toggleAttribute('data-bare', !!bare);
    const press = (query: string) => page.querySelector<HTMLElement>(query)?.click();
    if (root.classList.contains('dark') !== isDark) press('#room');
    // (an answer that was given is gone when its step is shown again)
    if (!page.querySelector(`[data-step="${step}"][aria-current]`) || page.querySelector('.answer'))
      press(`[data-step="${step}"]`);
    // (the whole protein is framed for the window as it is now, which is another on the next slide)
    else if (step === 'carrier') frameAgain(page);
    if (answer) press(`[data-answer][data-residue="${answer}"]`);
  },
};
