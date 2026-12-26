/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { mount } from '@molstar/parts-extension';
import { lesson, type Step } from './lesson.js';

/** The picture beside the lesson's text: each step says the whole picture, and only what differs is drawn. */
export function start() {
  const view = mount('picture', lesson('dna'), { name: 'The protein p53 on DNA' });
  const steps = [...document.querySelectorAll<HTMLButtonElement>('#steps button')];
  const go = (step: Step) => {
    for (const button of steps) button.setAttribute('aria-pressed', String(button.value === step));
    return view.update(lesson(step));
  };
  for (const button of steps) button.addEventListener('click', () => void go(button.value as Step));
  return { view, go };
}
