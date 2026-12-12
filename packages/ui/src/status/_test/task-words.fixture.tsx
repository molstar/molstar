/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `task-words.browser.ts` builds and loads in Chromium (by hand, `test:browser`): a task's pill in lines of
// several widths, each clipping as a stage's line does. `window.taskWords` measures its parts' boxes in the page.

import '../../styles/base.js';
import { render } from '../../dom/index.js';
import { state } from '../../state.js';
import { adoptStyles } from '../../styles/registry.js';
import { TaskPill } from '../status-line.js';
import type { StatusTask } from '../status-model.js';

const Label = 'Loading the archive of notes';
const Words = '1.2 of 3.4 MB';
const Widths = [480, 200, 180];

const task = state<StatusTask | undefined>({ id: 'download', label: Label, progress: 0.4, detail: Words, abort() {} });

function Page() {
  return (
    <div style="display: flex; flex-direction: column; gap: 16px; padding: 16px;">
      {Widths.map((w) => (
        <div id={`w${w}`} style={`width: ${w}px; overflow: hidden;`}>
          <TaskPill task={task} />
        </div>
      ))}
    </div>
  );
}

adoptStyles(document);
const container = document.createElement('div');
container.className = 'msui-root';
document.body.append(container);
render(() => <Page />, container);

const frame = () => new Promise<number>((done) => requestAnimationFrame(done));

/** The width (px) of `text` in `el`'s font. */
function textWidth(el: HTMLElement, text: string): number {
  const probe = document.createElement('span');
  probe.style.cssText = 'position: absolute; visibility: hidden; white-space: pre;';
  probe.textContent = text;
  el.append(probe);
  const w = probe.getBoundingClientRect().width;
  probe.remove();
  return w;
}

/**
 * A task's parts in the line of width `w`: the label's and its words' boxes, and how far anything in the pill runs past
 * the line (what its clip would cut).
 */
function measure(w: number): {
  labelWidth: number;
  firstWord: number;
  wordsWidth: number;
  wordsWhole: number;
  wordsCut: boolean;
  wordsEllipsis: string;
  past: number;
} {
  const line = document.getElementById(`w${w}`);
  const words = line?.querySelector<HTMLElement>('[data-task] [role="progressbar"]')?.previousElementSibling;
  const label = words?.previousElementSibling as HTMLElement | null | undefined;
  if (!line || !(words instanceof HTMLElement) || !label) throw new Error(`no task pill in the line ${w}`);
  const pill = line.querySelector<HTMLElement>('[data-task]')!;
  return {
    labelWidth: label.getBoundingClientRect().width,
    firstWord: textWidth(label, Label.split(' ')[0]),
    wordsWidth: words.getBoundingClientRect().width,
    wordsWhole: textWidth(words, Words),
    wordsCut: words.scrollWidth - words.clientWidth > 1,
    wordsEllipsis: getComputedStyle(words).textOverflow,
    past:
      Math.max(...[pill, ...pill.querySelectorAll<HTMLElement>('*')].map((e) => e.getBoundingClientRect().right)) -
      line.getBoundingClientRect().right,
  };
}

declare global {
  interface Window {
    taskWords: typeof taskWords;
  }
}

const taskWords = {
  async ready(): Promise<boolean> {
    for (let i = 0; i < 100 && !document.querySelector('[data-task]'); i++) await frame();
    await frame();
    return !!document.querySelector('[data-task]');
  },
  measure,
};
window.taskWords = taskWords;
