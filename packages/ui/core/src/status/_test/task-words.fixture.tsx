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
import type { ReadonlyState } from '@molstar/core/reactive';
import { state } from '../../state.js';
import { adoptStyles } from '../../styles/registry.js';
import { installTooltips } from '../../components/tooltip/tooltip.js';
import { StatusPill, TaskPill } from '../status-line.js';
import type { StatusTask } from '../status-model.js';

const Label = 'Loading the archive of notes';
const Words = 'Downloading 1.2 of 3.4 MB';
const Widths = [480, 200, 180];

const task = state<StatusTask | undefined>({ id: 'download', label: Label, progress: 0.4, detail: Words, abort() {} });

// a task with parts and no words of its own (indeterminate): its label and its parts shrink together
const PartsWidth = 300;
const partTasks: Record<string, ReadonlyState<StatusTask | undefined>> = {
  download: state<StatusTask | undefined>({ id: 'download', label: 'Download', progress: 0.4 }),
  parse: state<StatusTask | undefined>({ id: 'parse', label: 'Parse', progress: 0.1 }),
};
const withParts = state<StatusTask | undefined>({ id: 'load', label: Label, abort() {} });
const partIds = state<readonly string[] | undefined>(['download', 'parse']);

function Page() {
  return (
    <div style="display: flex; flex-direction: column; gap: 16px; padding: 16px;">
      {Widths.map((w) => (
        <div id={`w${w}`} style={`width: ${w}px; overflow: hidden;`}>
          <TaskPill task={task} />
        </div>
      ))}
      <div id="parts" style={`width: ${PartsWidth}px; overflow: hidden;`}>
        <TaskPill task={withParts} parts={partIds} part={(id) => partTasks[id]} />
      </div>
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
  labelText: string;
  labelBottom: number;
  wordsTop: number;
  wordsWidth: number;
  wordsWhole: number;
  wordsCut: boolean;
  /** Drawn cut after a whole word (styles §10). */
  wordsDrawnCut: boolean;
  past: number;
} {
  const line = document.getElementById(`w${w}`);
  const words = line?.querySelector<HTMLElement>('[data-task] [role="progressbar"]')?.previousElementSibling;
  const label = words?.parentElement?.previousElementSibling as HTMLElement | null | undefined;
  if (!line || !(words instanceof HTMLElement) || !label) throw new Error(`no task pill in the line ${w}`);
  const pill = line.querySelector<HTMLElement>('[data-task]')!;
  return {
    labelWidth: label.getBoundingClientRect().width,
    firstWord: textWidth(label, Label.split(' ')[0]),
    labelText: label.innerText,
    labelBottom: label.getBoundingClientRect().bottom,
    wordsTop: words.getBoundingClientRect().top,
    wordsWidth: words.getBoundingClientRect().width,
    wordsWhole: textWidth(words, Words),
    wordsCut: words.scrollWidth - words.clientWidth > 1,
    wordsDrawnCut: getComputedStyle(words, '::after').display === 'block',
    past:
      Math.max(
        ...[pill, ...pill.querySelectorAll<HTMLElement>(':not([data-words] > *)')].map(
          (e) => e.getBoundingClientRect().right,
        ),
      ) - line.getBoundingClientRect().right,
  };
}

/** The width (px) `el` takes unshrunk: a copy of it laid out alone, as wide as its content. */
function wholeWidth(el: HTMLElement): number {
  const copy = el.cloneNode(true) as HTMLElement;
  copy.style.cssText = 'position: absolute; visibility: hidden; width: max-content;';
  el.parentElement!.append(copy);
  const w = copy.getBoundingClientRect().width;
  copy.remove();
  return w;
}

/**
 * The pill with parts in its narrow line: its label's box and its minimum (8ch), its parts' box and their whole width.
 */
function measureParts(): { labelWidth: number; labelMin: number; partsWidth: number; partsWhole: number } {
  const line = document.getElementById('parts');
  const pill = line?.querySelector<HTMLElement>('[data-task]');
  const parts = pill?.querySelector<HTMLElement>('[role="progressbar"]')?.previousElementSibling;
  const label = parts?.parentElement?.previousElementSibling;
  if (!(parts instanceof HTMLElement) || !(label instanceof HTMLElement)) throw new Error('no task pill with parts');
  return {
    labelWidth: label.getBoundingClientRect().width,
    labelMin: textWidth(label, '00000000'),
    partsWidth: parts.getBoundingClientRect().width,
    partsWhole: wholeWidth(parts),
  };
}

declare global {
  interface Window {
    taskWords: typeof taskWords;
  }
}

const messages = document.createElement('div');
messages.className = 'msui-root';
messages.style.cssText = 'position: fixed; inset: 0; padding: 8px; background: #fff;';
let drop = () => {};

const taskWords = {
  /** A message of `text` in a line `width` px wide, which a press opens whole; whether it is cut. */
  async message(text: string, width: number): Promise<boolean> {
    drop();
    document.body.append(messages);
    const off = render(
      () => (
        <div style={`width: ${width}px;`}>
          <StatusPill icon={null} text={text} onClick={() => {}} />
        </div>
      ),
      messages,
    );
    drop = () => {
      off();
      messages.remove();
    };
    for (const a of messages.getAnimations({ subtree: true }))
      if (!a.timeline || a.timeline === document.timeline) a.finish();
    await frame();
    await frame();
    const words = messages.querySelector('[data-tip-part]')!;
    return words.scrollHeight > words.clientHeight + 1;
  },
  /** The same with nothing to press: its tips are on; whether the keyboard stops at it. */
  async plain(text: string, width: number): Promise<boolean> {
    drop();
    document.body.append(messages);
    const off = render(() => {
      installTooltips(messages);
      return (
        <div style={`width: ${width}px;`}>
          <StatusPill icon={null} text={text} />
        </div>
      );
    }, messages);
    drop = () => {
      off();
      messages.remove();
    };
    await frame();
    await frame();
    return !!messages.querySelector('[tabindex="0"]');
  },
  isAt: (): boolean => messages.contains(document.activeElement),
  /** The tip shown now. */
  tip: (): string => messages.querySelector('[role="tooltip"]:not([hidden])')?.textContent ?? '',
  /** A finger held on the words for as long as shows a cut text. */
  async holdFinger(): Promise<void> {
    const at = messages.querySelector('[data-tip-part]')!;
    const r = at.getBoundingClientRect();
    const init = {
      bubbles: true,
      pointerType: 'touch',
      pointerId: 7,
      isPrimary: true,
      clientX: r.x + 9,
      clientY: r.y + 5,
    };
    at.dispatchEvent(new PointerEvent('pointerdown', { ...init, button: 0, buttons: 1 }));
    await new Promise((done) => setTimeout(done, 800));
    at.dispatchEvent(new PointerEvent('pointerup', init));
  },
  async ready(): Promise<boolean> {
    for (let i = 0; i < 100 && !document.querySelector('[data-task]'); i++) await frame();
    await frame();
    return !!document.querySelector('[data-task]');
  },
  measure,
  measureParts,
};
window.taskWords = taskWords;
