/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, onTestFinished, vi } from 'vitest';
import { CutSlack, cutMiddle } from '../../components/cut-text/cut-middle.js';
import { type Child, flush, render } from '../../dom/index.js';
import { measureText } from '../../styles/measure.js';
import { classes } from '../_generated/selection-bar.module.css.js';
import { SelectionBar } from '../selection-bar.js';
import { SelectionSummary } from '../selection-summary.js';
import * as Stories from '../_stories/selection-bar.stories.js';

// The selection's summary (status §2, SelectionSummary): the selection bar's content with no surface of its own, its
// buttons its host's height; the bar draws it in its frame.

afterEach(() => {
  document.body.innerHTML = '';
});

function mount(child: () => Child) {
  const host = document.createElement('div');
  document.body.append(host);
  const dispose = render(child, host);
  flush();
  return { host, dispose };
}

const css = readFileSync(path.resolve(import.meta.dirname, '../selection-bar.module.css'), 'utf8');
const rule = (sel: string) =>
  [...css.matchAll(new RegExp(`\\n${sel.replace(/[.[\]>]/g, '\\$&')} \\{([^}]*)\\}`, 'g'))].pop()?.[1] ?? '';

describe('SelectionSummary', () => {
  it('the bar’s content with no surface: its words, ✕ and ⋯, one Tab stop, no frame of its own', () => {
    const clear = vi.fn();
    const { host, dispose } = mount(() => (
      <SelectionSummary count={new State(3)} clear={clear} focus={() => {}} onMore={() => {}} />
    ));
    const el = host.querySelector<HTMLElement>('[role="toolbar"]')!;
    expect(el.classList.contains(classes.summary)).toBe(true);
    expect(el.classList.contains(classes.bar)).toBe(false);
    expect(el.textContent).toContain('3 items');
    const buttons = [...el.querySelectorAll<HTMLElement>(':scope > button')];
    expect(buttons.map((b) => b.tabIndex)).toEqual([0, -1, -1]);
    buttons[1].click();
    expect(clear).toHaveBeenCalled();
    // no surface: the frame (background, shadow, a header's height) is the bar's alone
    expect(rule('.summary')).not.toMatch(/background|box-shadow|height:/);
    expect(rule('.bar')).toMatch(/background: var\(--msui-surface-raised\)/);
    dispose();
  });

  it('its buttons take the host’s button height (`--msui-button-height`), a row without one; the bar’s a row', () => {
    expect(rule('.summary')).toMatch(/--msui-summary-button: var\(--msui-button-height, var\(--msui-row\)\)/);
    expect(rule('.summary > .fixed')).toMatch(/--msui-button-height: var\(--msui-summary-button\)/);
    expect(css).toMatch(/\.words,\n\.narrow,\n\.more \{[^}]*height: var\(--msui-summary-button\)/);
    expect(rule('.bar')).toMatch(/--msui-button-height: var\(--msui-row\)/);
  });

  it('at a toolbar’s size (`size: "sm"`): its words, Narrow to and ⋯ in the small type; the bar’s by default', () => {
    const { host, dispose } = mount(() => (
      <div>
        <SelectionSummary count={new State(3)} clear={() => {}} size="sm" />
        <SelectionSummary count={new State(3)} clear={() => {}} />
      </div>
    ));
    const [sm, md] = host.querySelectorAll<HTMLElement>(`.${classes.summary}`);
    expect(sm.dataset.size).toBe('sm');
    expect(md.hasAttribute('data-size')).toBe(false);
    expect(css).toMatch(
      /\.summary\[data-size="sm"\] :is\(\.words, \.narrow, \.more\) \{[^}]*font-size: var\(--msui-text-sm\)/,
    );
    dispose();
  });

  it('a middle cut: its words whole for a reader and the tip, the count and their end drawn', () => {
    const label = new State('1,204 atoms in chain A of model 1 of entry 7xyz');
    const { host, dispose } = mount(() => (
      <SelectionSummary count={new State(1204)} label={label} clear={() => {}} focus={() => {}} cut="middle" />
    ));
    const words = host.querySelector<HTMLElement>('[data-part="focus"]')!;
    const cut = words.querySelector<HTMLElement>(`.${classes.text}`)!;
    expect(cut.textContent).toBe(label.value);
    // a part of the words' tip (their title says what a press does)
    expect(cut.hasAttribute('data-tip-part')).toBe(true);
    expect(words.hasAttribute('data-tip')).toBe(true);
    dispose();
  });

  it('the selection bar draws it in its frame: one element, the summary and the bar', () => {
    const { host, dispose } = mount(() => <SelectionBar count={new State(2)} clear={() => {}} />);
    const bar = host.querySelector<HTMLElement>('[data-selection-bar]')!;
    expect(bar.classList.contains(classes.summary)).toBe(true);
    expect(bar.classList.contains(classes.bar)).toBe(true);
    expect(bar.getAttribute('role')).toBe('toolbar');
    dispose();
  });
});

describe('SelectionSummary hidden', () => {
  it('reads no layout while it is not drawn (a host shows its other form); drawn, it does', async () => {
    let reads = 0;
    const proto = HTMLElement.prototype;
    const before = Object.getOwnPropertyDescriptor(proto, 'scrollWidth');
    Object.defineProperty(proto, 'scrollWidth', {
      configurable: true,
      get() {
        reads++;
        return 0;
      },
    });
    try {
      const label = new State('3 files');
      const host = document.createElement('div');
      host.hidden = true;
      document.body.append(host);
      const dispose = render(() => <SelectionSummary count={new State(3)} label={label} clear={() => {}} />, host);
      flush();
      label.set('4 files');
      flush();
      await Promise.resolve();
      await Promise.resolve();
      expect(reads).toBe(0);
      host.hidden = false;
      label.set('5 files');
      flush();
      await Promise.resolve();
      await Promise.resolve();
      expect(reads).toBeGreaterThan(0);
      dispose();
    } finally {
      if (before) Object.defineProperty(proto, 'scrollWidth', before);
      else delete (proto as { scrollWidth?: number }).scrollWidth;
    }
  });
});

// The Summary story's words at narrow widths (styles §10, A middle cut): a cut is its head and its tail around "…",
// never an end cut without it, and fits its room; the count kept whole while "40,000…" fits.
describe('the Summary story’s middle cut at narrow widths', () => {
  const Label = '40,000 items in the archive of folder B';
  /** The count's length the summary keeps whole ("40,000"). */
  const Count = 6;

  it('every width from none to whole: the words whole, or a head and a tail around one "…" that fit', () => {
    const whole = measureText(Label, 'md');
    for (let w = 0; w <= whole + CutSlack; w++) {
      const cut = cutMiddle(Label, w, 'md', Count);
      if (cut === Label) continue;
      expect(
        [...cut].filter((c) => c === '…'),
        `${w}px: ${cut}`,
      ).toHaveLength(1);
      expect(measureText(cut, 'md'), `${w}px: ${cut}`).toBeLessThanOrEqual(
        Math.max(w - CutSlack, measureText('…', 'md')),
      );
      const [head, tail] = cut.split('…');
      expect(Label.startsWith(head)).toBe(true);
      expect(Label.endsWith(tail)).toBe(true);
      if (w - CutSlack >= measureText('40,000…', 'md')) expect(head.startsWith('40,000')).toBe(true);
    }
    // the cut once reported as "40,000 ite." is "40,000 ite…" with its tail: a narrow width's
    const reported = [...Array(Math.ceil(whole)).keys()].map((w) => cutMiddle(Label, w, 'md', Count));
    expect(reported.filter((c) => c.startsWith('40,000 ite…')).every((c) => c.endsWith('folder B'))).toBe(true);
    expect(reported.some((c) => !c.includes('…') && c !== Label)).toBe(false);
  });

  it('its width control is labelled: its name "Host width" as it moves, its value shown beside it', () => {
    const el = (Stories.Summary as { render: () => HTMLElement }).render();
    document.body.append(el);
    onTestFinished(() => el.remove());
    flush();
    const range = el.querySelector<HTMLInputElement>('input[type="range"]')!;
    const label = range.closest('label')!;
    expect(label.textContent?.trim()).toBe('Host width');
    const output = el.querySelector('output')!;
    expect(label.contains(output)).toBe(false);
    expect(output.textContent).toBe('300 px');
    range.value = '160';
    range.dispatchEvent(new Event('input', { bubbles: true }));
    flush();
    expect(output.textContent).toBe('160 px');
    expect(label.textContent?.trim()).toBe('Host width');
  });
});
