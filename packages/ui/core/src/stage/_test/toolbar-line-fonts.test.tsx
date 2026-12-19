/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The toolbar line's widths in its theme (stage §3.2): its subject's words measured with the tokens of the theme the
// line sits in (`measureText` at the line), so its fit is the theme's.

import { State } from '@molstar/core/reactive';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush, render, Show } from '../../dom/index.js';
import { useMeasureContext } from '../../styles/measure.js';
import { Stage } from '../stage.js';
import { StageModel } from '../stage-model.js';
import { ToolbarLine } from '../toolbar-line.js';
import { stubResizeObserver } from '../../shell/_test/fixture.js';

/** Every measure, its font and text; a width of half the font's size a character. */
let measured: string[] = [];
const ctx = {
  font: '',
  measureText(text: string) {
    measured.push(`${this.font} | ${text}`);
    return { width: text.length * Number.parseFloat(this.font) * 0.5 } as TextMetrics;
  },
};

let restore: () => void = () => {};
let disposers: (() => void)[] = [];
beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false }));
  measured = [];
  restore = useMeasureContext(ctx as unknown as CanvasRenderingContext2D);
});
afterEach(() => {
  for (const d of disposers) d();
  disposers = [];
  restore();
  document.body.innerHTML = '';
});

const microtasks = async () => {
  for (let i = 0; i < 3; i++) await Promise.resolve();
  flush();
};

/**
 * A line in a theme whose body text is 40 px (the page's 14 px), in a stage the theme holds: two tools, a subject and
 * two view items, 600 px free, the view menu by width only. Its subject's words take 560 px in the theme (the view
 * items go to the View menu), 196 px at the page's tokens (all on the line). `on` mounts and unmounts the line.
 */
function themedLine(detached = false) {
  const theme = document.createElement('div');
  theme.setAttribute('data-msui-theme', 'dark');
  theme.style.setProperty('--msui-text-md', '40px');
  if (!detached) document.body.append(theme);
  const model = new StageModel({ empty: false });
  const on = new State(true);
  const label = new State('Selected residues of chain A');
  const line = () => (
    <ToolbarLine
      stage={model}
      width={new State(600)}
      viewMenuBelow={0}
      tools={[
        { id: 'a', icon: 'eye', title: 'A' },
        { id: 'b', icon: 'eye', title: 'B' },
      ]}
      view={[
        { id: 'v1', icon: 'eye', title: 'Look', caption: 'Look' },
        { id: 'v2', icon: 'eye', title: 'Sky', caption: 'Sky' },
      ]}
      subject={{ count: new State(3), label, clear: () => {} }}
    />
  );
  disposers.push(render(() => <Stage model={model} canvas={<div />} toolbar={<Show when={on}>{line}</Show>} />, theme));
  disposers.push(() => model.dispose());
  flush();
  const fit = () => theme.querySelector('[data-msui-toolbar-line]')?.getAttribute('data-fit');
  return { on, label, fit, theme };
}

describe('the toolbar line’s widths in its theme', () => {
  it('drawn into a container the host appends a task later: measured once in the page, its first fit the theme’s', async () => {
    const sizes = stubResizeObserver();
    const { fit, theme } = themedLine(true);
    await microtasks();
    // nothing measured while out of the page
    expect(measured.filter((m) => m.endsWith('| Selected residues of chain A'))).toEqual([]);
    await new Promise((r) => setTimeout(r, 0));
    document.body.append(theme);
    // the line gets a box: its resize
    sizes.resize(theme.querySelector('[data-msui-toolbar-line]')!, { width: 600 });
    expect(fit()).toBe('view-menu');
    expect(measured.filter((m) => m.endsWith('| Selected residues of chain A'))).toEqual([
      '40px sans-serif | Selected residues of chain A',
    ]);
  });

  it('its subject’s words measured at the theme’s tokens: the fit the theme’s', async () => {
    const { fit } = themedLine();
    await microtasks();
    expect(measured).toContain('40px sans-serif | Selected residues of chain A');
    expect(fit()).toBe('view-menu');
  });

  it('a remount’s first fit: its words measured at the theme’s tokens before any fit, never at the page’s', async () => {
    const { on, label, fit } = themedLine();
    await microtasks();
    on.set(false);
    flush();
    // new words, so a measure at the page's tokens is not a kept width
    label.set('Selected atoms of chain B too');
    measured = [];
    on.set(true);
    flush();
    expect(fit()).toBe('view-menu');
    expect(measured.filter((m) => m.endsWith('| Selected atoms of chain B too'))).toEqual([
      '40px sans-serif | Selected atoms of chain B too',
    ]);
    await microtasks();
    expect(fit()).toBe('view-menu');
  });

  it('its first mount’s first fit, as a remount’s', () => {
    const { fit } = themedLine();
    expect(fit()).toBe('view-menu');
    expect(measured.filter((m) => m.endsWith('| Selected residues of chain A'))).toEqual([
      '40px sans-serif | Selected residues of chain A',
    ]);
  });
});
