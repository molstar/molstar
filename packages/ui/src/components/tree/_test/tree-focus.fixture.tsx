/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `tree-focus.browser.ts` builds and loads in Chromium (by hand, `test:browser`): a shell with a tree in a
// docked view and, in the main area, two plain buttons (the baseline: a key moves the focus from one to the other) and a
// grouped list in a short box (its heads sticky). `window.fixture` measures in the page.

import '../../../styles/base.js';
import { domView, render } from '../../../dom/index.js';
import { ShellModel } from '../../../shell/shell-model.js';
import { ShellView } from '../../../shell/shell-view.js';
import { state } from '../../../state.js';
import { adoptStyles } from '../../../styles/registry.js';
import { GroupedList, type ListGroup } from '../../list/grouped-list.js';
import { Tree } from '../tree.js';

interface Row {
  readonly id: string;
  readonly label: string;
}

/** Every odd row's label is long (cut in a docked panel), every even one short. */
const rows = state<readonly Row[]>(
  Array.from({ length: 200 }, (_, i) => ({
    id: `r${i}`,
    label: i % 2 ? `Item ${i} with a label long enough to be cut short in a docked panel` : `Item ${i}`,
  })),
);

const groups = state<readonly ListGroup<Row>[]>(
  ['First', 'Second', 'Third'].map((label, g) => ({
    key: `g${g}`,
    label,
    rows: Array.from({ length: 12 }, (_, i) => ({ id: `g${g}-${i}`, label: `${label} ${i}` })),
  })),
);

function Main() {
  const other = (e: KeyboardEvent) => {
    if (e.key !== 'ArrowDown' && e.key !== 'ArrowUp') return;
    e.preventDefault();
    const to = (e.currentTarget as HTMLElement).id === 'plain-a' ? 'plain-b' : 'plain-a';
    document.getElementById(to)!.focus();
  };
  return (
    <div style="display: grid; gap: 8px; align-content: start; padding: 16px;">
      <div style="display: flex; gap: 8px;">
        <button type="button" id="plain-a" onKeyDown={other}>
          One
        </button>
        <button type="button" id="plain-b" onKeyDown={other}>
          Two
        </button>
      </div>
      <div id="grouped" style="display: flex; width: 240px; height: 160px;">
        <GroupedList groups={groups} rowKey={(r) => r.id} render={(r) => ({ label: r.label })} aria-label="Groups" />
      </div>
    </div>
  );
}

adoptStyles(document);
const shell = new ShellModel();
shell.registerViews([
  {
    id: 'layers',
    title: 'Layers',
    icon: 'file',
    render: domView(() => (
      <Tree rows={rows} rowKey={(r) => r.id} level={() => 0} aria-label="Layers" render={(r) => ({ label: r.label })} />
    )),
  },
]);
const container = document.createElement('div');
container.className = 'msui-root';
container.style.cssText = 'position: fixed; inset: 0;';
document.body.append(container);
render(() => <ShellView shell={shell} main={() => <Main />} />, container);
shell.show('layers');

const frame = () => new Promise<number>((done) => requestAnimationFrame(done));
/** After the next frame's paint: a task posted from that frame's last animation callback. */
const painted = () =>
  new Promise<number>((done) => {
    const ch = new MessageChannel();
    ch.port1.onmessage = () => done(performance.now());
    ch.port2.postMessage(0);
  });
const treeItem = (id: string) => document.querySelector<HTMLElement>(`[data-tree-key="${id}"] [role="treeitem"]`);

/**
 * A key's focus to the frame drawn (ms): the key sent to `from` at the start of a frame (so every case waits for the
 * same next frame), then the frames until `landed`, then that frame's paint.
 */
async function focusToFrame(from: HTMLElement, key: string, landed: () => boolean): Promise<number> {
  await frame();
  await painted();
  await frame();
  const t0 = performance.now();
  from.dispatchEvent(new KeyboardEvent('keydown', { key, bubbles: true, cancelable: true }));
  for (let i = 0; i < 10; i++) {
    await frame();
    if (landed()) break;
  }
  if (!landed()) throw new Error(`the focus never landed after ${key}`);
  return (await painted()) - t0;
}

const median = (xs: number[]) => {
  const s = [...xs].sort((a, b) => a - b);
  return s.length % 2 ? s[(s.length - 1) / 2] : (s[s.length / 2 - 1] + s[s.length / 2]) / 2;
};

declare global {
  interface Window {
    fixture: typeof fixture;
  }
}

const fixture = {
  async ready(): Promise<boolean> {
    for (let i = 0; i < 100 && !treeItem('r1'); i++) await frame();
    await frame();
    return !!treeItem('r1');
  },
  /** The medians (ms) of `n` key focuses: two plain buttons, and a tree's rows (one short, one cut). */
  async focus(n: number): Promise<{ button: number; tree: number; buttons: number[]; rows: number[] }> {
    const buttons: number[] = [];
    const rowsMs: number[] = [];
    const a = document.getElementById('plain-a')!;
    const b = document.getElementById('plain-b')!;
    // two of each first, not counted: the first focuses lay out what they show for the first time (a row's tip)
    for (let i = 0; i < n + 2; i++) {
      const [from, to] = i % 2 === 0 ? [a, b] : [b, a];
      if (document.activeElement !== from) from.focus();
      const ms = await focusToFrame(from, 'ArrowDown', () => document.activeElement === to);
      if (i >= 2) buttons.push(ms);
    }
    for (let i = 0; i < n + 2; i++) {
      const down = i % 2 === 0;
      const from = treeItem(down ? 'r0' : 'r1')!;
      if (document.activeElement !== from) from.focus();
      const to = down ? 'r1' : 'r0';
      const ms = await focusToFrame(
        from,
        down ? 'ArrowDown' : 'ArrowUp',
        () => document.activeElement === treeItem(to),
      );
      if (i >= 2) rowsMs.push(ms);
    }
    return { button: median(buttons), tree: median(rowsMs), buttons, rows: rowsMs };
  },
  /** Whether a row's label is cut (laid out narrower than its text): an odd row's is, an even one's is not. */
  isCut(id: string): boolean {
    const part = treeItem(id)!.querySelector('[data-tip-part]')!;
    return part.scrollWidth > part.clientWidth + 1;
  },
  /** A row's whole label. */
  label(id: string): string {
    return treeItem(id)!.querySelector('[data-tip-part]')!.textContent ?? '';
  },
  /** The shown tooltip's text, if one shows. */
  tip(): string | undefined {
    const tip = document.querySelector<HTMLElement>('[role="tooltip"]');
    return tip && !tip.hidden && tip.matches(':popover-open') ? (tip.textContent ?? '') : undefined;
  },
  /** The grouped list scrolled to `px`: where its first group's head is against the viewport's top. */
  async scrollGrouped(px: number): Promise<{ scrollTop: number; headTop: number | undefined; viewTop: number }> {
    const list = document.querySelector<HTMLElement>('#grouped [role="tree"]')!;
    let viewport: HTMLElement | null = list.querySelector<HTMLElement>('[aria-level="1"]');
    while (
      viewport &&
      !(viewport.scrollHeight > viewport.clientHeight + 1 && getComputedStyle(viewport).overflowY !== 'visible')
    )
      viewport = viewport.parentElement;
    if (!viewport) throw new Error('no scrolling viewport');
    viewport.scrollTop = px;
    await frame();
    await frame();
    // the first group's head, if it is still in the DOM (a group scrolled past leaves the window)
    const head = [...list.querySelectorAll<HTMLElement>('[aria-level="1"]')].find((h) =>
      h.textContent?.includes('First'),
    );
    return {
      scrollTop: viewport.scrollTop,
      headTop: head?.getBoundingClientRect().top,
      viewTop: viewport.getBoundingClientRect().top,
    };
  },
};
window.fixture = fixture;
