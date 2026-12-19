/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `list-rings.browser.ts` builds and loads in Chromium (by hand, `test:browser`): every list a person moves
// through by the keyboard, side by side, each in a short box: a tree, a grouped list, a virtual list, a listbox of many
// (`OptionList` with its search) and a stepper's steps' list (32 steps, the 20th current). `window.lists` measures in
// the page: where a focused row's ring is drawn against what clips it, and what the stepper's leading icon is.

import '../../../styles/base.js';
import { render } from '../../../dom/index.js';
import { ListSelection } from '../../../selection/list-selection.js';
import { ViewRow } from '../../../shell/view-frame.js';
import { state } from '../../../state.js';
import { adoptStyles } from '../../../styles/registry.js';
import { StepperRow } from '../../playback/playback.js';
import { Stepper } from '../../playback/stepper-model.js';
import { OptionList, type SelectOption } from '../../select/select.js';
import { Tree } from '../../tree/tree.js';
import { VirtualList } from '../../virtual-list/virtual-list.js';
import { GroupedList, type ListGroup } from '../grouped-list.js';

interface Row {
  readonly id: string;
  readonly label: string;
}

const portOf = () => {
  const value = state<ReadonlySet<string>>(new Set());
  return {
    value,
    port: { value, set: (keys: readonly string[]) => value.set(new Set(keys)), clear: () => value.set(new Set()) },
  };
};

const treeRows = state<readonly Row[]>(Array.from({ length: 30 }, (_, i) => ({ id: `t${i}`, label: `Item ${i}` })));
const treeSel = portOf();
const treeSelection = new ListSelection<string>({ port: treeSel.port, rows: () => treeRows.value.map((r) => r.id) });

const groups = state<readonly ListGroup<Row>[]>(
  ['First', 'Second'].map((label, g) => ({
    key: `g${g}`,
    label,
    rows: Array.from({ length: 12 }, (_, i) => ({ id: `g${g}-${i}`, label: `${label} ${i}` })),
  })),
);
const groupedSel = portOf();

const lines = state<readonly string[]>(Array.from({ length: 100 }, (_, i) => `v${i}`));
const lineSel = portOf();
const lineSelection = new ListSelection<string>({ port: lineSel.port, rows: () => lines.value });

const options: SelectOption[] = Array.from({ length: 14 }, (_, i) => [`o${i}`, `Option ${i}`]);
const optionSel = portOf();

const stepper = new Stepper({
  steps: Array.from({ length: 32 }, (_, i) => ({ title: `Scene ${i + 1}` })),
  index: 19,
});

const box = 'display: flex; flex-direction: column; width: 260px; height: 220px; overflow: hidden;';

function Page() {
  return (
    <div style="display: flex; flex-wrap: wrap; gap: 24px; align-items: start; padding: 16px;">
      <div id="tree" style={box}>
        <Tree
          rows={treeRows}
          rowKey={(r) => r.id}
          level={() => 0}
          selection={treeSelection}
          render={(r) => ({ label: r.label })}
          aria-label="Tree"
        />
      </div>
      <div id="grouped" style={box}>
        <GroupedList
          groups={groups}
          rowKey={(r) => r.id}
          selection={groupedSel.port}
          render={(r) => ({ label: r.label })}
          aria-label="Groups"
        />
      </div>
      <div id="vlist" style={box}>
        <VirtualList
          items={lines.asReadonly}
          itemKey={(k) => k}
          selection={lineSelection}
          role="listbox"
          aria-label="Lines"
        >
          {(k) => <ViewRow role="option" tabIndex={-1} label={`Line ${k.slice(1)}`} data-line={k} />}
        </VirtualList>
      </div>
      <div id="options" style={box}>
        <OptionList options={options} selection={optionSel.port} onClose={() => {}} aria-label="Options" />
      </div>
      <div id="steps" style="width: 320px;">
        <StepperRow model={stepper} label="Scenes" />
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

/** Where the focused element's ring is drawn: its outer edge against each box that clips it, in px (≥ 0: inside). */
function ring(): {
  where: string;
  style: string;
  width: number;
  offset: number;
  /** The least room between the ring's outer edge and a clipping box's edge (negative: cut off by that much). */
  room: number;
  /** The row's height and the ring's inner height: a ring inset into a row draws a whole box. */
  height: number;
} {
  const el = document.activeElement as HTMLElement | null;
  if (!el || el === document.body) throw new Error('nothing focused');
  const cs = getComputedStyle(el);
  const width = cs.outlineStyle === 'none' ? 0 : Number.parseFloat(cs.outlineWidth);
  const offset = Number.parseFloat(cs.outlineOffset);
  const r = el.getBoundingClientRect();
  const grow = offset + width;
  const outer = { left: r.left - grow, top: r.top - grow, right: r.right + grow, bottom: r.bottom + grow };
  let room = Number.POSITIVE_INFINITY;
  for (let p = el.parentElement; p; p = p.parentElement) {
    const s = getComputedStyle(p);
    if (s.overflowX === 'visible' && s.overflowY === 'visible' && s.clipPath === 'none' && s.contain === 'none')
      continue;
    const b = p.getBoundingClientRect();
    const clip = {
      left: b.left + p.clientLeft,
      top: b.top + p.clientTop,
      right: b.left + p.clientLeft + p.clientWidth,
      bottom: b.top + p.clientTop + p.clientHeight,
    };
    room = Math.min(
      room,
      outer.left - clip.left,
      outer.top - clip.top,
      clip.right - outer.right,
      clip.bottom - outer.bottom,
    );
  }
  const where = el.closest('[id]')?.id ?? '';
  return { where, style: cs.outlineStyle, width, offset, room, height: r.height };
}

declare global {
  interface Window {
    lists: typeof lists;
  }
}

const lists = {
  frame,
  ring,
  async ready(): Promise<boolean> {
    for (let i = 0; i < 100 && !document.querySelector('#tree [role="treeitem"]'); i++) await frame();
    await frame();
    return !!document.querySelector('#tree [role="treeitem"]');
  },
  /** The focused element's key: a row's text. */
  focused(): string | undefined {
    return document.activeElement?.textContent ?? undefined;
  },
  /** The steps' list's current row against its scrolling rows: px out of view (0: whole in view). */
  currentInView(): { outOfView: number; scrollTop: number } {
    const row = document.querySelector<HTMLElement>('#steps [data-step-row][aria-current]');
    if (!row) throw new Error('no current step row');
    let v: HTMLElement | null = row.parentElement;
    while (v && getComputedStyle(v).overflowY !== 'auto' && getComputedStyle(v).overflowY !== 'scroll')
      v = v.parentElement;
    if (!v) throw new Error('no scrolling rows');
    const a = row.getBoundingClientRect();
    const b = v.getBoundingClientRect();
    return { outOfView: Math.max(0, b.top - a.top, a.bottom - b.bottom), scrollTop: v.scrollTop };
  },
  /** The stepper's leading icon: what it is to a person (a role, a pointer, a hover fill) and to the page. */
  lead(): { role: string | null; hidden: string | null; cursor: string; tag: string; background: string } {
    const lead = document.querySelector<HTMLElement>('#steps [role="group"] > span[aria-hidden="true"]');
    if (!lead) throw new Error('no leading icon');
    const cs = getComputedStyle(lead);
    return {
      role: lead.getAttribute('role'),
      hidden: lead.getAttribute('aria-hidden'),
      cursor: cs.cursor,
      tag: lead.tagName,
      background: cs.backgroundColor,
    };
  },
  leadBox(): { x: number; y: number } {
    const r = document.querySelector<HTMLElement>('#steps [role="group"] > span[aria-hidden="true"]')!;
    const b = r.getBoundingClientRect();
    return { x: b.left + b.width / 2, y: b.top + b.height / 2 };
  },
  stepsOpen(): boolean {
    return !!document.querySelector('#steps ul');
  },
};
window.lists = lists;
