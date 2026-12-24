/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { flush, flushFrame, render } from '../../../dom/index.js';
import { classes } from '../_generated/playback.module.css.js';
import { axeViolations } from '../../../testing/axe.js';
import { applyGeneratedSheet } from '../../../testing/sheet.js';
import {
  Durationless,
  laneCount,
  laneMarks,
  type PositionFormat,
  Timeline,
  type TimelineLane,
  type TimelineMark,
} from '../timeline-model.js';
import { TimelineRow } from '../timeline-row.js';

// A timed row for several clocks (playback §3, timeline rows): marks on the track, the format a state, lanes
// under the row, its parts on the host's columns.

let disposers: (() => void)[] = [];
afterEach(() => {
  for (const d of disposers) d();
  disposers = [];
  document.body.innerHTML = '';
});

function mount(content: () => Node) {
  const container = document.createElement('div');
  document.body.append(container);
  disposers.push(render(content, container));
  return container;
}

/** The page's next frame (the frame lane's tick runs on the host's timer or animation frame). */
const nextFrame = () => new Promise((resolve) => setTimeout(resolve, 40));

const key = (el: Element, k: string) =>
  el.dispatchEvent(new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true }));

const Marks: readonly TimelineMark[] = [
  { at: 0.5, label: 'Bound' },
  { at: 2, label: 'Opened', glyph: 'dot' },
  { at: 3.5, label: 'Released', glyph: 'diamond' },
  { at: 9, label: 'Past the end' },
];

describe('marks', () => {
  it('are buttons over the track after the scrubber, in range only, named by their words and place, tipped by their words', () => {
    const t = new Timeline({ duration: 4 });
    const el = mount(() => <TimelineRow model={t} marks={Marks} />);
    const group = el.querySelector<HTMLElement>('[role=group][aria-label=Marks]')!;
    expect(group).not.toBeNull();
    // after the scrubber, in its track
    expect(group.previousElementSibling?.tagName).toBe('INPUT');
    const buttons = [...group.querySelectorAll<HTMLButtonElement>('button')];
    expect(buttons.map((b) => b.getAttribute('aria-label'))).toEqual([
      'Bound, 0.5 s',
      'Opened, 2.0 s',
      'Released, 3.5 s',
    ]);
    expect(buttons.map((b) => b.dataset.tip)).toEqual(['Bound', 'Opened', 'Released']);
    expect(buttons.map((b) => b.dataset.glyph)).toEqual(['tick', 'dot', 'diamond']);
    expect(buttons.map((b) => b.style.getPropertyValue('--msui-at'))).toEqual(['0.125', '0.5', '0.875']);
    t.dispose();
  });

  it('seek to their time when pressed', () => {
    const t = new Timeline({ duration: 4 });
    const el = mount(() => <TimelineRow model={t} marks={Marks} />);
    el.querySelectorAll<HTMLButtonElement>('[aria-label=Marks] button')[1].click();
    expect(t.time!.value).toBe(2);
    t.dispose();
  });

  it('on a counted row: a frame, said as people count', () => {
    const c = new Timeline({ count: 10 });
    const el = mount(() => <TimelineRow model={c} marks={[{ at: 3, label: 'Contact' }]} />);
    const b = el.querySelector<HTMLButtonElement>('[aria-label=Marks] button')!;
    expect(b.getAttribute('aria-label')).toBe('Contact, 4');
    expect(b.style.getPropertyValue('--msui-at')).toBe(String(3 / 9));
    b.click();
    expect(c.index!.value).toBe(3);
    c.dispose();
  });

  it('are one Tab stop after the scrubber, the arrows between them stopping at the ends, Home and End', () => {
    const t = new Timeline({ duration: 4 });
    const el = mount(() => <TimelineRow model={t} marks={Marks} />);
    const buttons = [...el.querySelectorAll<HTMLButtonElement>('[aria-label=Marks] button')];
    expect(buttons.map((b) => b.tabIndex)).toEqual([0, -1, -1]);
    buttons[0].focus();
    key(buttons[0], 'ArrowRight');
    expect(document.activeElement).toBe(buttons[1]);
    key(buttons[1], 'End');
    expect(document.activeElement).toBe(buttons[2]);
    key(buttons[2], 'ArrowRight');
    expect(document.activeElement).toBe(buttons[2]);
    key(buttons[2], 'Home');
    expect(document.activeElement).toBe(buttons[0]);
    expect(buttons.map((b) => b.tabIndex)).toEqual([0, -1, -1]);
    // a press by the keyboard seeks as a click does (a button)
    key(buttons[0], 'ArrowRight');
    (document.activeElement as HTMLButtonElement).click();
    expect(t.time!.value).toBe(2);
    t.dispose();
  });

  it('follow their state; a focused mark removed gives the focus to the one in its place, the last to the scrubber', async () => {
    const t = new Timeline({ duration: 4 });
    const marks = new State<readonly TimelineMark[]>(Marks.slice(0, 3));
    const el = mount(() => <TimelineRow model={t} marks={marks} />);
    const group = el.querySelector<HTMLElement>('[aria-label=Marks]')!;
    const buttons = () => [...group.querySelectorAll<HTMLButtonElement>('button')];
    buttons()[1].focus();
    marks.set([Marks[0], Marks[2]]);
    flush();
    await Promise.resolve();
    expect(buttons().map((b) => b.dataset.tip)).toEqual(['Bound', 'Released']);
    expect(document.activeElement).toBe(buttons()[1]);
    marks.set([]);
    flush();
    await Promise.resolve();
    expect(buttons()).toHaveLength(0);
    expect(document.activeElement).toBe(el.querySelector('input[type=range]'));
    t.dispose();
  });
});

describe('the format as a state', () => {
  const seconds: PositionFormat = (p, unit) => (unit === 'seconds' ? `${p.toFixed(1)} s` : `#${p}`);
  const steps: PositionFormat = (p, unit) => (unit === 'seconds' ? `step ${Math.round(p * 10)}` : `f${p}`);

  it('is followed by the readout, the scrubber’s value text and the marks’ names', () => {
    const t = new Timeline({ duration: 4 });
    t.seek(2);
    const format = new State<PositionFormat>(seconds);
    const el = mount(() => <TimelineRow model={t} format={format} marks={[{ at: 1, label: 'Bound' }]} />);
    const row = el.querySelector('[data-row]')!;
    const input = el.querySelector('input')!;
    const mark = el.querySelector('[aria-label=Marks] button')!;
    expect(row.textContent).toContain('2.0 s / 4.0 s');
    expect(input.getAttribute('aria-valuetext')).toBe('2.0 s of 4.0 s');
    expect(mark.getAttribute('aria-label')).toBe('Bound, 1.0 s');
    format.set(steps);
    flush();
    expect(row.textContent).toContain('step 20 / step 40');
    expect(input.getAttribute('aria-valuetext')).toBe('step 20 of step 40');
    expect(mark.getAttribute('aria-label')).toBe('Bound, step 10');
    t.dispose();
  });

  it('on a counted and a durationless row too', () => {
    const c = new Timeline({ count: 10 });
    const d = new Durationless();
    const format = new State<PositionFormat>(seconds);
    const a = mount(() => <TimelineRow model={c} format={format} />);
    const b = mount(() => <TimelineRow model={d} format={format} />);
    expect(a.querySelector('[data-row]')!.textContent).toContain('#1 / #10');
    format.set(steps);
    flush();
    expect(a.querySelector('[data-row]')!.textContent).toContain('f1 / f10');
    // a durationless row's time is no position (its labels write it), but it follows the state without a fault
    expect(b.querySelector('[role=progressbar]')).not.toBeNull();
    c.dispose();
    d.dispose();
  });
});

const Lanes: readonly TimelineLane[] = [
  {
    label: 'Chain A',
    lanes: [
      { label: 'Binding', spans: [{ from: 0.5, to: 2, label: 'Bound' }] },
      {
        label: 'Contacts',
        instants: [
          { at: 1, label: 'Contact' },
          { at: 3, label: 'Contact' },
        ],
      },
    ],
  },
  { label: 'Chain B', folded: true, lanes: [{ label: 'Opening', spans: [{ from: 1, to: 4, label: 'Open' }] }] },
  { label: 'Solvent', instants: [{ at: 2.5, label: 'Exchange' }] },
];

describe('lanes', () => {
  it('a folded group’s marks are its lanes’, at every level; its count all the lanes it holds', () => {
    const tree: TimelineLane = { label: 'G', lanes: [Lanes[0], { label: 'L', instants: [{ at: 1, label: 'x' }] }] };
    expect(laneCount(tree)).toBe(4);
    expect(laneMarks(tree, false)).toEqual({ spans: [], instants: [] });
    const m = laneMarks(tree, true);
    expect(m.spans.map((x) => x.label)).toEqual(['Bound']);
    expect(m.instants.map((x) => x.label)).toEqual(['Contact', 'Contact', 'x']);
  });

  it('are a group under the row: a lane each, open groups’ lanes under them, spans and instants named and placed', () => {
    const t = new Timeline({ duration: 4 });
    const el = mount(() => <TimelineRow model={t} lanes={Lanes} />);
    const row = el.querySelector('[data-row]')!;
    const lanes = el.querySelector<HTMLElement>('[role=list][aria-label=Lanes]')!;
    expect(row.nextElementSibling).toBe(lanes);
    const names = [...lanes.querySelectorAll('.msui-playback-laneName')].map((n) => n.textContent);
    expect(names).toEqual(['Chain A', 'Binding', 'Contacts', 'Chain B', 'Solvent']);
    const bound = lanes.querySelector<HTMLElement>('[role=img][aria-label^=Bound]')!;
    expect(bound.getAttribute('aria-label')).toBe('Bound, 0.5 s – 2.0 s');
    expect(bound.dataset.tip).toBe('Bound, 0.5 s – 2.0 s');
    expect(bound.style.getPropertyValue('--msui-from')).toBe('0.125');
    expect(bound.style.getPropertyValue('--msui-to')).toBe('0.5');
    const exchange = lanes.querySelector<HTMLElement>('[role=img][aria-label^=Exchange]')!;
    expect(exchange.getAttribute('aria-label')).toBe('Exchange, 2.5 s');
    expect(exchange.style.getPropertyValue('--msui-at')).toBe('0.625');
    // the folded group: one lane of its lanes' marks, with their count
    const b = [...lanes.querySelectorAll<HTMLElement>('button[data-lane]')].find((x) => x.textContent === 'Chain B')!;
    expect(b.getAttribute('aria-expanded')).toBe('false');
    const bLane = b.parentElement!;
    expect(bLane.querySelector('[role=img][aria-label^=Open]')).not.toBeNull();
    expect(bLane.querySelector('[role=img][aria-label="1 lane"]')?.textContent).toBe('1');
    t.dispose();
  });

  it('show and hide by the row’s Lanes button, after the speed: the host’s state, the focus kept on it', () => {
    const t = new Timeline({ duration: 4, speeds: [1, 2] });
    const shown = new State(true);
    const el = mount(() => <TimelineRow model={t} lanes={Lanes} lanesShown={shown} />);
    const row = el.querySelector('[data-row]')!;
    const toggle = row.querySelector<HTMLButtonElement>('[data-lanes-toggle]')!;
    const stops = [...row.querySelectorAll<HTMLElement>('button, select, [role=combobox]')].map(
      (b) => b.getAttribute('aria-label') ?? b.getAttribute('title'),
    );
    expect(stops.slice(-2)).toEqual(['Speed', 'Lanes']);
    const list = () => el.querySelector<HTMLElement>('[role=list][aria-label=Lanes]');
    expect(toggle.getAttribute('aria-expanded')).toBe('true');
    expect(toggle.getAttribute('aria-controls')).toBe(list()!.id);
    toggle.focus();
    toggle.click();
    flush();
    expect(shown.value).toBe(false);
    expect(list()).toBeNull();
    expect(toggle.getAttribute('aria-expanded')).toBe('false');
    expect(document.activeElement).toBe(toggle);
    shown.set(true);
    flush();
    expect(list()).not.toBeNull();
    t.dispose();
  });

  it('no Lanes button without lanes; its own state when the host gives none', () => {
    const t = new Timeline({ duration: 4 });
    const el = mount(() => (
      <div>
        <TimelineRow model={t} />
        <TimelineRow model={t} lanes={Lanes} />
      </div>
    ));
    const toggles = el.querySelectorAll<HTMLButtonElement>('[data-lanes-toggle]');
    expect(toggles).toHaveLength(1);
    toggles[0].click();
    flush();
    expect(el.querySelector('[role=list][aria-label=Lanes]')).toBeNull();
    t.dispose();
  });

  it('fold and open by their head; the focus stays on the head', () => {
    const t = new Timeline({ duration: 4 });
    const el = mount(() => <TimelineRow model={t} lanes={Lanes} />);
    const heads = () => [...el.querySelectorAll<HTMLButtonElement>('button[data-lane]')];
    const names = () => [...el.querySelectorAll('.msui-playback-laneName')].map((n) => n.textContent);
    const a = heads()[0];
    a.focus();
    a.click();
    flush();
    expect(a.getAttribute('aria-expanded')).toBe('false');
    expect(names()).toEqual(['Chain A', 'Chain B', 'Solvent']);
    expect(a.parentElement!.querySelectorAll('[role=img]')).toHaveLength(4); // a span, two instants, the count
    expect(a.parentElement!.querySelector('[aria-label="2 lanes"]')?.textContent).toBe('2');
    expect(document.activeElement).toBe(a);
    heads()[1].click();
    flush();
    expect(names()).toEqual(['Chain A', 'Chain B', 'Opening', 'Solvent']);
    expect(heads()[1].parentElement!.querySelector('[aria-label$=lane]')).toBeNull();
    t.dispose();
  });

  it('keep a focused head’s focus and its fold when their state changes; a head gone gives the focus to the lanes', async () => {
    const t = new Timeline({ duration: 4 });
    const lanes = new State<readonly TimelineLane[]>(Lanes);
    const el = mount(() => <TimelineRow model={t} lanes={lanes} />);
    const head = (name: string) =>
      [...el.querySelectorAll<HTMLButtonElement>('button[data-lane]')].find((x) => x.textContent === name);
    head('Chain A')!.click();
    flush();
    head('Chain A')!.focus();
    lanes.set([...Lanes, { label: 'Ions', instants: [{ at: 1, label: 'Bound ion' }] }]);
    flush();
    await Promise.resolve();
    expect(document.activeElement).toBe(head('Chain A'));
    expect(head('Chain A')!.getAttribute('aria-expanded')).toBe('false');
    lanes.set(Lanes.slice(1));
    flush();
    await Promise.resolve();
    expect(document.activeElement).toBe(el.querySelector('[role=list][aria-label=Lanes]'));
    t.dispose();
  });

  it('have one playhead at the row’s position; a counted row’s lanes are in frames', () => {
    const c = new Timeline({ count: 11 });
    const el = mount(() => (
      <TimelineRow model={c} lanes={[{ label: 'Steps', spans: [{ from: 0, to: 5, label: 'Warm-up' }] }]} />
    ));
    const head = el.querySelector<HTMLElement>('.msui-playback-playhead')!;
    expect(head.getAttribute('aria-hidden')).toBe('true');
    expect(head.style.getPropertyValue('--msui-at')).toBe('0');
    c.seek(5);
    flush();
    expect(head.style.getPropertyValue('--msui-at')).toBe('0.5');
    expect(el.querySelectorAll('.msui-playback-playhead')).toHaveLength(1);
    expect(el.querySelector('[role=img]')?.getAttribute('aria-label')).toBe('Warm-up, 1 – 6');
    c.dispose();
  });

  it('take the scrubber’s edges, measured; a span’s name shows only whole, fitted in the next frame', async () => {
    let observed: (() => void) | undefined;
    vi.stubGlobal(
      'ResizeObserver',
      class {
        constructor(fn: () => void) {
          observed = fn;
        }
        observe() {}
        disconnect() {}
      },
    );
    const t = new Timeline({ duration: 4 });
    const el = mount(() => (
      <TimelineRow
        model={t}
        lanes={[
          {
            label: 'L',
            spans: [
              { from: 0, to: 1, label: 'Short' },
              { from: 1, to: 4, label: 'Long enough' },
            ],
          },
        ]}
      />
    ));
    const lanes = el.querySelector<HTMLElement>('[role=list][aria-label=Lanes]')!;
    const input = el.querySelector<HTMLElement>('input')!;
    const rect = (left: number, width: number) => ({ left, right: left + width, width }) as DOMRect;
    lanes.getBoundingClientRect = () => rect(10, 300);
    input.getBoundingClientRect = () => rect(130, 160);
    const [short, long] = [...el.querySelectorAll<HTMLElement>('.msui-playback-laneSpanName')];
    Object.defineProperty(short, 'scrollWidth', { value: 30 });
    Object.defineProperty(short, 'clientWidth', { value: 20 });
    Object.defineProperty(long, 'scrollWidth', { value: 60 });
    Object.defineProperty(long, 'clientWidth', { value: 110 });
    observed!();
    expect(lanes.style.getPropertyValue('--msui-lanes-start')).toBe('120px');
    expect(lanes.style.getPropertyValue('--msui-lanes-width')).toBe('160px');
    await nextFrame();
    expect(short.hasAttribute('data-cut')).toBe(true);
    expect(long.hasAttribute('data-cut')).toBe(false);
    t.dispose();
  });

  it('are none on a durationless row (no track); axe clean on a timed one', async () => {
    const d = new Durationless();
    const a = mount(() => <TimelineRow model={d} lanes={Lanes} marks={Marks} />);
    expect(a.querySelector('[role=list][aria-label=Lanes], [aria-label=Marks]')).toBeNull();
    const t = new Timeline({ duration: 4 });
    const b = mount(() => <TimelineRow model={t} label="Simulation" lanes={Lanes} marks={Marks} />);
    expect(await axeViolations(b)).toBe('');
    d.dispose();
    t.dispose();
  });
});

describe('on the host’s columns', () => {
  const cells = (row: Element) =>
    [...row.children].map((c) => [
      (c as HTMLElement).dataset.cell,
      [...c.querySelectorAll('[aria-label], .msui-playback-label, .msui-playback-counter')].map(
        (x) => x.getAttribute('aria-label') ?? x.textContent,
      ),
    ]);

  it('a row’s parts are cells on the named columns; its Tab order is the row’s own', () => {
    const c = new Timeline({ count: 10 });
    const el = mount(() => (
      <TimelineRow
        model={c}
        label="Frames"
        columns="host"
        marks={[{ at: 2, label: 'Contact' }]}
        actions={() => <button type="button" aria-label="Mode" />}
      />
    ));
    const row = el.querySelector<HTMLElement>('[data-row]')!;
    expect(row.dataset.columns).toBe('host');
    expect(cells(row)).toEqual([
      ['names', ['Frames']],
      ['readout', ['1 / 10']],
      ['track', ['Frame', 'Marks', 'Contact, 3']],
      ['controls', ['Previous frame', 'Play', 'Next frame', 'Mode']],
    ]);
    const stops = [...row.querySelectorAll<HTMLElement>('input, button')].map((b) => b.getAttribute('aria-label'));
    expect(stops).toEqual(['Frame', 'Contact, 3', 'Previous frame', 'Play', 'Next frame', 'Mode']);
    c.dispose();
  });

  it('one line on the grid, play at the controls column’s centre between what comes before and after it', () => {
    const css = readFileSync(join(import.meta.dirname, '../playback.module.css'), 'utf8');
    // each cell names its column only: without a row, a sparse placement wraps the track after the readout
    expect(css).toMatch(/\.bar\[data-columns="host"\] \{[^}]*& > \* \{\s*grid-row: 1;/);
    expect(css).toMatch(/\.cell\[data-cell="controls"\] \{\s*display: grid;\s*grid-template-columns: 1fr auto 1fr;/);
    const c = new Timeline({ count: 10 });
    const el = mount(() => <TimelineRow model={c} label="Frames" columns="host" />);
    const controls = el.querySelector('[data-cell=controls]')!;
    expect([...controls.children].map((k) => (k as HTMLElement).className.replace(/msui-[a-z-]+?-/g, ''))).toEqual([
      'controlsBefore',
      expect.stringContaining('button'),
      'controlsAfter',
    ]);
    expect(controls.children[1].hasAttribute('data-play')).toBe(true);
    c.dispose();
  });

  it('`controls: start` lays the controls cell from its start, play not centred: what follows play counts once', () => {
    const remove = applyGeneratedSheet(join(import.meta.dirname, '../_generated/playback.module.css.ts'));
    try {
      const c = new Timeline({ count: 10 });
      const el = mount(() => (
        <div>
          <TimelineRow model={c} label="Frames" columns="host" />
          <TimelineRow
            model={c}
            label="Frames"
            columns="host"
            controls="start"
            actions={() => <button type="button" aria-label="Export" />}
          />
        </div>
      ));
      const [centred, start] = [...el.querySelectorAll<HTMLElement>('[data-cell=controls]')];
      expect(getComputedStyle(centred).gridTemplateColumns).toBe('1fr auto 1fr');
      expect(start.closest<HTMLElement>('[data-row]')!.dataset.controls).toBe('start');
      expect(getComputedStyle(start).gridTemplateColumns).toBe('auto auto auto');
      expect(getComputedStyle(start).justifyContent).toBe('start');
      c.dispose();
    } finally {
      remove();
    }
  });

  it('a durationless row and a row with no clock take them too', () => {
    const d = new Durationless();
    const a = mount(() => <TimelineRow model={d} label="Spin" columns="host" />);
    expect(cells(a.querySelector('[data-row]')!).map(([name]) => name)).toEqual(['names', 'readout', 'controls']);
    const b = mount(() => <TimelineRow model={undefined} label="Spin" columns="host" />);
    const row = b.querySelector<HTMLElement>('[data-row]')!;
    expect(row.dataset.columns).toBe('host');
    expect((row.children[0] as HTMLElement).dataset.cell).toBe('names');
    expect(row.children[1].textContent).toBe('Nothing to play');
    d.dispose();
  });

  it('the lanes are on them too: nothing measured; the names fitted again when the track column changes', async () => {
    const observed: Element[] = [];
    let told: (() => void) | undefined;
    vi.stubGlobal(
      'ResizeObserver',
      class {
        constructor(fn: () => void) {
          told = fn;
        }
        observe(el: Element) {
          observed.push(el);
        }
        disconnect() {}
      },
    );
    const t = new Timeline({ duration: 4 });
    const el = mount(() => (
      <TimelineRow model={t} columns="host" lanes={[{ label: 'L', spans: [{ from: 0, to: 1, label: 'Short' }] }]} />
    ));
    const lanes = el.querySelector<HTMLElement>('[role=list][aria-label=Lanes]')!;
    const input = el.querySelector('input')!;
    expect(lanes.dataset.columns).toBe('host');
    // the lanes' box and the scrubber (its track column): either resizing fits the names again
    expect(observed).toEqual([lanes, input]);
    await nextFrame();
    const name = el.querySelector<HTMLElement>('.msui-playback-laneSpanName')!;
    expect(name.hasAttribute('data-cut')).toBe(false);
    Object.defineProperty(name, 'scrollWidth', { value: 30 });
    Object.defineProperty(name, 'clientWidth', { value: 20 });
    told!();
    await nextFrame();
    expect(name.hasAttribute('data-cut')).toBe(true);
    expect(lanes.style.getPropertyValue('--msui-lanes-start')).toBe('');
    t.dispose();
  });

  it('by default, the row lays out its own parts (no cells)', () => {
    const t = new Timeline({ duration: 4 });
    const el = mount(() => <TimelineRow model={t} lanes={Lanes} />);
    expect(el.querySelector('[data-cell], [data-columns]')).toBeNull();
    t.dispose();
  });
});

describe('the review’s fixes', () => {
  /** A ResizeObserver whose callbacks a test calls (`resize()`), every element it was given. */
  function observers() {
    const fns: (() => void)[] = [];
    vi.stubGlobal(
      'ResizeObserver',
      class {
        constructor(fn: () => void) {
          fns.push(fn);
        }
        observe() {}
        disconnect() {}
      },
    );
    return () => {
      for (const fn of fns) fn();
    };
  }

  it('a focused lane head whose clock goes gives the focus to the row, never the page', async () => {
    const t = new Timeline({ duration: 4 });
    const model = new State<Timeline | undefined>(t);
    const el = mount(() => <TimelineRow model={model} label="Simulation" lanes={Lanes} />);
    const head = el.querySelector<HTMLButtonElement>('button[data-lane]')!;
    head.focus();
    model.set(undefined);
    flush();
    await Promise.resolve();
    const row = el.querySelector<HTMLElement>('[data-row]')!;
    expect(row.textContent).toBe('Nothing to play');
    expect(document.activeElement).toBe(row);
    t.dispose();
  });

  it('a mark within the knob’s reach leaves the pointer’s press to the scrubber (the knob drags)', () => {
    const resize = observers();
    const t = new Timeline({ duration: 4 });
    const el = mount(() => <TimelineRow model={t} marks={Marks.slice(0, 2)} />);
    const input = el.querySelector<HTMLElement>('input')!;
    input.getBoundingClientRect = () => ({ left: 0, right: 210, width: 210 }) as DOMRect;
    resize();
    flush();
    const [bound, opened] = [...el.querySelectorAll<HTMLButtonElement>('[aria-label=Marks] button')];
    // the knob at 0, Bound at 0.125 of 200 px: 25 px away; Opened 100 px away
    expect(bound.hasAttribute('data-under-knob')).toBe(false);
    t.seek(0.35);
    flush();
    // 0.35 s: the knob 7.5 px from Bound: Bound takes no press (the stylesheet's `pointer-events: none`), Opened does
    expect(bound.hasAttribute('data-under-knob')).toBe(true);
    expect(opened.hasAttribute('data-under-knob')).toBe(false);
    expect(bound.classList.contains(classes.mark)).toBe(true);
    const css = readFileSync(join(import.meta.dirname, '../playback.module.css'), 'utf8');
    expect(css).toMatch(/\.mark\[data-under-knob\]\s*\{\s*pointer-events:\s*none/);
    // a press at the knob's place goes to the scrubber: its drag seeks (once a frame)
    (input as HTMLInputElement).value = '0.4';
    input.dispatchEvent(new Event('input', { bubbles: true }));
    flushFrame();
    expect(t.time!.value).toBeCloseTo(0.4);
    // the keyboard still reaches it
    expect(bound.tabIndex).toBe(0);
    t.dispose();
  });

  it('a counted row’s mark and lane items at a fractional frame are at the frame the model seeks', () => {
    const c = new Timeline({ count: 10 });
    const el = mount(() => (
      <TimelineRow
        model={c}
        marks={[{ at: 2.5, label: 'Contact' }]}
        lanes={[{ label: 'L', instants: [{ at: 2.5, label: 'Touch' }] }]}
      />
    ));
    const mark = el.querySelector<HTMLButtonElement>('[aria-label=Marks] button')!;
    expect(mark.getAttribute('aria-label')).toBe('Contact, 4');
    expect(mark.style.getPropertyValue('--msui-at')).toBe(String(3 / 9));
    mark.click();
    expect(c.index!.value).toBe(3);
    const touch = el.querySelector<HTMLElement>('[role=img][aria-label^=Touch]')!;
    expect(touch.getAttribute('aria-label')).toBe('Touch, 4');
    expect(touch.style.getPropertyValue('--msui-at')).toBe(String(3 / 9));
    c.dispose();
  });

  it('lane items wholly out of the track are not there; a span partly in is clamped to it', () => {
    const t = new Timeline({ duration: 4 });
    const el = mount(() => (
      <TimelineRow
        model={t}
        lanes={[
          {
            label: 'L',
            spans: [
              { from: 5, to: 6, label: 'After' },
              { from: 3, to: 6, label: 'Across' },
            ],
            instants: [{ at: -1, label: 'Before' }],
          },
        ]}
      />
    ));
    const item = (name: string) => el.querySelector<HTMLElement>(`[role=img][aria-label^=${name}]`)!;
    expect(item('After').hidden).toBe(true);
    expect(item('Before').hidden).toBe(true);
    expect(item('Across').hidden).toBe(false);
    expect(item('Across').getAttribute('aria-label')).toBe('Across, 3.0 s – 4.0 s');
    expect(item('Across').style.getPropertyValue('--msui-to')).toBe('1');
    t.dispose();
  });

  it('measure reads, then writes: no layout read after its writes', () => {
    const resize = observers();
    const t = new Timeline({ duration: 4 });
    const el = mount(() => (
      <TimelineRow model={t} lanes={[{ label: 'L', spans: [{ from: 0, to: 1, label: 'Short' }] }]} />
    ));
    const lanes = el.querySelector<HTMLElement>('[role=list][aria-label=Lanes]')!;
    const input = el.querySelector<HTMLElement>('input')!;
    const name = el.querySelector<HTMLElement>('.msui-playback-laneSpanName')!;
    const log: string[] = [];
    const rect = (left: number, width: number) => () =>
      (log.push('read'), { left, right: left + width, width }) as DOMRect;
    lanes.getBoundingClientRect = rect(0, 300);
    input.getBoundingClientRect = rect(100, 160);
    Object.defineProperty(name, 'scrollWidth', { get: () => (log.push('read'), 10) });
    Object.defineProperty(name, 'clientWidth', { get: () => (log.push('read'), 10) });
    const set = lanes.style.setProperty.bind(lanes.style);
    lanes.style.setProperty = (k: string, v: string | null) => (log.push('write'), set(k, v));
    resize();
    const firstWrite = log.indexOf('write');
    expect(firstWrite).toBeGreaterThan(0);
    expect(log.slice(firstWrite)).not.toContain('read');
    t.dispose();
  });

  it('a fold and an open before the frame still fit the names (one fit a frame, the lanes’ own)', async () => {
    const t = new Timeline({ duration: 4 });
    vi.spyOn(HTMLElement.prototype, 'scrollWidth', 'get').mockImplementation(function (this: HTMLElement) {
      return this.classList.contains('msui-playback-laneSpanName') ? 50 : 0;
    });
    vi.spyOn(HTMLElement.prototype, 'clientWidth', 'get').mockImplementation(() => 20);
    const el = mount(() => <TimelineRow model={t} lanes={Lanes} />);
    await nextFrame();
    const head = el.querySelector<HTMLButtonElement>('button[data-lane]')!;
    head.click();
    flush();
    head.click();
    flush();
    // the folded lane's track went before the frame its scope asked for; the open track drawn after must be fitted
    const name = el.querySelector<HTMLElement>('.msui-playback-laneSpanName')!;
    expect(name.hasAttribute('data-cut')).toBe(false);
    await nextFrame();
    expect(name.hasAttribute('data-cut')).toBe(true);
    t.dispose();
  });

  it('the heads are one Tab stop, ↑ ↓ between them; every lane says its level', () => {
    const t = new Timeline({ duration: 4 });
    const el = mount(() => <TimelineRow model={t} lanes={Lanes} />);
    const heads = [...el.querySelectorAll<HTMLButtonElement>('button[data-lane]')];
    expect(heads.map((h) => h.tabIndex)).toEqual([0, -1]);
    heads[0].focus();
    key(heads[0], 'ArrowDown');
    expect(document.activeElement).toBe(heads[1]);
    key(heads[1], 'ArrowDown');
    expect(document.activeElement).toBe(heads[1]);
    key(heads[1], 'ArrowUp');
    expect(document.activeElement).toBe(heads[0]);
    const levels = [...el.querySelectorAll('[role=list][aria-label=Lanes] > [role=listitem]')].map((l) => [
      l.querySelector('.msui-playback-laneName')!.textContent,
      l.getAttribute('aria-level'),
    ]);
    expect(levels).toEqual([
      ['Chain A', '1'],
      ['Binding', '2'],
      ['Contacts', '2'],
      ['Chain B', '1'],
      ['Solvent', '1'],
    ]);
    t.dispose();
  });

  it('a "/" in a label cannot share a fold with a path; no lanes draw nothing', () => {
    const t = new Timeline({ duration: 4 });
    const leaf = { label: 'x', instants: [{ at: 1, label: 'x' }] };
    const el = mount(() => (
      <TimelineRow
        model={t}
        lanes={[
          { label: 'a/b', lanes: [leaf] },
          { label: 'a', lanes: [{ label: 'b', lanes: [leaf] }] },
        ]}
      />
    ));
    const head = (name: string) =>
      [...el.querySelectorAll<HTMLButtonElement>('button[data-lane]')].find((b) => b.textContent === name)!;
    head('a/b').click();
    flush();
    expect(head('a/b').getAttribute('aria-expanded')).toBe('false');
    expect(head('b').getAttribute('aria-expanded')).toBe('true');
    const empty = mount(() => <TimelineRow model={t} lanes={[]} />);
    expect(empty.querySelector('[role=list][aria-label=Lanes]')).toBeNull();
    t.dispose();
  });
});
