/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { axeViolations } from '../../../testing/axe.js';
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
    const lanes = el.querySelector<HTMLElement>('[role=group][aria-label=Lanes]')!;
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
    const b = [...lanes.querySelectorAll<HTMLElement>('button[aria-expanded]')].find(
      (x) => x.textContent === 'Chain B',
    )!;
    expect(b.getAttribute('aria-expanded')).toBe('false');
    const bLane = b.parentElement!;
    expect(bLane.querySelector('[role=img][aria-label^=Open]')).not.toBeNull();
    expect(bLane.querySelector('[role=img][aria-label="1 lane"]')?.textContent).toBe('1');
    t.dispose();
  });

  it('fold and open by their head; the focus stays on the head', () => {
    const t = new Timeline({ duration: 4 });
    const el = mount(() => <TimelineRow model={t} lanes={Lanes} />);
    const heads = () => [...el.querySelectorAll<HTMLButtonElement>('button[aria-expanded]')];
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
      [...el.querySelectorAll<HTMLButtonElement>('button[aria-expanded]')].find((x) => x.textContent === name);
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
    expect(document.activeElement).toBe(el.querySelector('[aria-label=Lanes]'));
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

  it('take the scrubber’s edges, measured; a span’s name shows only whole', () => {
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
    const lanes = el.querySelector<HTMLElement>('[aria-label=Lanes]')!;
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
    expect(short.hasAttribute('data-cut')).toBe(true);
    expect(long.hasAttribute('data-cut')).toBe(false);
    t.dispose();
  });

  it('are none on a durationless row (no track); axe clean on a timed one', async () => {
    const d = new Durationless();
    const a = mount(() => <TimelineRow model={d} lanes={Lanes} marks={Marks} />);
    expect(a.querySelector('[aria-label=Lanes], [aria-label=Marks]')).toBeNull();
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

  it('the lanes are on them too: nothing measured', () => {
    const observed: Element[] = [];
    vi.stubGlobal(
      'ResizeObserver',
      class {
        observe(el: Element) {
          observed.push(el);
        }
        disconnect() {}
      },
    );
    const t = new Timeline({ duration: 4 });
    const el = mount(() => <TimelineRow model={t} columns="host" lanes={Lanes} />);
    const lanes = el.querySelector<HTMLElement>('[aria-label=Lanes]')!;
    expect(lanes.dataset.columns).toBe('host');
    expect(observed).toEqual([lanes]);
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
