/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { render } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { lostReleases, stubPointerCapture } from '../../../testing/gestures.js';
import { showPopovers } from '../../../testing/popovers.js';
import { LineGraphRow, MultiSelectRow } from '../extra-controls.js';
import type { FieldBinding } from '../field-binding.js';
import { DefaultParamsFormLabels } from '../labels.js';

let removePopoverStyle: (() => void) | undefined;
beforeAll(() => {
  stubPointerCapture();
  removePopoverStyle = showPopovers();
});
afterAll(() => removePopoverStyle?.());
/** The watches render in a microtask (dom §2.2). */
const tick = () => new Promise((r) => setTimeout(r, 20));

afterEach(() => {
  document.body.innerHTML = '';
});

describe('LineGraphRow', () => {
  it('a point’s drag (gestures attach once): no listener left by lost releases, and the next drag moves it', () => {
    const start: [number, number][] = [
      [0, 0],
      [0.5, 0.5],
      [1, 1],
    ];
    const points = state<[number, number][]>(start);
    const binding: FieldBinding = { value: points, set: (v) => points.set(v) };
    const container = document.createElement('div');
    document.body.append(container);
    render(
      () => (
        <LineGraphRow
          head="Curve"
          label="Curve"
          param={PD.LineGraph(start as never)}
          binding={binding}
          labels={DefaultParamsFormLabels}
        />
      ),
      container,
    );
    container.querySelector<HTMLButtonElement>('[aria-label=Curve]')!.click();
    const svg = container.querySelector<SVGSVGElement>('svg[viewBox="0 0 240 96"]')!;
    // jsdom lays nothing out: the graph 240 × 96 px at the origin.
    svg.getBoundingClientRect = () => ({ left: 0, top: 0, width: 240, height: 96 }) as DOMRect;
    const r = lostReleases({
      target: () => svg.querySelector('circle[data-index="1"]')!,
      from: { x: 120, y: 48 },
      to: { x: 60, y: 24 },
      reset: () => points.set(start),
      worked: () => points.value.length === 3 && points.value[1][0] === 0.25 && points.value[1][1] === 0.75,
    });
    expect(r.grown).toBe(0);
    expect(r.worked).toBe(true);
  });
});

describe('MultiSelectRow', () => {
  const Types = [
    ['cartoon', 'Cartoon'],
    ['ball-and-stick', 'Ball & Stick'],
    ['spacefill', 'Spacefill'],
    ['molecular-surface', 'Molecular Surface'],
    ['gaussian-surface', 'Gaussian Surface'],
    ['line', 'Line'],
    ['point', 'Point'],
  ] as const;
  const mount = (
    chosen: string[],
    choices: readonly (readonly [string, string])[] = Types,
    opts: { emptyValue?: string; disabled?: ReadonlyMap<unknown, string>; everyChosen?: string } = {},
  ) => {
    const v = state<string[]>(chosen);
    const binding: FieldBinding = { value: v, set: (x) => v.set(x as string[]) };
    const container = document.createElement('div');
    const after = document.createElement('button');
    after.textContent = 'after';
    document.body.append(container, after);
    const param = PD.MultiSelect<string>([], choices, opts.emptyValue ? { emptyValue: opts.emptyValue } : undefined);
    const labels = opts.everyChosen
      ? { ...DefaultParamsFormLabels, everyChosen: opts.everyChosen }
      : DefaultParamsFormLabels;
    render(
      () => (
        <MultiSelectRow
          head="Representations"
          label="Representations"
          labelId="reprs"
          param={param}
          binding={binding}
          labels={labels}
          disabled={opts.disabled ? state(opts.disabled) : undefined}
        />
      ),
      container,
    );
    const field = () => container.querySelector<HTMLButtonElement>('[aria-haspopup=dialog]')!;
    const value = () => container.querySelector<HTMLElement>('#reprs-value')!.textContent;
    // the dialog is a dynamic import at its first open (off a form's start): its module in, then its frame
    const openList = async () => {
      field().click();
      await import('../multi-select-dialog.js');
      // frames, not a condition: the dialog opens, then its focus moves in a frame later (a 16 ms timer in jsdom); no event says so
      for (let i = 0; i < 3; i++) await tick();
    };
    const options = () => [...document.querySelectorAll<HTMLElement>('[role=option]')];
    const shown = () =>
      options()
        .filter((o) => !o.hidden)
        .map((o) => o.querySelector('[class*=optionLabel]')!.textContent);
    const button = (name: string) =>
      [...document.querySelectorAll<HTMLElement>('[role=dialog] button')].find((b) => b.textContent === name)!;
    const key = (key: string, shiftKey = false) => {
      const e = new KeyboardEvent('keydown', { key, shiftKey, bubbles: true, cancelable: true });
      (document.activeElement ?? document.body).dispatchEvent(e);
      return e;
    };
    return { v, value, field, openList, options, shown, button, key, after };
  };

  it('its value (the chosen names) fades when cut and shows its whole text as a tooltip (data-tip-overflow)', () => {
    const { value } = mount(['cartoon', 'ball-and-stick']);
    expect(value()).toBe('Cartoon, Ball & Stick');
    expect(document.querySelector('#reprs-value')!.hasAttribute('data-tip-overflow')).toBe(true);
  });

  it('the summary: none, one, two by the labels (never the ids), a count past two, every one in the host’s words', async () => {
    const { v, value } = mount([], Types, { emptyValue: 'All representations', everyChosen: 'All representations' });
    expect(value()).toBe('All representations');
    v.set(['ball-and-stick']);
    await tick();
    expect(value()).toBe('Ball & Stick');
    v.set(['cartoon', 'ball-and-stick']);
    await tick();
    expect(value()).toBe('Cartoon, Ball & Stick');
    v.set(['cartoon', 'ball-and-stick', 'line']);
    await tick();
    expect(value()).toBe('3 of 7');
    v.set(Types.map(([t]) => t));
    await tick();
    expect(value()).toBe('All representations');
    // a value outside the options: counted apart, and every option is then not all
    v.set([...Types.map(([t]) => t), 'putty']);
    await tick();
    expect(value()).toBe('7 of 7 + 1 other');
    // the form's own words: None, All (never built from the label)
    const other = mount([]);
    expect(other.value()).toBe('None');
    other.v.set(Types.map(([t]) => t));
    await tick();
    expect(other.value()).toBe('All');
  });

  it('opened: a dialog with All and None as two buttons (not a radio group), the options by their labels, a toggle each', async () => {
    const { v, value, openList, options, button, field } = mount(['cartoon']);
    await openList();
    expect(field().getAttribute('aria-expanded')).toBe('true');
    expect(document.querySelector('[role=dialog] [role=listbox][aria-multiselectable=true]')).not.toBeNull();
    expect(document.querySelector('[role=radio], [role=radiogroup]')).toBeNull();
    expect(button('All').getAttribute('aria-label')).toBe('Select all');
    expect(button('None').getAttribute('aria-label')).toBe('Select none');
    expect(options()).toHaveLength(Types.length);
    button('All').click();
    await tick();
    expect(v.value).toEqual(Types.map(([t]) => t));
    expect(value()).toBe('All');
    expect(options().every((o) => o.getAttribute('aria-selected') === 'true')).toBe(true);
    button('None').click();
    await tick();
    expect(v.value).toEqual([]);
    options()[1].click();
    await tick();
    expect(v.value).toEqual(['ball-and-stick']);
    expect(value()).toBe('Ball & Stick');
    expect(options()).toHaveLength(Types.length);
  });

  it('a search past a few options (named Search) keeps the ones whose label holds the text; a few have none', async () => {
    const { openList, shown } = mount([]);
    await openList();
    const search = document.querySelector<HTMLInputElement>('[role=dialog] input')!;
    expect(search.getAttribute('aria-label')).toBe('Search');
    search.value = 'surf';
    search.dispatchEvent(new Event('input', { bubbles: true }));
    await tick();
    expect(shown()).toEqual(['Molecular Surface', 'Gaussian Surface']);
    document.body.innerHTML = '';
    const few = mount([], Types.slice(0, 3));
    await few.openList();
    expect(document.querySelector('[role=dialog] input')).toBeNull();
    expect(few.shown()).toEqual(['Cartoon', 'Ball & Stick', 'Spacefill']);
  });

  it('the keyboard: the focus moves in, ArrowDown from the search reaches the options, Tab past either end closes', async () => {
    const m = mount(['cartoon']);
    await m.openList();
    const search = document.querySelector<HTMLInputElement>('[role=dialog] input')!;
    expect(document.activeElement).toBe(search);
    m.key('ArrowDown');
    expect(document.activeElement).toBe(m.options()[0]);
    m.key('ArrowDown');
    expect(document.activeElement).toBe(m.options()[1]);
    m.key('ArrowUp');
    m.key('ArrowUp');
    expect(document.activeElement).toBe(search);
    // Shift+Tab from the first stop: closed, the focus on the field (the Tab goes on from there)
    m.key('Tab', true);
    await tick();
    expect(m.field().getAttribute('aria-expanded')).toBe('false');
    expect(document.querySelector('[role=dialog]')).toBeNull();
    expect(document.activeElement).toBe(m.field());
    // Tab from the last stop (the options' one): closed too
    await m.openList();
    m.key('ArrowDown');
    m.key('Tab');
    await tick();
    expect(document.querySelector('[role=dialog]')).toBeNull();
    // a few options, no search: the first option has the focus
    document.body.innerHTML = '';
    const few = mount([], Types.slice(0, 3));
    await few.openList();
    expect(document.activeElement).toBe(few.options()[0]);
  });

  it('a choice that cannot be picked now: greyed with why, skipped by the arrows, kept by a press, All and None', async () => {
    const m = mount(['line'], Types, {
      disabled: new Map<unknown, string>([
        ['ball-and-stick', 'Not drawn here'],
        ['line', 'Locked'],
      ]),
    });
    await m.openList();
    const ball = m.options()[1];
    expect(ball.getAttribute('aria-disabled')).toBe('true');
    expect(ball.getAttribute('data-tip')).toBe('Not drawn here');
    expect(ball.textContent).toContain('Not drawn here');
    ball.click();
    await tick();
    expect(m.v.value).toEqual(['line']);
    m.key('ArrowDown');
    m.key('ArrowDown');
    expect(document.activeElement).toBe(m.options()[2]);
    m.button('All').click();
    await tick();
    expect(m.v.value).not.toContain('ball-and-stick');
    expect(m.v.value).toContain('line');
    m.button('None').click();
    await tick();
    expect(m.v.value).toEqual(['line']);
  });
});
