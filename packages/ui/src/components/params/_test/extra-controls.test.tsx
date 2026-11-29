/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { afterEach, beforeAll, describe, expect, it } from 'vitest';
import { render } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { lostReleases, stubPointerCapture } from '../../../testing/gestures.js';
import { LineGraphRow, MultiSelectRow } from '../extra-controls.js';
import type { FieldBinding } from '../field-binding.js';
import { DefaultParamsFormLabels } from '../labels.js';

beforeAll(stubPointerCapture);
/** The watches render in a microtask (dom §2.2). */
const tick = () => new Promise((r) => setTimeout(r, 0));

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
  const mount = (chosen: string[], choices: readonly (readonly [string, string])[] = Types, emptyValue?: string) => {
    const v = state<string[]>(chosen);
    const binding: FieldBinding = { value: v, set: (x) => v.set(x as string[]) };
    const container = document.createElement('div');
    document.body.append(container);
    const param = PD.MultiSelect<string>([], choices, emptyValue ? { emptyValue } : undefined);
    render(
      () => (
        <MultiSelectRow
          head="Representations"
          label="Representations"
          labelId="reprs"
          param={param}
          binding={binding}
          labels={DefaultParamsFormLabels}
        />
      ),
      container,
    );
    const value = () => container.querySelector<HTMLElement>('#reprs-value')!.textContent;
    const openList = () => container.querySelector<HTMLButtonElement>('[aria-haspopup=listbox]')!.click();
    const options = () => [...document.querySelectorAll<HTMLElement>('[role=option]')];
    const shown = () =>
      options()
        .filter((o) => !o.hidden)
        .map((o) => o.textContent);
    const segment = (name: string) =>
      [...document.querySelectorAll<HTMLElement>('[role=radio]')].find((b) => b.textContent === name)!;
    return { v, value, openList, options, shown, segment };
  };

  it('its value (the chosen names) fades when cut and shows its whole text as a tooltip (data-tip-overflow)', () => {
    const { value } = mount(['cartoon', 'ball-and-stick']);
    expect(value()).toBe('Cartoon, Ball & Stick');
    expect(document.querySelector('#reprs-value')!.hasAttribute('data-tip-overflow')).toBe(true);
  });

  it('the summary: none, one, two by the labels (never the ids), a count past two, every one as All', async () => {
    const { v, value } = mount([], Types, 'All representations');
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
    // with no emptyValue, nothing is the form's None
    const other = mount([]);
    expect(other.value()).toBe('None');
  });

  it('opened: All and None first (picking each), the options by their labels, a toggle each', async () => {
    const { v, value, openList, options, segment } = mount(['cartoon']);
    openList();
    await tick();
    expect(options().map((o) => o.textContent)).toEqual(Types.map(([, l]) => l));
    expect(segment('All').getAttribute('aria-checked')).toBe('false');
    segment('All').click();
    await tick();
    expect(v.value).toEqual(Types.map(([t]) => t));
    expect(value()).toBe('All representations');
    expect(segment('All').getAttribute('aria-checked')).toBe('true');
    expect(options().every((o) => o.getAttribute('aria-selected') === 'true')).toBe(true);
    segment('None').click();
    await tick();
    expect(v.value).toEqual([]);
    expect(segment('None').getAttribute('aria-checked')).toBe('true');
    options()[1].click();
    await tick();
    expect(v.value).toEqual(['ball-and-stick']);
    expect(value()).toBe('Ball & Stick');
    // the list stays open, neither All nor None marked between
    expect(options()).toHaveLength(Types.length);
    expect(segment('All').getAttribute('aria-checked')).toBe('false');
    expect(segment('None').getAttribute('aria-checked')).toBe('false');
  });

  it('a search past a few options keeps the ones whose label holds the text; a few have none', async () => {
    const { openList, shown } = mount([]);
    openList();
    await tick();
    const search = document.querySelector<HTMLInputElement>('input[aria-label="Search representations"]')!;
    expect(search).not.toBeNull();
    search.value = 'surf';
    search.dispatchEvent(new Event('input', { bubbles: true }));
    await tick();
    expect(shown()).toEqual(['Molecular Surface', 'Gaussian Surface']);
    search.value = '';
    search.dispatchEvent(new Event('input', { bubbles: true }));
    await tick();
    expect(shown()).toHaveLength(Types.length);
    document.body.innerHTML = '';
    const few = mount([], Types.slice(0, 3));
    few.openList();
    await tick();
    expect(document.querySelector('input')).toBeNull();
    expect(few.shown()).toEqual(['Cartoon', 'Ball & Stick', 'Spacefill']);
  });
});
