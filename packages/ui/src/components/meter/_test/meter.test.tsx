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
import { afterEach, describe, expect, it } from 'vitest';
import { render } from '../../../dom/index.js';
import { axeViolations } from '../../../testing/axe.js';
import { Meter } from '../meter.js';

// A small meter (styles §10, small parts): a label, a 4px bar and its value in words, `role="meter"`.

const css = readFileSync(path.resolve(import.meta.dirname, '../_generated/meter.module.css.ts'), 'utf8');
const rule = (selector: string) => {
  const at = css.indexOf(`${selector} {`);
  return at < 0 ? '' : css.slice(at, css.indexOf('}', at));
};

let disposers: (() => void)[] = [];
afterEach(() => {
  for (const d of disposers) d();
  disposers = [];
  document.body.innerHTML = '';
});

function mount(view: () => any) {
  const host = document.createElement('div');
  document.body.append(host);
  disposers.push(render(view, host));
  const meter = host.querySelector<HTMLElement>('[role="meter"]')!;
  const fill = meter.querySelector<HTMLElement>('.msui-meter-fill')!;
  return { host, meter, fill };
}

describe('Meter', () => {
  it('is a meter named by its label, its value, bounds and words read; the fill its share', async () => {
    const { host, meter, fill } = mount(() => <Meter label="Memory" value={0.42} />);
    expect(meter.getAttribute('aria-valuenow')).toBe('0.42');
    expect(meter.getAttribute('aria-valuemin')).toBe('0');
    expect(meter.getAttribute('aria-valuemax')).toBe('1');
    expect(meter.getAttribute('aria-valuetext')).toBe('42%');
    const label = document.getElementById(meter.getAttribute('aria-labelledby')!);
    expect(label?.textContent).toBe('Memory');
    expect(meter.textContent).toBe('Memory42%');
    expect(fill.style.inlineSize).toBe('42%');
    // not a control: nothing in it takes the focus
    expect(meter.querySelector('button, [tabindex]')).toBeNull();
    expect(await axeViolations(host)).toBe('');
  });

  it('follows a state in place; its own bounds and words; a value past them fills to the end', () => {
    const value = new State(3);
    const { meter, fill } = mount(() => (
      <Meter label="Loaded" value={value} min={0} max={12} format={(v, _min, max) => `${v} of ${max}`} />
    ));
    expect(meter.getAttribute('aria-valuetext')).toBe('3 of 12');
    expect(fill.style.inlineSize).toBe('25%');
    // past its bounds: read at the bound (ARIA's value never past its max), its words the real value
    value.set(15);
    expect(meter.getAttribute('aria-valuenow')).toBe('12');
    expect(meter.getAttribute('aria-valuetext')).toBe('15 of 12');
    expect(fill.style.inlineSize).toBe('100%');
    value.set(-1);
    expect(meter.getAttribute('aria-valuenow')).toBe('0');
    expect(fill.style.inlineSize).toBe('0%');
    value.set(Number.NaN);
    expect(meter.getAttribute('aria-valuenow')).toBe('0');
    expect(fill.style.inlineSize).toBe('0%');
  });

  it('an empty range is full from its min on; bounds the wrong way round are taken in order', () => {
    const value = new State(5);
    const empty = mount(() => <Meter label="Done" value={value} min={5} max={5} />);
    expect(empty.meter.getAttribute('aria-valuenow')).toBe('5');
    expect(empty.meter.getAttribute('aria-valuetext')).toBe('100%');
    expect(empty.fill.style.inlineSize).toBe('100%');
    value.set(4);
    expect(empty.meter.getAttribute('aria-valuenow')).toBe('5');
    expect(empty.fill.style.inlineSize).toBe('0%');
    const flipped = mount(() => <Meter label="Flipped" value={3} min={10} max={0} />);
    expect(flipped.meter.getAttribute('aria-valuemin')).toBe('0');
    expect(flipped.meter.getAttribute('aria-valuemax')).toBe('10');
    expect(flipped.meter.getAttribute('aria-valuenow')).toBe('3');
    expect(flipped.fill.style.inlineSize).toBe('30%');
  });

  it('draws a 4px bar: the track the sunken surface, the fill the accent', () => {
    const track = rule('.msui-meter-track');
    expect(track).toContain('height: var(--msui-unit)');
    expect(track).toContain('background: var(--msui-surface-sunken)');
    expect(rule('.msui-meter-fill')).toContain('background: var(--msui-accent)');
    expect(rule('.msui-meter-meter')).toContain('height: var(--msui-row)');
  });
});
