/** @jsxImportSource @molstar/ui/dom */
// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { Volume } from '@molstar/struct-plugin/default';
import { ccp4Map, testStructPlugin } from '@molstar/struct-plugin/testing';
import { createStructUi } from '../ui.js';
import { load1cbs } from './fixture.js';

// `ui.control` (viewer › Hosts › Controls alone): one control for one value, a page's own element beside it.

let plugin: Awaited<ReturnType<typeof testStructPlugin>>;
afterEach(async () => {
  document.body.replaceChildren();
  await plugin?.dispose();
});
const place = (id: string) => {
  const el = document.createElement('div');
  el.id = id;
  document.body.append(el);
  return el;
};
const make = async () => {
  plugin = await testStructPlugin({ features: [Volume], fixtures: ['1cbs_full.bcif'] } as never);
  return createStructUi(plugin);
};
const loadMap = async () => {
  await plugin.api.data.loadVolume({ file: ccp4Map('blob.ccp4') } as never);
  await plugin.settle();
};
const send = (el: HTMLInputElement, value: string, ...types: string[]) => {
  el.value = value;
  for (const type of types) el.dispatchEvent(new Event(type, { bubbles: true }));
};
const drawn = async <E extends Element>(at: Element, selector: string) => {
  await vi.waitFor(() => expect(at.querySelector(selector)).toBeTruthy());
  return at.querySelector<E & HTMLElement>(selector)!;
};

describe('one control', () => {
  it('a slider waits for its density, and is one value with the page’s own range input', async () => {
    const ui = await make();
    const at = place('level');
    const level = plugin.value('density', 'isovalue');
    const control = ui.control(level, 'level', { label: 'Density level' });
    const set = await drawn<HTMLFieldSetElement>(at, 'fieldset');
    expect(set.disabled).toBe(true);
    expect(at.textContent).toContain('Density level');
    expect(at.textContent).toContain('Nothing is loaded yet');
    await loadMap();
    expect(set.disabled).toBe(false);
    expect(at.textContent).not.toContain('Nothing is loaded yet');
    const range = await drawn<HTMLInputElement>(at, 'input[type=range]');
    expect([range.value, range.max, range.step]).toEqual(['1.5', String(level.limits.value.max), '0.01']);
    expect(at.textContent).toContain('σ');
    // the page's own
    const own = document.createElement('input');
    own.type = 'range';
    [own.min, own.max, own.step] = ['0', '5', '0.1'];
    document.body.append(own);
    own.addEventListener('input', () => level.onChange(+own.value));
    own.addEventListener('change', () => void level.commit());
    const stop = level.value.subscribe((v) => v !== undefined && (own.value = String(v)));
    const steps = () => plugin.models.history.steps.value.length;
    const before = steps();
    send(own, '2', 'input');
    send(own, '2.5', 'input');
    await vi.waitFor(() => expect(range.value).toBe('2.5'));
    own.dispatchEvent(new Event('change'));
    await plugin.commands.transactions.idle();
    expect(steps()).toBe(before + 1);
    send(range, '1', 'input', 'change');
    await vi.waitFor(() => expect(own.value).toBe('1'));
    await plugin.commands.transactions.idle();
    expect(steps()).toBe(before + 2);
    stop.unsubscribe();
    control.dispose();
    control.dispose();
    expect(at.innerHTML).toBe('');
    expect(level.value.value).toBe(1);
  });

  it('a color, a switch, a choice: each by what its value is, named; alone when the page has its label', async () => {
    const ui = await make();
    await load1cbs(plugin);
    const [color, eye, style] = ['color', 'eye', 'style'].map(place);
    const ligand = plugin.value('ligand', 'color');
    ui.control(ligand, color);
    ui.control(plugin.value('ligand', 'visible'), eye, { compact: true, label: 'Show the ligand' });
    ui.control(plugin.value('polymer', 'style'), style);
    await drawn(color, 'button');
    expect(color.textContent).toContain('Color');
    await ligand.set('#112233');
    await vi.waitFor(() => expect(color.innerHTML).toMatch(/#112233|rgb\(17, 34, 51\)/));
    const toggle = await drawn<HTMLButtonElement>(eye, '[role=switch]');
    expect([toggle.getAttribute('aria-label'), eye.textContent]).toEqual(['Show the ligand', '']);
    toggle.click();
    await vi.waitFor(() => expect(plugin.value('ligand', 'visible').value.value).toBe(false));
    await vi.waitFor(() => expect(style.textContent).toContain('Cartoon'));
    ui.dispose();
    expect([color, eye, style].map((el) => el.innerHTML)).toEqual(['', '', '']);
  });

  it('alone, says why it waits and what it could not be: beside it, and to a reader; disposed, it is disabled', async () => {
    const ui = await make();
    const at = place('level');
    const level = plugin.value('density', 'isovalue');
    ui.control(level, at, { compact: true, label: 'Contour' });
    const set = await drawn<HTMLFieldSetElement>(at, 'fieldset');
    const said = () => [
      set.disabled,
      set.getAttribute('aria-description'),
      at.querySelector('[data-control-trouble]')?.getAttribute('data-tip') ?? null,
    ];
    const waits = "Nothing is loaded yet: 'density' is followed as it comes";
    expect(said()).toEqual([true, waits, waits]);
    await loadMap();
    await vi.waitFor(() => expect(said()).toEqual([false, null, null]));
    await level.set('much' as never);
    await vi.waitFor(() => expect(said()).toEqual([false, "'much' is no number", "'much' is no number"]));
    await level.set(2);
    await vi.waitFor(() => expect(said()).toEqual([false, null, null]));
    level.dispose();
    const over = 'It is disposed: ask plugin.value for another';
    await vi.waitFor(() => expect(said()).toEqual([true, over, over]));
  });

  it('what is written wrong says the line to write', async () => {
    const ui = await make();
    place('level');
    expect(() => ui.control('density' as never, 'level')).toThrow(
      "ui.control(plugin.value('density', 'isovalue'), 'level')",
    );
    expect(() => ui.control(plugin.value('density', 'isovalue'), 'levle')).toThrow('No element with the id "levle"');
    expect(() => ui.control(plugin.value('density', 'isovalue'), 'level', { title: 'x' } as never)).toThrow(/title/);
  });
});
