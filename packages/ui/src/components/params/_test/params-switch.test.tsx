/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { render } from '../../../dom/index.js';
import { ParamsFormModel } from '../../../forms/params-form.js';
import { classes as helpClasses } from '../_generated/help.module.css.js';
import { ParamsForm, searchParams } from '../params-form.js';
import { fieldNamed } from './named.js';

const flush = () => new Promise((r) => setTimeout(r, 0));

function mount(form: ParamsFormModel<any>) {
  const container = document.createElement('div');
  document.body.append(container);
  render(() => <ParamsForm form={form} />, container);
  return container;
}

/** The labels of the rows that show. */
const shown = (container: HTMLElement) =>
  [...container.querySelectorAll(`.${helpClasses.text}`)]
    .filter((el) => !el.closest('[hidden]'))
    .map((el) => el.textContent);

/** A group switched by its boolean: two essential rows, the rest under Advanced. */
const glow = () =>
  PD.Group(
    {
      enabled: PD.Boolean(false),
      strength: PD.Numeric(1, { min: 0, max: 4, step: 0.1 }, { isEssential: true }),
      radius: PD.Numeric(2, { min: 0, max: 8, step: 1 }, { isEssential: true }),
      falloff: PD.Numeric(0.5, { min: 0, max: 1, step: 0.1 }),
    },
    { switchedBy: 'enabled' },
  );

describe('A group switched by its boolean (params §2)', () => {
  it('draws as one row, its label and a switch; on, its other params behind the sliders button', async () => {
    const form = new ParamsFormModel({ glow: glow() });
    const container = mount(form);
    // One row: no fold header, no row for the boolean, no button while off.
    expect(shown(container)).toEqual(['Glow']);
    expect(container.querySelector('button[aria-expanded]')).toBeNull();
    const toggle = container.querySelector('[role=switch]') as HTMLButtonElement;
    expect(toggle.getAttribute('aria-checked')).toBe('false');
    // The switch's name holds the label.
    expect(document.getElementById(toggle.getAttribute('aria-labelledby')!)?.textContent).toBe('Glow');

    // The switch writes only the boolean; the other values keep theirs.
    form.set('glow', { enabled: false, strength: 3, radius: 2, falloff: 0.5 });
    await flush();
    toggle.click();
    await flush();
    expect(form.values.value.glow).toEqual({ enabled: true, strength: 3, radius: 2, falloff: 0.5 });
    expect(toggle.getAttribute('aria-checked')).toBe('true');
    const settings = container.querySelector('[aria-label="Glow settings"]') as HTMLButtonElement;
    expect(settings.getAttribute('aria-expanded')).toBe('false');
    expect(shown(container)).toEqual(['Glow']);

    settings.click();
    await flush();
    expect(settings.getAttribute('aria-expanded')).toBe('true');
    // Essentials first, the rest folded under Advanced.
    expect(shown(container)).toEqual(['Glow', 'Strength', 'Radius']);
    expect(container.textContent).toContain('Advanced');
    expect(container.textContent).not.toContain('Falloff');

    // Off: the button gone, the rows not drawn, the values kept.
    toggle.click();
    await flush();
    expect(form.values.value.glow).toEqual({ enabled: false, strength: 3, radius: 2, falloff: 0.5 });
    expect(container.querySelector('[aria-label="Glow settings"]')).toBeNull();
    expect(shown(container)).toEqual(['Glow']);
    container.remove();
  });

  it('draws the same inside an opened group', async () => {
    const form = new ParamsFormModel({ scene: PD.Group({ size: PD.Numeric(1), glow: glow() }) });
    const container = mount(form);
    [...container.querySelectorAll<HTMLButtonElement>('button[aria-expanded]')]
      .find((b) => b.textContent?.trim() === 'Scene')!
      .click();
    await flush();
    expect(shown(container)).toEqual(['Size', 'Glow']);
    const toggle = fieldNamed(container, 'Glow')!;
    expect(toggle.getAttribute('role')).toBe('switch');
    toggle.click();
    await flush();
    (container.querySelector('[aria-label="Glow settings"]') as HTMLButtonElement).click();
    await flush();
    expect(shown(container)).toEqual(['Size', 'Glow', 'Strength', 'Radius']);
    expect((form.values.value as any).scene.glow.enabled).toBe(true);
    container.remove();
  });

  it('turned off while the focus is in its rows, gives the focus to its switch', async () => {
    const form = new ParamsFormModel(
      { glow: glow() },
      { glow: { enabled: true, strength: 1, radius: 2, falloff: 0.5 } },
    );
    const container = mount(form);
    (container.querySelector('[aria-label="Glow settings"]') as HTMLButtonElement).click();
    await flush();
    const slider = container.querySelector<HTMLInputElement>('input[type=range]')!;
    slider.focus();
    expect(document.activeElement).toBe(slider);
    // A key the host takes (an undo) turns it off while the focus is in its rows.
    const undo = (e: KeyboardEvent) => {
      if (e.key === 'z' && e.ctrlKey) form.set('glow', { ...form.values.value.glow, enabled: false });
    };
    document.addEventListener('keydown', undo);
    try {
      slider.dispatchEvent(new KeyboardEvent('keydown', { key: 'z', ctrlKey: true, bubbles: true }));
      await flush();
    } finally {
      document.removeEventListener('keydown', undo);
    }
    expect(container.querySelector('input[type=range]')).toBeNull();
    expect(document.activeElement).toBe(container.querySelector('[role=switch]'));
    container.remove();
  });

  it("a search finds its rows while it is on, not while off; the switch is the group's row", () => {
    const params = { glow: glow() };
    const off = { glow: { enabled: false, strength: 1, radius: 2, falloff: 0.5 } };
    const on = { glow: { ...off.glow, enabled: true } };
    expect(searchParams(params, 'falloff', { values: off })?.any).toBe(false);
    expect(searchParams(params, 'falloff', { values: on })?.rows.get('/glow/falloff')).toBe(true);
    expect(searchParams(params, 'enabled', { values: on })?.rows.has('/glow/enabled')).toBe(false);
    expect(searchParams(params, 'glow', { values: off })?.rows.get('/glow')).toBe(true);
  });

  /** Focus `target`, then a key the host takes (an undo) runs `off` while the focus is there. */
  const offByKey = async (target: HTMLElement, off: () => void) => {
    target.focus();
    expect(document.activeElement).toBe(target);
    const undo = (e: KeyboardEvent) => {
      if (e.key === 'z' && e.ctrlKey) off();
    };
    document.addEventListener('keydown', undo);
    try {
      target.dispatchEvent(new KeyboardEvent('keydown', { key: 'z', ctrlKey: true, bubbles: true }));
      await flush();
    } finally {
      document.removeEventListener('keydown', undo);
    }
  };

  it('turned off while the focus is on its sliders button, gives the focus to its switch', async () => {
    const form = new ParamsFormModel(
      { glow: glow() },
      { glow: { enabled: true, strength: 1, radius: 2, falloff: 0.5 } },
    );
    const container = mount(form);
    const settings = container.querySelector<HTMLButtonElement>('[aria-label="Glow settings"]')!;
    await offByKey(settings, () => form.set('glow', { ...form.values.value.glow, enabled: false }));
    expect(container.querySelector('[aria-label="Glow settings"]')).toBeNull();
    expect(document.activeElement).toBe(container.querySelector('[role=switch]'));
    container.remove();
  });

  it('an on/off mapped param the same: from its sliders button and from its rows, the focus goes to its switch', async () => {
    const outline = PD.MappedStatic('on', {
      on: PD.Group({ scale: PD.Numeric(1, { min: 0, max: 5, step: 1 }) }),
      off: PD.Group({}),
    });
    const form = new ParamsFormModel({ outline });
    const container = mount(form);
    const off = () => form.set('outline', { name: 'off', params: {} });
    const settings = () => container.querySelector<HTMLButtonElement>('[aria-label="Outline settings"]');
    await offByKey(settings()!, off);
    expect(settings()).toBeNull();
    expect(document.activeElement).toBe(container.querySelector('[role=switch]'));

    form.set('outline', { name: 'on', params: { scale: 1 } });
    await flush();
    settings()!.click();
    await flush();
    await offByKey(container.querySelector<HTMLInputElement>('input[type=range]')!, off);
    expect(container.querySelector('input[type=range]')).toBeNull();
    expect(document.activeElement).toBe(container.querySelector('[role=switch]'));
    container.remove();
  });

  it('with none essential, opens all its rows behind the button, nothing under Advanced', async () => {
    const plain = PD.Group(
      { on: PD.Boolean(true), size: PD.Numeric(1), depth: PD.Numeric(2), fixed: PD.Boolean(false) },
      { switchedBy: 'on' },
    );
    const form = new ParamsFormModel({ plain });
    const container = mount(form);
    (container.querySelector('[aria-label="Plain settings"]') as HTMLButtonElement).click();
    await flush();
    expect(shown(container)).toEqual(['Plain', 'Size', 'Depth', 'Fixed']);
    expect(container.textContent).not.toContain('Advanced');
    container.remove();
  });
});
