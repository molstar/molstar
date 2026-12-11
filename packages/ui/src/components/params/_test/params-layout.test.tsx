/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { flushFrame, render } from '../../../dom/index.js';
import { ParamsFormModel } from '../../../forms/params-form.js';
import { ParamsForm } from '../params-form.js';
import { classes as helpClasses } from '../_generated/help.module.css.js';
import { measureText } from '../../../styles/measure.js';

const flush = () => new Promise((r) => setTimeout(r, 0));

function mount(form: ParamsFormModel<any>) {
  const container = document.createElement('div');
  document.body.append(container);
  render(() => <ParamsForm form={form} />, container);
  return container;
}

/** The labels of the rows that show (not under a hidden element). */
function shown(container: HTMLElement) {
  return [...container.querySelectorAll(`.${helpClasses.text}`)]
    .filter((el) => !el.closest('[hidden]'))
    .map((el) => el.textContent);
}

/** A fold's header (Advanced, a category, a group). */
function fold(container: HTMLElement, title: string) {
  return [...container.querySelectorAll<HTMLButtonElement>('button[aria-expanded]')].find(
    (b) => b.textContent?.trim() === title,
  );
}

/** A drawing's params, as Mol*'s: a type with its own params (essential and not), a color theme. */
const outline = PD.Group({
  alpha: PD.Numeric(1, { min: 0, max: 1, step: 0.01 }, { label: 'Opacity', isEssential: true }),
  quality: PD.Select('auto', PD.arrayToOptions(['auto', 'custom']), { isEssential: true }),
  detail: PD.Numeric(1, { min: 0, max: 3, step: 1 }, { hideIf: (p) => p.quality !== 'custom', isEssential: true }),
  emissive: PD.Numeric(0, { min: 0, max: 1, step: 0.01 }),
  field: PD.Numeric(0.2, { min: 0, max: 1, step: 0.01 }),
  celShaded: PD.Boolean(false, { category: 'Shading' }),
  secret: PD.Text('x', { isHidden: true }),
});
const filled = PD.Group({ sizeFactor: PD.Numeric(1, { min: 0, max: 2, step: 0.1 }, { isEssential: true }) });
const params = {
  type: PD.MappedStatic('outline', { outline, filled }),
  colorTheme: PD.MappedStatic('uniform', {
    uniform: PD.Group({ value: PD.Color(0xff0000 as any) }),
    'strand-id': PD.Group({}),
  }),
};

describe('ParamsForm layout (v5 ParameterControls)', () => {
  it("shows a choice's select and a sliders button that opens the chosen case's params", async () => {
    const form = new ParamsFormModel(params);
    const container = mount(form);
    expect(shown(container)).toEqual(['Type', 'Color theme']);
    const settings = container.querySelector('button[aria-label="Type settings"]') as HTMLButtonElement;
    expect(settings.getAttribute('aria-expanded')).toBe('false');

    settings.click();
    await flush();
    expect(settings.getAttribute('aria-expanded')).toBe('true');
    // Essentials up front (Detail hidden by its hideIf), the rest folded under Advanced.
    expect(shown(container)).toEqual(['Type', 'Opacity', 'Quality', 'Color theme']);
    expect(fold(container, 'Advanced')).toBeDefined();
    expect(container.textContent).not.toContain('Emissive');
  });

  it('opens Advanced with the rest, a category under its own fold; keeps the folds per form across choices', async () => {
    const form = new ParamsFormModel(params);
    const container = mount(form);
    (container.querySelector('button[aria-label="Type settings"]') as HTMLButtonElement).click();
    await flush();
    fold(container, 'Advanced')!.click();
    await flush();
    expect(shown(container)).toEqual(['Type', 'Opacity', 'Quality', 'Emissive', 'Field', 'Color theme']);
    fold(container, 'Shading')!.click();
    await flush();
    expect(shown(container)).toContain('Cel shaded');

    // Another type and back: the button stays open, Advanced and Shading as they were left.
    form.set('type', { name: 'filled', params: { sizeFactor: 1 } } as any);
    await flush();
    expect(shown(container)).toEqual(['Type', 'Size factor', 'Color theme']);
    expect(fold(container, 'Advanced')).toBeUndefined();
    form.set('type', params.type.defaultValue as any);
    await flush();
    expect(shown(container)).toContain('Cel shaded');
    expect(shown(container)).toContain('Emissive');
  });

  it("follows a case's hideIf on its values; produces the same values as before", async () => {
    const form = new ParamsFormModel(params);
    const container = mount(form);
    (container.querySelector('button[aria-label="Type settings"]') as HTMLButtonElement).click();
    await flush();
    expect(shown(container)).not.toContain('Detail');
    const type = (form.values.value as any).type;
    form.set('type', { name: 'outline', params: { ...type.params, quality: 'custom' } } as any);
    await flush();
    expect(shown(container)).toEqual(['Type', 'Opacity', 'Quality', 'Detail', 'Color theme']);

    // A slider in the case's params sets the mapped value, keeping its name and the other params.
    const range = container.querySelector('input[type=range]') as HTMLInputElement;
    range.value = '0.5';
    range.dispatchEvent(new Event('input', { bubbles: true }));
    // A drag's value is set in the frame (the frame lane, dom §3).
    flushFrame();
    await flush();
    expect((form.values.value as any).type).toEqual({
      name: 'outline',
      params: { ...type.params, quality: 'custom', alpha: 0.5 },
    });
  });

  it('has no button for a case without params; a flat case shows its rows at the same level', async () => {
    const form = new ParamsFormModel({
      ...params,
      size: PD.MappedStatic('physical', {
        physical: PD.Group({ scale: PD.Numeric(1, { min: 0, max: 2, step: 0.1 }) }, { isFlat: true }),
        uniform: PD.Group({}),
      }),
    });
    const container = mount(form);
    expect(container.querySelector('button[aria-label="Color theme settings"]')).not.toBeNull();
    expect(container.querySelector('button[aria-label="Size settings"]')).toBeNull();
    expect(shown(container)).toEqual(['Type', 'Color theme', 'Size', 'Scale']);
    form.set('colorTheme', { name: 'strand-id', params: {} } as any);
    await flush();
    expect(container.querySelector('button[aria-label="Color theme settings"]')).toBeNull();
  });

  it('splits a top-level form only when it has both essentials and the rest; hides a fold with nothing to show', async () => {
    const plain = mount(new ParamsFormModel({ a: PD.Boolean(true), b: PD.Text('') }));
    expect(fold(plain, 'Advanced')).toBeUndefined();
    expect(shown(plain)).toEqual(['A', 'B']);

    const form = new ParamsFormModel({
      mode: PD.Select('a', PD.arrayToOptions(['a', 'b']), { isEssential: true }),
      onlyB: PD.Numeric(1, {}, { hideIf: (p) => p.mode !== 'b' }),
    });
    const container = mount(form);
    expect(fold(container, 'Advanced')!.closest('[hidden]')).not.toBeNull();
    form.set('mode', 'b');
    await flush();
    expect(fold(container, 'Advanced')!.closest('[hidden]')).toBeNull();
  });

  it("opens a group as its isExpanded says and keeps a flat group's rows at its level", () => {
    const container = mount(
      new ParamsFormModel({
        open: PD.Group({ inside: PD.Boolean(true) }, { isExpanded: true }),
        closed: PD.Group({ hidden: PD.Boolean(true) }),
        flat: PD.Group({ level: PD.Boolean(true) }, { isFlat: true }),
      }),
    );
    expect(shown(container)).toEqual(['Inside', 'Level']);
    expect(fold(container, 'Open')!.getAttribute('aria-expanded')).toBe('true');
    expect(fold(container, 'Closed')!.getAttribute('aria-expanded')).toBe('false');
  });
});

describe('a row that wraps (params §2)', () => {
  it('a control of several fields is marked wide, so its row wraps in a narrow form; a single field is not', () => {
    const form = new ParamsFormModel({
      offset: PD.Vec3([0, 0, 0] as any),
      size: PD.Numeric(3, { min: 0, max: 10, step: 1 }),
      name: PD.Text('a'),
    });
    const container = mount(form);
    const wide = (label: string) => {
      const row = [...container.querySelectorAll<HTMLElement>('[data-field]')].find((r) =>
        r.textContent?.startsWith(label),
      )!;
      return !!row.querySelector('[data-wide]');
    };
    expect(wide('Offset')).toBe(true);
    expect(wide('Size')).toBe(false);
    expect(wide('Name')).toBe(false);
  });

  it('a vector’s fields are named by the row’s label and their axis (Position x, y, z)', () => {
    const form = new ParamsFormModel({ position: PD.Vec3([1, 2, 3] as any, {}, { label: 'Position' }) });
    const container = mount(form);
    const inputs = [...container.querySelectorAll<HTMLInputElement>('[data-wide] input')];
    expect(inputs.map((i) => i.getAttribute('aria-label'))).toEqual(['Position x', 'Position y', 'Position z']);
  });

  it('each vector field shows its axis inside it, muted, at its start, hidden from the name; no tip repeats it', () => {
    const form = new ParamsFormModel({ position: PD.Vec3([1, 2, 3] as any, {}, { label: 'Position' }) });
    const container = mount(form);
    const inputs = [...container.querySelectorAll<HTMLInputElement>('[data-wide] input')];
    const axes = inputs.map((i) => i.previousElementSibling as HTMLElement | null);
    expect(axes.map((a) => a?.textContent)).toEqual(['x', 'y', 'z']);
    for (const a of axes) expect(a!.getAttribute('aria-hidden')).toBe('true');
    // inside the field: it and the input share one box
    for (let i = 0; i < 3; i++) expect(axes[i]!.parentElement).toBe(inputs[i].parentElement);
    expect(inputs.some((i) => i.hasAttribute('data-tip'))).toBe(false);
    expect(inputs.map((i) => i.getAttribute('aria-label'))).toEqual(['Position x', 'Position y', 'Position z']);
    // muted, at the field's start, the value's text after it
    const css = readFileSync(path.resolve(import.meta.dirname, '../_generated/extra-controls.module.css.ts'), 'utf8');
    const rule = (selector: string) => {
      const at = css.slice(css.indexOf(`${selector} {`));
      return at.slice(0, at.indexOf('}'));
    };
    expect(rule('.msui-params-extra-controls-axis')).toContain('color: var(--msui-text-muted)');
    expect(rule('.msui-params-extra-controls-axis')).toContain('inset-inline-start: var(--msui-control-inset)');
    expect(rule('& > input')).toContain('padding-inline-start');
    expect(rule('& > input')).toContain('var(--msui-axis-width)');
  });

  it('the value starts past the axis’s words, measured: an app’s longer words get their room', () => {
    const form = new ParamsFormModel({ position: PD.Vec3([1, 2, 3] as any, {}, { label: 'Position' }) });
    const container = document.createElement('div');
    document.body.append(container);
    render(
      () => <ParamsForm form={form} labels={{ axis: (l, a) => (l ? `${l} ${a}` : `axis ${a.toUpperCase()}`) }} />,
      container,
    );
    const fields = [...container.querySelectorAll<HTMLElement>('[data-wide] > span')];
    expect(fields.map((f) => f.firstElementChild?.textContent)).toEqual(['axis X', 'axis Y', 'axis Z']);
    const room = (f: HTMLElement) => f.style.getPropertyValue('--msui-axis-width');
    expect(room(fields[0])).toBe(`${Math.ceil(measureText('axis X', 'sm'))}px`);
    // wider than a letter's room
    expect(Number.parseFloat(room(fields[0]))).toBeGreaterThan(Math.ceil(measureText('x', 'sm')));
  });
});
