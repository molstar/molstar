/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A row's edit as a transaction (params §2–§4): a slider's press to release, a checklist's open to close.

import { derive, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { afterEach, describe, expect, it } from 'vitest';
import { Transactions } from '../../../commands/transactions.js';
import { flushFrame, render } from '../../../dom/index.js';
import { ParamsFormModel } from '../../../forms/params-form.js';
import { ParamsForm } from '../params-form.js';

afterEach(() => {
  document.body.innerHTML = '';
});

const tick = () => new Promise((r) => setTimeout(r, 0));

/** A form whose paths are transactions over `committed`, each send landing at once and loaded back in place. */
function setup<P extends PD.Params>(
  params: P,
  initial: PD.Values<P>,
  validate?: (path: string, v: unknown) => string | undefined,
) {
  const sends: string[] = [];
  const ends: string[] = [];
  const tx = new Transactions({ endGesture: (_g, o) => ends.push(o.discard ? 'discard' : 'step') });
  const committed = new State<PD.Values<P>>(initial);
  const form: ParamsFormModel<P> = new ParamsFormModel(params, initial, {
    transactions: {
      begin: (path) =>
        tx.begin<unknown>({
          key: path,
          read: derive(committed, (v) => (v as Record<string, unknown>)[path]),
          live: !validate,
          ...(validate ? { validate: (v: unknown) => validate(path, v) } : {}),
          send: async (value) => {
            sends.push(JSON.stringify(value));
            committed.set({ ...committed.value, [path]: value });
            return { ok: true };
          },
        }),
    },
  });
  // the owner loads every read-back in place (a scene inspector's `form.load`)
  committed.listen((v) => form.load(v));
  const container = document.createElement('div');
  document.body.append(container);
  render(() => <ParamsForm form={form} />, container);
  return { tx, form, sends, ends, committed, container };
}

describe('a slider’s press is one transaction (params §2)', () => {
  it('a scrub keeps the same input element through N moves, sends the first and the latest, one step at release', async () => {
    const { tx, form, sends, ends, container } = setup(
      { alpha: PD.Numeric(1, { min: 0, max: 1, step: 0.01 }) },
      { alpha: 1 },
    );
    const range = container.querySelector<HTMLInputElement>('input[type=range]')!;
    range.dispatchEvent(new Event('pointerdown', { bubbles: true }));
    for (let i = 1; i <= 20; i++) {
      range.value = String(1 - i / 40);
      range.dispatchEvent(new Event('input', { bubbles: true }));
      flushFrame();
      await Promise.resolve();
      expect(container.querySelector('input[type=range]')).toBe(range);
    }
    range.dispatchEvent(new Event('pointerup', { bubbles: true }));
    range.dispatchEvent(new Event('change', { bubbles: true }));
    await tx.idle();
    await tick();
    expect(container.querySelector('input[type=range]')).toBe(range);
    expect(form.values.value.alpha).toBe(0.5);
    expect(range.value).toBe('0.5');
    expect(sends[0]).toBe('0.98');
    expect(sends.at(-1)).toBe('0.5');
    expect(ends).toEqual(['step']);
  });

  it('Escape cancels the drag: what was sent is put back, no step', async () => {
    const { tx, form, ends, container } = setup({ alpha: PD.Numeric(1, { min: 0, max: 1, step: 0.01 }) }, { alpha: 1 });
    const range = container.querySelector<HTMLInputElement>('input[type=range]')!;
    range.dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowLeft', bubbles: true }));
    range.value = '0.99';
    range.dispatchEvent(new Event('input', { bubbles: true }));
    flushFrame();
    await tick();
    range.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    await tx.idle();
    await tick();
    expect(form.values.value.alpha).toBe(1);
    expect(ends).toEqual(['discard']);
  });
});

describe('a checklist is one transaction from open to close (params §3)', () => {
  it('None mid-choice is allowed; an empty set is refused at close with the reason beside the field; a valid end commits', async () => {
    const Types = PD.arrayToOptions(['cartoon', 'ball-and-stick']);
    const { tx, form, sends, container } = setup(
      { reprs: PD.MultiSelect<string>(['cartoon'], Types) },
      { reprs: ['cartoon'] },
      (_p, v) => ((v as string[]).length ? undefined : 'Keep one representation clipped.'),
    );
    const field = container.querySelector<HTMLButtonElement>('[aria-haspopup=dialog]')!;
    const option = (label: string) =>
      [...document.querySelectorAll<HTMLElement>('[role=option]')].find((o) => o.textContent?.includes(label))!;
    field.click();
    await import('../multi-select-dialog.js'); // the checklist's dialog: a dynamic import at its first open
    await tick();
    option('Cartoon').click();
    await tick();
    // mid-choice: None shown, nothing sent, no error
    expect(form.values.value.reprs).toEqual([]);
    expect(sends).toEqual([]);
    expect(form.error('reprs').value).toBeUndefined();
    field.click();
    await tick();
    await tx.idle();
    await tick();
    expect(sends).toEqual([]);
    expect(form.error('reprs').value).toBe('Keep one representation clipped.');
    expect(container.textContent).toContain('Keep one representation clipped.');

    field.click();
    await tick();
    option('Cartoon').click();
    option('Ball').click();
    await tick();
    field.click();
    await tick();
    await tx.idle();
    expect(sends).toEqual(['["ball-and-stick"]']);
    expect(form.error('reprs').value).toBeUndefined();
  });
});
