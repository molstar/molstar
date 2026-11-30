/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A form under edit (params §4): its paths' transactions, the per-path hold and the load in place.

import { derive, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { describe, expect, it } from 'vitest';
import { Transactions } from '../../commands/transactions.js';
import { ParamsFormModel } from '../params-form.js';

const flush = async () => {
  for (let i = 0; i < 6; i++) await Promise.resolve();
};

const Params = {
  alpha: PD.Numeric(1, { min: 0, max: 1, step: 0.01 }),
  color: PD.Select('red', PD.arrayToOptions(['red', 'blue'])),
  sizes: PD.Group({ a: PD.Numeric(1), b: PD.Numeric(2) }),
};
type V = PD.Values<typeof Params>;

/** A node's committed params, its sends applied at once, and the form over them through one manager. */
function setup() {
  const sends: string[] = [];
  const tx = new Transactions({ endGesture: (g) => sends.push(`end ${g.split(':')[0]}`) });
  const committed = new State<V>({ alpha: 1, color: 'red', sizes: { a: 1, b: 2 } });
  const visible = new State(true);
  const form: ParamsFormModel<typeof Params> = new ParamsFormModel(Params, committed.value, {
    transactions: {
      begin: (path) =>
        tx.begin<unknown>({
          key: `cell:1/${path}`,
          read: derive(committed, (v) => (v as Record<string, unknown>)[path]),
          send: async (value) => {
            sends.push(`${path}=${JSON.stringify(value)}`);
            committed.set({ ...committed.value, [path]: value });
            return { ok: true };
          },
        }),
    },
  });
  return { tx, committed, visible, form, sends };
}

describe('a form under edit (params §4)', () => {
  it('a settle shows the committed value: a write from elsewhere after the send is the row’s once released', async () => {
    const { form, committed, tx } = setup();
    form.begin('alpha');
    form.set('alpha', 0.5);
    await flush();
    // another source writes later, while the row is held: the owner loads it, the held row keeps 0.5
    committed.set({ ...committed.value, alpha: 0.9 });
    form.load({ ...committed.value });
    expect(form.values.value.alpha).toBe(0.5);
    form.commit('alpha');
    await tx.idle();
    await flush();
    expect(form.values.value.alpha).toBe(0.9);
  });

  it('a settle keeps the sent value while the owner’s read lands late (an async read, loaded after the step)', async () => {
    const tx = new Transactions({ endGesture: () => {} });
    // the owner's read: what it loaded last, behind the sends until its read lands
    const read = new State<V>({ alpha: 1, color: 'red', sizes: { a: 1, b: 2 } });
    let landed = (): void => {};
    const form: ParamsFormModel<typeof Params> = new ParamsFormModel(Params, read.value, {
      transactions: {
        begin: (path) =>
          tx.begin<unknown>({
            key: `late:${path}`,
            read: derive(read, (v) => (v as Record<string, unknown>)[path]),
            send: async (value) => {
              landed = () => read.set({ ...read.value, [path]: value });
              return { ok: true };
            },
          }),
      },
    });
    form.begin('alpha');
    form.set('alpha', 0.5);
    // the owner loads its (old) read while the row is held: its base, nothing from elsewhere
    form.load({ ...read.value });
    form.commit('alpha');
    await tx.idle();
    await flush();
    expect(form.values.value.alpha).toBe(0.5);
    landed();
    form.load({ ...read.value });
    expect(form.values.value.alpha).toBe(0.5);
  });

  it('a settle leaves a newer edit of the row alone (a second set sent meanwhile)', async () => {
    const { form, tx } = setup();
    form.set('alpha', 0.4);
    form.set('alpha', 0.3);
    await tx.idle();
    await flush();
    expect(form.values.value.alpha).toBe(0.3);
  });

  it('load during an open transaction leaves that path and loads the others; the untouched fields keep their identity', async () => {
    const { form, committed } = setup();
    const sizes = form.field('sizes');
    const sizesValue = sizes.value;
    const alpha = form.field('alpha');
    form.begin('alpha');
    form.set('alpha', 0.5);
    // the engine's read-back, made anew: the held path keeps the dragged value, the rest load in place
    form.load({ ...committed.value, alpha: 0.2, color: 'blue', sizes: { a: 1, b: 2 } });
    expect(form.values.value.alpha).toBe(0.5);
    expect(form.values.value.color).toBe('blue');
    expect(form.field('sizes')).toBe(sizes);
    expect(form.field('alpha')).toBe(alpha);
    expect(sizes.value).toBe(sizesValue);
    form.commit('alpha');
    await flush();
    form.load({ ...committed.value });
    expect(form.values.value.alpha).toBe(0.5);
    expect(sizes.value).toBe(sizesValue);
  });

  it('two consumers of one manager: a form’s drag and a non-form edit (an eye), each its key and its step', async () => {
    const { tx, form, sends, visible } = setup();
    form.begin('alpha');
    for (let i = 1; i <= 10; i++) form.set('alpha', i / 10);
    const eye = tx.edit(
      {
        key: 'cell:1/visible',
        read: visible,
        send: async (v) => {
          sends.push(`visible=${v}`);
          visible.set(v);
          return { ok: true };
        },
      },
      false,
    );
    expect(tx.pending.value).toBe(2);
    expect(tx.under('cell:1/').value).toBe(true);
    await eye;
    form.commit('alpha');
    await tx.idle();
    expect(visible.value).toBe(false);
    expect(sends.filter((s) => s.startsWith('alpha'))).toEqual(['alpha=0.1', 'alpha=1']);
    expect(sends.filter((s) => s.startsWith('end'))).toHaveLength(2);
    expect(tx.pending.value).toBe(0);
  });

  it('a set without a press is a one-shot transaction; a refusal is the field’s error, cleared by the next edit', async () => {
    const tx = new Transactions({ endGesture: () => {} });
    const committed = new State<V>({ alpha: 1, color: 'red', sizes: { a: 1, b: 2 } });
    let refuse = true;
    const form = new ParamsFormModel(Params, committed.value, {
      transactions: {
        begin: (path) =>
          tx.begin<unknown>({
            key: path,
            read: derive(committed, (v) => (v as Record<string, unknown>)[path]),
            send: async (value) => {
              if (refuse) return { ok: false, message: 'Not now.' };
              committed.set({ ...committed.value, [path]: value });
              return { ok: true };
            },
          }),
      },
    });
    form.set('color', 'blue');
    await tx.idle();
    await flush();
    expect(form.error('color').value).toBe('Not now.');
    // rolled back: the authoritative value shows
    expect(form.values.value.color).toBe('red');
    refuse = false;
    form.set('color', 'blue');
    expect(form.error('color').value).toBeUndefined();
    await tx.idle();
    expect(committed.value.color).toBe('blue');
  });

  it('a send refused mid-drag rolls back to base with no step; the rest of the drag is ignored until the release', async () => {
    const ends: string[] = [];
    const tx = new Transactions({ endGesture: (_g, o) => ends.push(o.discard ? 'discard' : 'step') });
    const committed = new State<V>({ alpha: 1, color: 'red', sizes: { a: 1, b: 2 } });
    const sends: number[] = [];
    let begun = 0;
    const form = new ParamsFormModel(Params, committed.value, {
      transactions: {
        begin: (path) => {
          begun++;
          return tx.begin<unknown>({
            key: path,
            read: derive(committed, (v) => (v as Record<string, unknown>)[path]),
            send: async (value) => {
              sends.push(value as number);
              // the second value is refused (the engine's)
              if (sends.length === 2) return { ok: false, message: 'No.' };
              committed.set({ ...committed.value, [path]: value });
              return { ok: true };
            },
          });
        },
      },
    });
    form.begin('alpha');
    form.set('alpha', 0.1);
    await flush();
    form.set('alpha', 0.2);
    await flush();
    await flush();
    // rolled back: base put back, no step, the field shows it, why beside it
    expect(sends).toEqual([0.1, 0.2, 1]);
    expect(ends).toEqual(['discard']);
    expect(form.values.value.alpha).toBe(1);
    expect(form.error('alpha').value).toBe('No.');
    // the pointer still down: the later frames are no edits of their own
    form.set('alpha', 0.3);
    form.set('alpha', 0.4);
    form.commit('alpha');
    await flush();
    expect(begun).toBe(1);
    expect(sends).toEqual([0.1, 0.2, 1]);
    expect(form.values.value.alpha).toBe(1);
    // the next press is a new edit
    form.begin('alpha');
    form.set('alpha', 0.5);
    form.commit('alpha');
    await tx.idle();
    expect(begun).toBe(2);
    expect(committed.value.alpha).toBe(0.5);
  });

  it('Undo during a drag cancels its transaction; the rest of the drag is ignored until the release', async () => {
    const { tx, form, sends, committed } = setup();
    form.begin('alpha');
    form.set('alpha', 0.4);
    await flush();
    await tx.cancelAll();
    expect(committed.value.alpha).toBe(1);
    const before = sends.length;
    form.set('alpha', 0.3);
    form.set('alpha', 0.2);
    form.commit('alpha');
    await flush();
    expect(sends.length).toBe(before);
    expect(tx.pending.value).toBe(0);
    expect(form.values.value.alpha).toBe(1);
  });
});
