/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { columnsAt } from '../../components/choices/choices.js';
import type { CommandInvocation } from '../invocation.js';
import { CommandManager } from '../manager.js';
import type { CommandDefinition, CommandFormat } from '../types.js';
import { paramField } from '../../forms/param-fields.js';

// The command menu's rows in the layer (commands §2.2, §3.5, §4.6): a format's second control, a long explanation,
// `not-found` against `invalid`, a failed run's hint and field; `Choices` columns by width (choices).

type Ctx = { strands: readonly string[] };

/** A target format: a keyword, a strand, or a query (with a language, the second control) that may match nothing. */
const target: CommandFormat<Ctx> = {
  hint: (_ctx, language) => `A strand, or a query${language ? ` in ${language}` : ''}`,
  control: (text) =>
    /\s/.test(text.trim())
      ? {
          label: 'Language',
          options: [
            ['pymol', 'PyMOL'],
            ['vmd', 'VMD'],
          ],
          default: 'pymol',
        }
      : undefined,
  check: (text, ctx, language) => {
    const t = text.trim();
    if (/\s/.test(t)) {
      if (t.includes('(')) return { ok: false, message: 'Unclosed “(”.', unreadable: true };
      const strand = /strand (\w)/.exec(t)?.[1];
      if (strand && !ctx.strands.includes(strand))
        return {
          ok: false,
          message: `Nothing matches “${t}”.`,
          hint: `Searched strands ${ctx.strands}.`,
          notFound: true,
        };
      return { ok: true, value: `${language ?? 'pymol'}:${t}` };
    }
    if (ctx.strands.includes(t)) return { ok: true, value: t };
    if (/^[A-Z]$/.test(t)) return { ok: false, message: `No strand ${t}.`, notFound: true };
    return { ok: false, message: `“${t}” is not a target.`, unreadable: true };
  },
  complete: (text, ctx, language) => {
    const t = text.trim();
    if (/\s/.test(t))
      return [
        {
          value: `${language ?? 'pymol'}:${t}`,
          label: t,
          detail: language ?? 'pymol',
          explanation: `${language ?? 'pymol'} reads it as:\n${t}`,
        },
      ];
    return ctx.strands.filter((c) => c.startsWith(t)).map((c) => ({ value: c, label: `Strand ${c}` }));
  },
};

function setup(run: CommandDefinition<Ctx>['run'] = (args) => ({ data: args })) {
  const manager = new CommandManager<Ctx>({
    readParam: paramField,
    context: new State<Ctx>({ strands: ['A', 'B'] }).asReadonly,
    formats: { get: (n) => (n === 'target' ? target : undefined) },
  });
  manager.register([
    {
      id: 'look.show',
      title: 'Show',
      category: 'Look',
      params: () => ({ target: PD.Text(''), size: PD.Numeric(1, { min: 0, max: 10 }) }),
      fields: { target: { format: 'target' } },
      run,
    },
  ]);
  const open = () => {
    const r = manager.open('look.show');
    if (r.kind !== 'form') throw new Error(r.kind);
    return r.invocation as CommandInvocation<Ctx>;
  };
  return { manager, open };
}

describe("a format's second control (commands §2.2)", () => {
  it('shows only while it applies to the text, and the format reads the field by the value picked', () => {
    const { open } = setup();
    const inv = open();
    inv.type('A');
    expect(inv.control.value).toBeUndefined();
    inv.type('strand A');
    expect(inv.control.value).toMatchObject({ field: 'target', label: 'Language', value: 'pymol' });
    expect(inv.choices.value?.items[0]).toMatchObject({ value: 'pymol:strand A', detail: 'pymol' });
    expect(inv.choices.value?.hint).toBe('A strand, or a query');

    expect(inv.setControl('vmd')).toBe(true);
    expect(inv.control.value?.value).toBe('vmd');
    expect(inv.choices.value?.items[0]).toMatchObject({ value: 'vmd:strand A', detail: 'vmd' });
    expect(inv.choices.value?.hint).toBe('A strand, or a query in vmd');
    expect(inv.setControl('jmol')).toBe(false);
  });

  it('the run gets what the format read by the control', async () => {
    const { manager, open } = setup();
    const inv = open();
    inv.type('strand B');
    inv.setControl('vmd');
    inv.accept();
    inv.set('size', 2);
    let got: unknown;
    manager.outcomes.subscribe((o) => {
      if (o.kind === 'done') got = o.result.data;
    });
    await inv.confirm();
    expect(got).toMatchObject({ target: 'vmd:strand B' });
  });
});

describe('a long explanation (commands §2.2)', () => {
  it("a completion's explanation reaches the choices whole", () => {
    const inv = setup().open();
    inv.type('strand A');
    expect(inv.choices.value?.items[0]?.explanation).toBe('pymol reads it as:\nstrand A');
  });
});

describe('not-found against invalid (commands §2.2, §4.6)', () => {
  it('in the sentence: a text that reads but names nothing is a not-found error; one that does not read is not', () => {
    const inv = setup().open();
    inv.type('Z');
    inv.accept();
    expect(inv.state.value.error).toMatchObject({ field: 'target', message: 'No strand Z.', kind: 'not-found' });
    inv.type('what?');
    inv.accept();
    expect(inv.state.value.error).toMatchObject({ field: 'target', message: '“what?” is not a target.' });
    expect(inv.state.value.error?.kind).toBeUndefined();
  });

  it("a host's run: not-found with its field and hint, invalid otherwise", async () => {
    const { manager } = setup();
    expect(await manager.run('look.show', { target: 'strand Z' })).toMatchObject({
      ok: false,
      code: 'not-found',
      field: 'target',
      hint: 'Searched strands A,B.',
    });
    expect(await manager.run('look.show', { target: 'what?' })).toMatchObject({
      ok: false,
      code: 'invalid',
      field: 'target',
    });
    expect(await manager.run('nothing.here')).toMatchObject({ ok: false, code: 'not-found' });
  });
});

describe("a failed run's hint and field (commands §3.5, EC-8)", () => {
  const fail = () => {
    throw Object.assign(new Error('Too large.'), { code: 'app.too-large', hint: 'Try 4 or less.', field: 'size' });
  };

  it('the sentence stays with the message and the hint; the caret goes to the field it names', async () => {
    const inv = setup(fail).open();
    inv.type('A');
    inv.accept();
    inv.set('size', 8);
    await inv.confirm();
    const s = inv.state.value;
    expect(s.status).toBe('editing');
    expect(s.error).toEqual({ message: 'Too large.', hint: 'Try 4 or less.', field: 'size' });
    expect(s.field).toBe('size');
    expect(s.values.target).toBe('A');
  });

  it("a field it does not have is left out; the host's run carries both", async () => {
    const inv = setup(() => {
      throw Object.assign(new Error('No.'), { field: 'nowhere', hint: 'Later.' });
    }).open();
    inv.type('A');
    inv.accept();
    inv.set('size', 8);
    await inv.confirm();
    expect(inv.state.value.error).toEqual({ message: 'No.', hint: 'Later.' });
    expect(await setup(fail).manager.run('look.show', { target: 'A' })).toMatchObject({
      ok: false,
      code: 'failed',
      message: 'Too large.',
      hint: 'Try 4 or less.',
      field: 'size',
      detail: { code: 'app.too-large' },
    });
  });
});

describe('Choices columns by width (choices)', () => {
  it('a count as it is; steps, the last the width reaches, else the first', () => {
    expect(columnsAt(4, 100)).toBe(4);
    const steps = [
      [0, 2],
      [360, 4],
    ] as const;
    expect(columnsAt(steps, 0)).toBe(2);
    expect(columnsAt(steps, 359)).toBe(2);
    expect(columnsAt(steps, 360)).toBe(4);
    expect(columnsAt(steps, 1200)).toBe(4);
    expect(columnsAt([[200, 3]], 100)).toBe(3);
  });
});

describe('a free value with a format (commands §2)', () => {
  it('reads inline as its text; without a format it is an option', () => {
    const manager = new CommandManager<Ctx>({
      readParam: paramField,
      context: new State<Ctx>({ strands: ['A'] }).asReadonly,
      formats: { get: (n) => (n === 'target' ? target : undefined) },
    });
    manager.register([
      {
        id: 'look.focus',
        title: 'Focus',
        category: 'Look',
        params: () => ({ target: PD.Value<unknown>('A'), extra: PD.Value<unknown>({}) }),
        fields: { target: { format: 'target' } },
        run: () => ({}),
      },
    ]);
    const r = manager.open('look.focus');
    if (r.kind !== 'form') throw new Error(r.kind);
    expect(r.invocation.state.value.fields.map((f) => [f.id, f.kind, f.format])).toEqual([
      ['target', 'text', 'target'],
    ]);
    expect(r.invocation.state.value.formOnly).toEqual(['extra']);
    manager.retire();
  });
});

describe('the last check (commands §3.5)', () => {
  /** Rewrites `strand X` to `#X` with its language; `#X` alone does not read (an output that is not re-read). */
  const rewriting: CommandFormat<Ctx> = {
    control: () => ({
      label: 'Language',
      options: [
        ['pymol', 'PyMOL'],
        ['vmd', 'VMD'],
      ],
      default: 'pymol',
    }),
    check: (text, _ctx, language) => {
      if (text.startsWith('#')) return { ok: false, message: 'Not a target.' };
      return { ok: true, value: `#${language ?? 'pymol'}/${text}` };
    },
    complete: () => [],
  };
  /** A format whose output reads back as itself: `a 12` → `A:12`. */
  const canonical: CommandFormat<Ctx> = {
    check: (text) => {
      const m = /^([a-z])[ :](\d+)$/i.exec(text.trim());
      return m ? { ok: true, value: `${m[1]!.toUpperCase()}:${m[2]}` } : { ok: false, message: 'No.' };
    },
    complete: () => [],
  };
  const make = (format: CommandFormat<Ctx>) => {
    const manager = new CommandManager<Ctx>({
      readParam: paramField,
      context: new State<Ctx>({ strands: ['A'] }).asReadonly,
      formats: { get: () => format },
    });
    manager.register([
      {
        id: 'look.pick',
        title: 'Pick',
        category: 'Look',
        params: () => ({ target: PD.Text('') }),
        fields: { target: { format: 'f' } },
        run: (args) => ({ data: args.target }),
      },
    ]);
    return manager;
  };

  it('reads the text as typed with the control picked, not the value a format rewrote it into', async () => {
    const manager = make(rewriting);
    const r = manager.open('look.pick');
    if (r.kind !== 'form') throw new Error(r.kind);
    r.invocation.type('strand B');
    r.invocation.setControl('vmd');
    let got: unknown;
    manager.outcomes.subscribe((o) => {
      if (o.kind === 'done') got = o.result.data;
    });
    await r.invocation.enter();
    expect(r.invocation.state.value.error).toBeUndefined();
    expect(got).toBe('#vmd/strand B');
  });

  it("a host's run with a format's own output passes the check", async () => {
    const manager = make(canonical);
    const r = manager.open('look.pick');
    if (r.kind !== 'form') throw new Error(r.kind);
    r.invocation.type('a 12');
    r.invocation.accept();
    const value = r.invocation.state.value.values.target as string;
    expect(value).toBe('A:12');
    manager.close();
    expect(await manager.run('look.pick', { target: value })).toMatchObject({ ok: true, value: 'A:12' });
  });
});
