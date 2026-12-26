/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import type { StructPluginInternals } from '../../../plugin.js';
import { testSecurityDefaults } from '../../../security/policy.js';
import { DefaultStructPluginSpec } from '../../../spec-default.js';
import { testStructPlugin } from '../../../testing.js';

// A load that writes a whole tree (`data.load-mvs`) deletes what is not in it, the focus's cells too, and clears the
// engine's focus. The structure is the same, so the focus stays and is drawn again (plugin › Focus).

const document = (color: string, structures = ['https://files.test/1cbs_full.bcif']) =>
  JSON.stringify({
    metadata: { version: '1', timestamp: '2026-01-01T00:00:00Z' },
    root: {
      kind: 'root',
      children: structures.map((url) => ({
        kind: 'download',
        params: { url },
        children: [
          {
            kind: 'parse',
            params: { format: 'bcif' },
            children: [
              {
                kind: 'structure',
                params: { type: 'model' },
                children: [
                  {
                    kind: 'component',
                    params: { selector: 'polymer' },
                    children: [
                      {
                        kind: 'representation',
                        params: { type: 'cartoon' },
                        children: [{ kind: 'color', params: { color } }],
                      },
                    ],
                  },
                ],
              },
            ],
          },
        ],
      })),
    },
  });

let p: StructPluginInternals;
beforeEach(async () => {
  p = (await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    fixtures: ['1cbs_full.bcif'],
    config: { security: { test: testSecurityDefaults({ hosts: ['files.test'] }) } },
  })) as StructPluginInternals;
  await load('red');
});
afterEach(() => p.dispose());

const load = async (color: string, structures?: string[]) => {
  const file = new File([document(color, structures)], 'a.mvsj');
  const r = await p.commands.run('data.load-mvs', { file } as never);
  if (!r.ok) throw new Error(r.message);
  await p.settle();
};
const REA = { select: { address: 'A 200' } };
const focus = async (target: object, options: object = {}) => {
  const r = await p.commands.run('focus.set', { target, ...options } as never);
  await p.settle();
  return r;
};
const engine = () => p.host.engine;
/** The atoms each of the focus's selections holds, by tag. */
const drawn = () => {
  const out: Record<string, number> = {};
  engine().state.data.cells.forEach((c) => {
    const tag = c.transform.tags?.find((t) => /^structure-focus-(target|surr)-sel$/.test(t));
    if (tag) out[tag] = (c.obj?.data as { elementCount: number } | undefined)?.elementCount ?? 0;
  });
  return out;
};

describe('the focus over a load that replaces the tree', () => {
  it('stays, drawn again as it was; another focus and a clear work after it', async () => {
    expect((await focus(REA)).ok).toBe(true);
    const before = drawn();
    expect(before['structure-focus-target-sel']).toBeGreaterThan(0);
    await load('blue');
    expect(p.models.focus.current.value?.label).toContain('REA');
    expect(engine().managers.structure.focus.current?.label).toContain('REA');
    expect(drawn()).toEqual(before);
    // the same again is still nothing to do, and true
    expect(await focus(REA)).toMatchObject({ ok: true });
    expect(drawn()).toEqual(before);
    await focus({ select: { address: 'A 10' } });
    expect(drawn()['structure-focus-target-sel']).toBeGreaterThan(0);
    expect(drawn()).not.toEqual(before);
    await p.commands.run('focus.clear', {});
    await p.settle();
    expect(engine().managers.structure.focus.current).toBeUndefined();
    await load('green');
    expect(p.models.focus.current.value).toBeUndefined();
    expect(engine().managers.structure.focus.current).toBeUndefined();
    expect(drawn()).toEqual({});
  });

  it('its structure gone with the load: nothing is focused, in the model and in the engine', async () => {
    await focus(REA);
    await load('blue', []);
    expect(p.models.focus.current.value).toBeUndefined();
    expect(engine().managers.structure.focus.current).toBeUndefined();
    expect(drawn()).toEqual({});
  });

  it('the selection, its marks and a hover work over it; a measurement deleted by it is gone and made again', async () => {
    const run = async (id: string, args: object) => {
      const r = await p.commands.run(id as never, args as never);
      if (!r.ok) throw new Error(`${id}: ${r.message}`);
      await p.settle();
      return r;
    };
    await run('selection.set', { target: REA });
    const atoms = () => p.models.selection.parts.value.size;
    expect(atoms()).toBe(1);
    const marked = () =>
      [...engine().managers.structure.selection.entries.values()].filter((e) => e.selection.elements.length).length;
    const marks = marked();
    await run('measurement.add', { kind: 'orientation', targets: [REA] });
    const cells = () =>
      [...engine().state.data.cells.values()].filter((c) => /measure|orientation/i.test(c.transform.transformer.id))
        .length;
    const made = cells();
    expect(made).toBeGreaterThan(0);
    await load('blue');
    expect([atoms(), marked()]).toEqual([1, marks]);
    expect(cells()).toBe(0);
    await run('measurement.add', { kind: 'orientation', targets: [REA] });
    expect(cells()).toBe(made);
    await run('selection.clear', {});
    expect(marked()).toBe(0);
    await run('selection.set', { target: REA });
    expect(marked()).toBe(marks);
    await run('highlight.set', { target: REA });
  });
});
