/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Lists of an address (plugin › Targets › Resolution, Addresses): a bare number after a chain's residues is that chain's,
// a part that selects nothing is told, and what is printed reads back to the same atoms. No DOM.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { TargetFormat } from '../../commands/menu-formats.js';
import type { StructCommand } from '../../commands/types.js';
import type { StructFeature } from '../../spec.js';
import type { LoadResult } from '../../load/types.js';
import type { StructPlugin } from '../../plugin.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { testStructPlugin } from '../../testing.js';
import { parseAddress, printAddress } from '../address.js';
import type { TargetInput } from '../types.js';
import { fakeFont } from './font.js';
import { numberedCif } from './numbered.js';

/** A command nobody here knows, its target under a name of its own. */
const own: StructFeature = {
  id: 'test',
  title: 'Test',
  commands: () => [
    {
      id: 'test.own',
      title: 'Own',
      effect: 'view',
      params: () => ({ on: PD.Value<TargetInput>(''), label: PD.Text('') }),
      run: async (a: { on: string }) => ({ data: p.targets.resolveLoci(a.on).key }),
    } as unknown as StructCommand,
  ],
};

beforeAll(fakeFont);
afterAll(() => {
  setCanvasModule(undefined as never);
  clearFontAtlasCache();
});

let p: StructPlugin;
let structure: string;
beforeAll(async () => {
  p = await testStructPlugin({ features: [...DefaultStructPluginSpec().features!, own], replace: true });
  const chains = [
    { label: 'A', residues: 30 },
    { label: 'B', residues: 30, number: (i: number) => i + 100 },
    // numbers below 1, and a chain named by a digit
    { label: '1', residues: 12, number: (i: number) => i - 5 },
  ];
  const data = numberedCif({ chains, assemblies: { 1: [1, 2] } });
  const r = await p.commands.run('data.load-data', { data, format: 'mmcif' } as never);
  if (!r.ok) throw new Error(r.message);
  await p.settle();
  structure = (r.value as LoadResult).structures[0];
});
afterAll(() => p.dispose());

const atoms = (text: string) => {
  const out: string[] = [];
  for (const l of p.targets.resolveLoci(text).loci.values())
    StructureElement.Loci.forEachLocation(l, (x) => void out.push(`${x.unit.id}/${x.element}`));
  return out.sort();
};
const say = async (target: string, id = 'selection.set') => {
  const r = await p.commands.run(id as never, { target } as never);
  return r.message;
};

describe('a bare number after a chain’s residues', () => {
  it.each([
    ['B:110,115,120', 'B:110, B:115, B:120'],
    ['B:110-112, 115', 'B:110-112, B:115'],
    ['B:110, 115-117', 'B:110, B:115-117'],
    ['B:110, 115–117', 'B:110, B:115-117'],
    ['B 110, 115', 'B:110, B:115'],
    ['B:110.CA, 115.CA', 'B:110.CA, B:115.CA'],
    ['B:110, 115, A:5, 7', 'B:110, B:115, A:5, A:7'],
    ['1:-4, -2, 0-2', '1:-4, 1:-2, 1:0-2'],
    ['label:B:10, 15', 'label:B:10, B:15'],
  ])('%s is %s', (text, full) => {
    const read = parseAddress(text)!;
    expect(read.items).toEqual(parseAddress(full)!.items);
    expect(atoms(text)).toEqual(atoms(full));
    expect(atoms(text).length).toBeGreaterThan(0);
    // as it is kept and printed: the same
    expect(atoms(p.targets.print(p.targets.read(text))!)).toEqual(atoms(full));
    expect(atoms(p.targets.addressOf(text)!)).toEqual(atoms(full));
  });

  it('of the copy named before it', () => {
    const copy = p.models.scene.structureData(structure)!.units.at(-1)!.conformation.operator.instanceId;
    expect(atoms(`B (${copy}):110, 115`)).toEqual(atoms(`B (${copy}):110, B (${copy}):115`));
  });

  it('with no residues of a chain before it: an entity', () => {
    expect(parseAddress('2')!.items).toEqual([{ entity: '2' }]);
    expect(parseAddress('2, 3')!.items).toEqual([{ entity: '2' }, { entity: '3' }]);
    expect(parseAddress('A, 2')!.items).toEqual([{ chain: 'A' }, { entity: '2' }]);
    expect(parseAddress('2, B:110')!.items[0]).toEqual({ entity: '2' });
    // a range alone is no address
    expect(parseAddress('110-112')).toBeUndefined();
    expect(parseAddress('A, 110-112')).toBeUndefined();
  });
});

it('a part that selects nothing is told, by the selection, the focus and the field', async () => {
  expect(await say('A:5, B:110')).not.toMatch(/nothing/);
  expect(await say('B:110, 248, 273')).toMatch(/^6 atoms selected.*; B:248 and B:273 select nothing$/);
  expect(await say('A, 248')).toMatch(/^180 atoms selected.*; 248 selects nothing$/);
  expect(await say('label:B:10, 99')).toMatch(/^6 atoms selected.*; label:B:99 selects nothing$/);
  expect(await say('A:5, 77', 'focus.set')).toMatch(/^Focused.*; A:77 selects nothing$/);
  expect(await say('A:77, 78')).toMatch(/^'A:77, 78' selects nothing in the structure/);
  const rows = TargetFormat.complete('A, 248', p.commands.context.value);
  expect(rows[0]).toMatchObject({
    value: 'A, 248',
    detail: expect.stringMatching(/^248 selects nothing · 60 residues/),
  });
});

describe('a part that selects nothing, in any command with a target', () => {
  const run = (id: string, args: object, options?: object) =>
    p.commands.run(id as never, args as never, options as never) as Promise<{ ok: boolean; message?: string }>;
  const logged = () => p.models.log.entries.value.filter((e) => e.code === 'struct.target.part-nothing');

  it.each([
    ['representation.color', { target: 'B:110, 248', color: 'red' }],
    ['component.add', { target: 'B:110, 248' }],
    ['component.add', { target: { select: { address: 'B:110, 248' } } }],
    ['camera.frame', { target: 'B:110, 248' }],
    ['measurement.add-label', { target: 'B:110, 248' }],
    ['measurement.add-distance', { a: 'A:5', b: 'B:110, 248' }],
    ['measurement.add', { kind: 'distance', targets: ['A:5', 'B:110, 248'] }],
  ])('%s says it once, in its answer', async (id, args) => {
    const before = logged().length;
    const r = await run(id, args);
    expect(r.message).toMatch(/[^;]; B:248 selects nothing$/);
    expect(r.ok).toBe(true);
    expect(logged()).toHaveLength(before);
  });

  it('a command of another’s own says it for nothing; a text that is no target is not read as one', async () => {
    expect((await run('test.own', { on: 'B:110, 248', label: '' })).message).toBe('Own; B:248 selects nothing');
    expect((await run('test.own', { on: 'A:5', label: 'B:110, 248' })).message).toBeUndefined();
  });

  it('an app’s, a file’s or a step’s own: in the Log, once', async () => {
    for (const origin of ['host', 'file', 'script']) {
      const before = logged().length;
      const r = await run('selection.set', { target: 'B:110, 248' }, { origin });
      expect(r.ok && r.message).not.toMatch(/nothing/);
      expect(logged().slice(before)).toMatchObject([
        { code: 'struct.target.part-nothing', text: 'Select; B:248 selects nothing', kind: 'warning' },
      ]);
    }
    const before = logged().length;
    await p.commands.group('Two', async (g) => {
      await g.run('selection.set' as never, { target: 'B:110, 273' } as never);
    });
    expect(logged()).toHaveLength(before + 1);
  });
});

it('every address printed reads back to its atoms', () => {
  const s = p.models.scene.structureData(structure)!;
  let seed = 7;
  const next = (n: number) => {
    seed = (Math.imul(seed, 1103515245) + 12345) & 0x7fffffff;
    return (seed >>> 8) % n;
  };
  for (let k = 0; k < 150; k++) {
    const elements = s.units
      .filter(() => next(2))
      .map((unit) => {
        const of = 1 + next(12);
        const whole = next(2);
        const at = new Set<number>();
        for (let i = 0; i < of; i++) {
          const e = next(unit.elements.length);
          for (const x of whole ? [e - (e % 3), e - (e % 3) + 1, e - (e % 3) + 2] : [e]) at.add(x);
        }
        return { unit, indices: Int32Array.from([...at].sort((a, b) => a - b)) as never };
      });
    if (!elements.length) continue;
    const loci = StructureElement.Loci(s, elements);
    const is: string[] = [];
    StructureElement.Loci.forEachLocation(loci, (x) => void is.push(`${x.unit.id}/${x.element}`));
    for (const numbering of ['auth', 'label'] as const) {
      const text = printAddress(loci, 1000, { numbering, copies: true })!;
      const full = numbering === 'label' ? `label:${text}` : text;
      expect(atoms(full), full).toEqual(is.sort());
      // written short, a chain's name once for the residues that follow it: the same
      const parts = text.split(', ');
      const short = parts.map((x, i) => {
        const [chain, residue] = x.split(':');
        return i && parts[i - 1].split(':')[0] === chain ? residue : x;
      });
      const brief = `${numbering === 'label' ? 'label:' : ''}${short.join(',')}`;
      expect(atoms(brief), brief).toEqual(is);
    }
  }
});
