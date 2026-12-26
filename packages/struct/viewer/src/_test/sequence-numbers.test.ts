/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The author's numbers in the band's description (plugin › Sequence, Numbers): what Seq* says of a residue names both
// numbers where they differ; insertion codes, a gap, a jump and negative numbers as the file has them.

import { readFileSync } from 'node:fs';
import type { SeqViewer } from '@molstar/seq-viewer';
import { describerFor } from '@molstar/seq-viewer/describe';
import { afterEach, describe, expect, it } from 'vitest';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';

const Examples = new URL('../../../../../data/examples/', import.meta.url);
let p: StructPlugin | undefined;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});

/** The band of a file, drawn; `config` the app's. */
async function bandOf(name: string, edit: (text: string) => string = (t) => t, config = {}) {
  p = await testStructPlugin({ features: DefaultStructPluginSpec().features, replace: true, config });
  const raw = readFileSync(new URL(name, Examples));
  const bytes = name.endsWith('.cif') ? new TextEncoder().encode(edit(raw.toString())) : new Uint8Array(raw);
  const r = await p.commands.run('data.load-files', { files: [{ name, bytes }] });
  if (!r.ok) throw new Error(r.message);
  await p.settle();
  await p.commands.run('sequence.show', { structure: r.value.structures[0] });
  await p.settle();
  const v = p.models.sequence.current!;
  v.resize(600);
  await v.settle();
  v.draw();
  return v;
}

/** The first chain's ticks, drawn or not, as `position:label`. */
function ticksOf(v: SeqViewer): string[] {
  v.draw();
  for (const layers of v.frame!.layout.sections[0].lays)
    for (const l of layers ?? []) {
      const lay = l.lay as unknown as {
        n: number;
        x: ArrayLike<number>;
        labels?: string[];
        major?: unknown;
        axis: { positionAt(x: number): number };
      };
      if (!lay.major || !lay.labels) continue;
      return Array.from({ length: lay.n }, (_, i) => `${lay.axis.positionAt(lay.x[i])}:${lay.labels![i]}`);
    }
  throw new Error('no ruler');
}

/** What Seq* says at a position of the first chain, as a screen reader hears it. */
async function wordsOf(name: string, edit?: (text: string) => string) {
  const v = await bandOf(name, edit);
  const { spec, store, addresses, view } = v;
  const words = describerFor({ spec, store, addresses, view, layout: () => v.frame?.layout });
  const s = view.resolved.value!.sections[0];
  const { system } = s.blocks![0].axis;
  return (position: number) => words.text({ section: s.address, system, position }).split(', ')[1];
}

it('an offset: both numbers of a residue; one not modeled has none of the author’s', async () => {
  const say = await wordsOf('2ocj.bcif');
  expect(say(42)).toBe('A 43 (author 136)');
  expect(say(0)).toBe('A 1');
});

it('insertion codes; the same number once', async () => {
  const say = await wordsOf('ins1.cif');
  expect([0, 2, 3, 4, 5].map(say)).toEqual([
    'A 1 (author 50)',
    'A 3 (author 52)',
    'A 4 (author 52A)',
    'A 5 (author 52B)',
    'A 6 (author 53)',
  ]);
  await p!.dispose();
  const same = await wordsOf('1cbs_full.bcif');
  expect(same(41)).toBe('A 42');
});

/** The nine residues numbered as an expression tag and a deletion number them. */
const Renumbered = [-3, -2, -1, 1, 2, 3, 40, 41, 42];
function renumbered(t: string): string {
  const [head, rows] = [t.slice(0, t.indexOf('_atom_site.')), t.slice(t.indexOf('_atom_site.'))];
  const names = [...rows.matchAll(/^_atom_site\.(\S+)/gm)].map((m) => m[1]);
  const [seq, auth, ins] = ['label_seq_id', 'auth_seq_id', 'pdbx_PDB_ins_code'].map((n) => names.indexOf(n));
  return (
    head +
    rows.replace(/^(ATOM|HETATM).*$/gm, (row) => {
      const f = row.trim().split(/\s+/);
      f[auth] = `${Renumbered[Number(f[seq]) - 1]}`;
      f[ins] = '?';
      return f.join(' ');
    })
  );
}

it('negative numbers, zero passed over, and a jump', async () => {
  const say = await wordsOf('ins1.cif', renumbered);
  expect([0, 2, 3, 5, 6].map(say)).toEqual([
    'A 1 (author -3)',
    'A 3 (author -1)',
    'A 4 (author 1)',
    'A 6 (author 3)',
    'A 7 (author 40)',
  ]);
});

describe('the ruler by the author’s numbers', () => {
  const author = () => p!.commands.run('sequence.set-numbering', { numbering: 'auth' });

  it('an offset: a tick over the residue of its number, none where the file gives no number; back at once', async () => {
    const v = await bandOf('2ocj.bcif');
    const before = ticksOf(v);
    expect(before[0]).toMatch(/^(\d+):\d+$/);
    for (const t of before) expect(Number(t.split(':')[0]) + 1).toBe(Number(t.split(':')[1]));
    expect((await author()).ok).toBe(true);
    const ticks = ticksOf(v);
    expect(ticks.length).toBeGreaterThan(3);
    // 2OCJ's author counts 93 on
    for (const t of ticks) expect(Number(t.split(':')[0]) + 94).toBe(Number(t.split(':')[1]));
    await p!.commands.run('sequence.set-numbering', { numbering: 'label' });
    expect(ticksOf(v)).toEqual(before);
  });

  it('insertion codes have no tick; negative numbers and a jump each over their own residue', async () => {
    const v = await bandOf('ins1.cif');
    await author();
    const inserted = ticksOf(v);
    expect(inserted.length).toBeGreaterThan(0);
    for (const t of inserted) expect(t).toMatch(/^\d+:-?\d+$/);
    await p!.dispose();
    const w = await bandOf('ins1.cif', renumbered);
    await author();
    const ticks = ticksOf(w);
    expect(ticks.length).toBeGreaterThan(0);
    for (const t of ticks) {
      const [position, label] = t.split(':');
      expect(label).toBe(`${Renumbered[Number(position)]}`);
    }
  });

  it('an app’s default; never an undo step, never in a snapshot', async () => {
    const v = await bandOf('2ocj.bcif', undefined, { sequence: { numbering: 'auth' } });
    const ticks = ticksOf(v);
    expect(Number(ticks[0].split(':')[1])).toBeGreaterThan(93);
    // the ruler's state is the view's: the document does not know it changed
    const steps = p!.models.history.steps.value.length;
    const before = JSON.stringify(p!.host.engine.state.data.getSnapshot());
    expect(before).not.toContain('numbering');
    await p!.commands.run('sequence.set-numbering', { numbering: 'label' });
    expect(p!.models.history.steps.value.length).toBe(steps);
    expect(JSON.stringify(p!.host.engine.state.data.getSnapshot())).toBe(before);
  });
});
