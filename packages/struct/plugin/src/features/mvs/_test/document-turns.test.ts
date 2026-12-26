/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Zip } from '@molstar/core/util/zip/zip';
import { CreateGroup } from '@molstar/engine/state/transforms/misc/group';
import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import type { QueryTurns } from '@molstar/model/model/structure';
import { itWithin, isBounded } from '@molstar/test-harness/timing';
import { afterEach, describe, expect, it } from 'vitest';
import { Bcif, mvsj } from '../../../_test/cued-assets.js';
import { type DocumentPlugin, documentPlugin, part, structure } from './document-kit.js';

// (plugin › Security › Bounds, The page's turns) a document whose queries ask much makes room for the page between them:
// it says how far it is, and a stop is answered there, the former scene back.

let q: DocumentPlugin | undefined;
afterEach(async () => {
  await q?.p.dispose();
  q = undefined;
});

const { rel, logic, str, type } = MS.core;
const id = MS.ammp('id');
/** Some 3M steps for a thousand atoms: about 50 ms. */
const heavy = (i: number) => logic.and(Array.from({ length: 1000 }, (_, k) => rel.neq([id, 1e7 + i * 1000 + k])));
const light = (i: number) => logic.or([rel.eq([id, i + 5]), rel.gr([type.str([id]), 'x'])]);
/** Another text of each atom, for a pattern that goes back over it: some millions of steps for a ribosome. */
const hostile = (i: number) => str.match([MS.re(`x.*${i}y`), str.concat(['x', type.str([id])])]);
const asked = (test: unknown) => ({
  kind: 'component',
  params: { selector: { molql: MS.struct.generator.atomGroups({ 'atom-test': test as never }) } },
  children: [{ kind: 'representation', params: { type: 'spacefill' } }],
});
const parts = (count: number, of: (i: number) => unknown) => Array.from({ length: count }, (_, i) => asked(of(i)));

/** The longest the page waited, from now to the returned call (ms). */
function holds() {
  let last = performance.now();
  let longest = 0;
  let isOn = true;
  const look = () => {
    const at = performance.now();
    longest = Math.max(longest, at - last);
    last = at;
    if (isOn) setImmediate(look);
  };
  setImmediate(look);
  return () => {
    look();
    isOn = false;
    return longest;
  };
}
const scene = (d: DocumentPlugin) =>
  [...d.data.cells].map(([ref, c]) => [ref, c.transform.transformer.id, JSON.stringify(c.transform.params), c.status]);
/** The load's row as it goes. */
function told(d: DocumentPlugin, hears: (p: { current: number; max: number }) => void) {
  const { tasks } = d.p.models;
  return tasks.list.listen(() => {
    for (const { progress } of tasks.list.value) {
      const p = progress as { current: number; max: number; label?: string } | 'indeterminate' | undefined;
      if (p && p !== 'indeterminate' && p.label === 'Building' && p.max > 0) hears(p);
    }
  });
}

describe('a document whose queries ask much', () => {
  it('says how far it is; a stop meanwhile leaves the former scene, and the next load is whole', async () => {
    q = await documentPlugin();
    await q.say(mvsj(structure(Bcif, [part(1)])));
    const before = scene(q);
    const stop = new AbortController();
    const far: number[] = [];
    const end = told(q, ({ current, max }) => {
      expect(current).toBeLessThan(max);
      far.push(current);
      if (far.length === 3) stop.abort();
    });
    const much = mvsj(structure(Bcif, [...parts(20, heavy), part(2)]));
    const r = await q.send(much, {}, { signal: stop.signal });
    end();
    expect(r).toMatchObject({ ok: false, code: 'aborted' });
    expect(Math.max(...far)).toBeLessThan(12);
    expect(far).toEqual([...far].sort((a, b) => a - b));
    await q.p.settle();
    expect(scene(q)).toEqual(before);
    expect(q.p.models.history.steps.value).toHaveLength(1);
    const whole = await q.say(mvsj(structure(Bcif, [...parts(3, heavy), part(2)])));
    expect(whole.issues).toEqual([]);
    expect(q.cells('structure-representation-3d')).toHaveLength(4);
  });

  it('is made as in one go: its cells in the same order, and what is asked meanwhile comes after it', async () => {
    const orders: string[][] = [];
    for (const isInTurns of [true, false]) {
      const d = (q = await documentPlugin());
      const { engine } = d.p.host;
      const { queryWork } = engine;
      let edit: Promise<unknown> | undefined;
      // (due at every place where one can be taken)
      Object.defineProperty((queryWork as unknown as { turns: QueryTurns }).turns, 'isDue', {
        get: () => true,
        set() {},
      });
      let turns = 0;
      queryWork.told = () => void turns++;
      const heard: string[] = [];
      const { cell, object } = d.data.events;
      const nameOf = (o: { ref: string }) => {
        const { params, transformer } = d.data.cells.get(o.ref)!.transform;
        return `${transformer.id} ${JSON.stringify(params)}`;
      };
      const subs = [
        cell.stateUpdated.subscribe((o) => {
          const name = nameOf(o);
          heard.push(`${o.cell.status} ${name}`);
          // (an edit asked for while the queries run)
          if (!edit && name.includes('structure-component'))
            edit = engine.build().toRoot().apply(CreateGroup, { label: 'Edit' }).commit();
        }),
        object.created.subscribe((o) => heard.push(`created ${nameOf(o)}`)),
        object.updated.subscribe((o) => heard.push(`updated ${nameOf(o)}`)),
      ];
      const load = () => d.send(mvsj(structure(Bcif, [...parts(4, light), part(2)])));
      expect(await (isInTurns ? load() : queryWork.asFrame(load))).toMatchObject({ ok: true });
      await edit;
      await d.p.settle();
      if (isInTurns) expect(turns).toBeGreaterThan(1000);
      else expect(turns).toBe(0);
      for (const s of subs) s.unsubscribe();
      orders.push(heard);
      if (isInTurns) await d.p.dispose();
    }
    expect(orders[0].length).toBeGreaterThan(20);
    expect(orders[0]).toEqual(orders[1]);
    // the edit after all of the document's
    const [edit, last] = ['Edit', 'structure-representation'].map((n) => orders[0].findIndex((h) => h.includes(n)));
    expect(edit).toBeGreaterThan(last);
  });
});

/** An archive of `index` and a structure of so many atoms, of 4V6X's size: its chains one beside another. */
async function ribosome(children: object[]) {
  const [chains, residues] = [55, 360];
  const names = ['N', 'CA', 'C', 'O', 'CB', 'CG', 'CD', 'CE', 'NZ', 'OXT', 'CD1', 'CD2'];
  const out = ['data_MADE', 'loop_', '_entity.id', '_entity.type'];
  for (let c = 1; c <= chains; c++) out.push(`${c} polymer`);
  out.push('loop_');
  for (const f of ['id', 'type_symbol', 'label_atom_id', 'label_comp_id', 'label_asym_id', 'label_entity_id'])
    out.push(`_atom_site.${f}`);
  for (const f of ['label_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z']) out.push(`_atom_site.${f}`);
  let n = 0;
  for (let c = 1; c <= chains; c++)
    for (let r = 1; r <= residues; r++)
      for (let a = 0; a < names.length; a++)
        out.push(`${++n} ${names[a][0]} ${names[a]} LEU C${c} ${c} ${r} ${a % 4}.0 ${r * 4}.0 ${c * 9 + (a >> 2)}.0`);
  const bytes = (text: string) => new TextEncoder().encode(text);
  const index = mvsj(structure('made.cif', children));
  const files = { 'index.mvsj': bytes(index), 'made.cif': bytes(`${out.join('\n')}\n`) };
  return new Uint8Array(await Zip(files as never).run());
}

describe('a thousand hostile queries over a ribosome', { tags: ['medium'] }, () => {
  itWithin(
    'hold the page for a quarter of a second at the most, and are stopped within it',
    async (within) => {
      q = await documentPlugin();
      await q.say(mvsj(structure(Bcif, [part(1)])));
      const before = scene(q);
      const data = await ribosome(parts(1000, hostile));
      const stop = new AbortController();
      let longest: (() => number) | undefined;
      let stopped = 0;
      let turns = 0;
      const end = told(q, () => {
        longest ??= holds();
        if (++turns !== 40) return;
        stopped = performance.now();
        stop.abort();
      });
      const answer = await q.send(data, { readAs: undefined }, { signal: stop.signal, origin: 'host' });
      const took = performance.now() - stopped;
      const held = longest!();
      end();
      expect(answer).toMatchObject({ ok: false, code: 'aborted' });
      if (isBounded(within)) {
        expect(held).toBeLessThan(250);
        expect(took).toBeLessThan(250);
      }
      await q.p.settle();
      expect(scene(q)).toEqual(before);
    },
    120_000,
  );
});
