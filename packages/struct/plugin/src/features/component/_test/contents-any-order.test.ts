/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { load1cbs, type SceneTestPlugin, sceneFeatures, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { hiddenContentsOf } from '../../../models/scene.js';
import { QueryLanguages } from '../../../selection/languages.js';
import type { AddedWord } from '../../../selection/added-words.js';

// Contents hidden and shown again in any order (plugin › Scene › Visibility): what a component has is never lost, whatever
// overlaps, whatever its words say later, through undo and a session, also one opened where its words are not.

const made: SceneTestPlugin[] = [];
afterEach(async () => {
  for (const p of made.splice(0)) await p.dispose();
});
const plugin = async () => {
  const p = await sceneTestPlugin({ features: [...sceneFeatures(), QueryLanguages] });
  made.push(p);
  return p;
};
const words = (residue: number): AddedWord[] => [
  { name: 'mark1', about: 'x', values: [{ chain: 'A', residue, value: 1 }] },
  { name: 'site', about: 'x', select: `resi ${residue}-${residue + 1}` },
];
const Contents = [
  'ligand',
  'chain A',
  'resi 10',
  'resi 10 and name CA',
  'resi 9-11 and name CA+CB',
  'water',
  'mark1 > 0',
  'site and name N',
];
const Components = ['resi 10', 'mark1 > 0', 'site and name CA+N', 'resn REA+HOH', 'polymer and not site'];

const structureOf = (p: SceneTestPlugin) => p.models.scene.roots.value[0].id;
const componentsOf = (p: SceneTestPlugin) => p.models.scene.children(structureOf(p), 'components').value;
const hiddenOf = (p: SceneTestPlugin) => hiddenContentsOf(p.engine.state.data.cells.get(structureOf(p)));
/** What each component draws, and what a row's `@` is. */
const drawn = (p: SceneTestPlugin) =>
  componentsOf(p).map((c) => (p.engine.state.data.cells.get(c.id)!.obj?.data as Structure)?.elementCount ?? 0);
const own = (p: SceneTestPlugin) => componentsOf(p).map((c) => p.plugin.targets.resolve(`@${c.id}`).count.atoms);
const show = (p: SceneTestPlugin, target: unknown, visible: boolean) =>
  p.run('contents.set-visibility', { structure: structureOf(p), target, visible });

/** A small generator with a seed (mulberry32). */
const random = (seed: number) => () => {
  seed = (seed + 0x6d2b79f5) | 0;
  let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
  t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
  return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
};

async function walk(seed: number, steps: number) {
  const next = random(seed);
  const pick = <T>(list: readonly T[]) => list[Math.floor(next() * list.length)];
  let p = await plugin();
  await load1cbs(p.engine);
  await p.settle();
  await p.plugin.targets.addWords('page', words(10));
  let known = true;
  for (const target of Components) await p.run('component.add', { target });
  const all = drawn(p);
  expect(all.every((n) => n > 0)).toBe(true);
  const said: string[] = [];
  let undos = 0;
  for (let i = 0; i < steps; i++) {
    const at = next();
    if (at < 0.7) {
      const content = pick(known ? Contents : Contents.slice(0, 6));
      const visible = hiddenOf(p).some((h) => JSON.stringify(h.select).includes(JSON.stringify(content).slice(1, -1)));
      said.push(`${visible ? 'show' : 'hide'} ${content}`);
      if ((await show(p, content, visible)).changed) undos++;
    } else if (at < 0.8 && undos) {
      const before = drawn(p);
      said.push('undo');
      await p.run('history.undo');
      if (next() < 0.5) {
        said.push('redo');
        await p.run('history.redo');
        expect(drawn(p), said.join('; ')).toEqual(before);
      } else undos--;
    } else if (at < 0.9 && known) {
      const residue = pick([10, 20, 30]);
      said.push(`rows ${residue}`);
      await p.plugin.targets.addWords('page', words(residue));
    } else if (at >= 0.9) {
      const { data } = await p.run<{ bytes: Uint8Array }>('session.save', {});
      p = await plugin();
      known = next() < 0.5;
      said.push(`open ${known ? 'with' : 'without'} words`);
      if (known) await p.plugin.targets.addWords('page', words(20));
      await p.run('data.load-files', { files: [{ name: 's.molsx', bytes: data!.bytes }] });
      undos = 0;
    }
    expect(own(p), said.join('; ')).toEqual(all);
  }
  for (const h of hiddenOf(p)) await show(p, { select: h.select }, true);
  expect(hiddenOf(p)).toEqual([]);
  expect(drawn(p), said.join('; ')).toEqual(all);
}

describe('contents hidden and shown again', () => {
  it('an eye off and on gives back the atoms, no word needed', async () => {
    const p = await plugin();
    await load1cbs(p.engine);
    await p.settle();
    await p.run('component.add', { target: 'resi 10' });
    await show(p, 'resi 10 and name CA', false);
    expect(drawn(p).at(-1)).toBe(7);
    await show(p, 'resi 10 and name CA', true);
    expect(drawn(p).at(-1)).toBe(8);
  });

  it('a component’s own subtraction is not the eye’s', async () => {
    const p = await plugin();
    await load1cbs(p.engine);
    await p.settle();
    await p.plugin.targets.addWords('page', words(10));
    const { data } = await p.run<{ ref: string }>('component.add', { target: 'mark1 > 0' });
    await p.run('component.modify', { ref: data!.ref, by: 'subtract', target: 'resi 10 and name CA' });
    await p.plugin.targets.addWords('page', words(20));
    await show(p, 'resi 10 and name CA', false);
    await show(p, 'resi 10 and name CA', true);
    expect([drawn(p).at(-1), own(p).at(-1)]).toEqual([7, 7]);
  });

  it.each([1, 2, 3, 4])('in any order (%i)', (seed) => walk(seed, 14));
  it('in any order, more of them', { tags: ['medium'] }, async () => {
    for (let seed = 100; seed < 140; seed++) await walk(seed, 16);
  });
});
