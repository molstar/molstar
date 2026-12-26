/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { Bcif, Crn, CuedAssets, mvsj, structureNode } from '../../_test/cued-assets.js';
import { testSecurityDefaults } from '../../security/policy.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { sceneDisplayLabels } from '../scene-labels.js';
import { exampleCif, type SceneTestPlugin, sceneTestPlugin } from './scene-fixture.js';

// The rule of the structures' numbers (plugin › Scene › Numbers) under random runs: after each step no number is there
// twice, none has moved, and one made again in place of another has that one's.

const made: SceneTestPlugin[] = [];
afterEach(() => disposeAll());
const plugin = async () => {
  const p = await sceneTestPlugin({
    features: [...DefaultStructPluginSpec().features],
    config: { security: { test: testSecurityDefaults({ hosts: ['files.test'] }) } } as never,
    assets: () => ({ manager: new CuedAssets() }),
  });
  made.push(p);
  return p;
};
const disposeAll = async () => {
  for (const p of made.splice(0)) await p.dispose();
};

type Numbers = Record<string, string>;
const numbersOf = (p: SceneTestPlugin): Numbers =>
  Object.fromEntries(
    p.models.scene.roots.value
      .filter((n) => n.kind === 'structure')
      .map((n) => [n.id, p.models.scene.numberOf(n.id) ?? 'none']),
  );
const namesOf = (p: SceneTestPlugin) => new Map(p.models.scene.roots.value.map((n) => [n.id, n.label]));
const Models = { '1cbs_updated.cif': 1, '1grm_updated.cif': 5 } as const;
const load = async (p: SceneTestPlugin, name: keyof typeof Models) => {
  await p.run('data.load-files', { files: [{ name, bytes: new TextEncoder().encode(exampleCif(name)) }] });
};
/** A further structure of what `ref` is of: as a MolViewSpec document of two makes. */
const copy = async (p: SceneTestPlugin, ref: string) => {
  const { transform } = p.engine.state.data.cells.get(ref)!;
  await p.engine.build().to(transform.parent).apply(transform.transformer, transform.params).commit();
  await p.settle();
};
const hierarchy = (p: SceneTestPlugin, structure: string, preset: 'default' | 'all-models') =>
  p.run('structure.apply-hierarchy', { structure, preset });
const topOf = (number: string) => number.split('.')[0];

/** Numbers from a seed. */
function randomOf(seed: number) {
  let s = seed;
  return (n: number) => {
    s = (Math.imul(s, 1664525) + 1013904223) >>> 0;
    return Math.floor((s / 2 ** 32) * n);
  };
}

/** What a step of a run may be; what a scene without structures has is `Empty`. */
const Kinds = [
  ...['load', 'copy', 'remove', 'remove', 'set-model', 'default', 'all-models', 'preset', 'undo', 'undo', 'redo'],
  ...['session', 'session-over', 'save-view', 'show-view', 'show-view', 'document', 'document'],
];
const Empty = ['load', 'undo', 'session-over', 'show-view', 'document'];
/** A page's document, written again with other structures in it. */
const Documents = [[Bcif], [Bcif, Bcif], [Crn, Bcif], [Crn], [Bcif, Crn, Bcif]].map((urls) =>
  mvsj(...urls.map((url) => structureNode(url))),
);

/** The story: the numbers in each saved view. A session has its own. */
type Views = Map<string, Numbers>;
interface Then {
  readonly now: Numbers;
  /** The number each structure had, gone or not, since nothing was open. */
  readonly used: Numbers;
  readonly views: Views;
}

async function randomRun(seed: number, steps: number, count?: (kind: string) => void) {
  const random = randomOf(seed);
  let p = await plugin();
  await load(p, '1grm_updated.cif');
  /** What was there after each step of the history, up to now; and what an undo took back. */
  let past: Then[] = [{ now: {}, used: {}, views: new Map() }];
  past.push({ now: numbersOf(p), used: numbersOf(p), views: past[0].views });
  let undone: Then[] = [];
  const saved: { readonly bytes: Uint8Array; readonly now: Numbers; readonly views: Views }[] = [];
  const save = async () => {
    const { data } = await p.run<{ bytes: Uint8Array }>('session.save', {});
    return { bytes: data!.bytes, now: numbersOf(p), views: new Map(past.at(-1)!.views) };
  };
  const open = (bytes: Uint8Array) => p.run('data.load-files', { files: [{ name: 's.molsx', bytes }] });
  const log: string[] = [];
  for (let i = 0; i < steps; i++) {
    const { now: before, used } = past.at(-1)!;
    // (a document that is written may take the story away)
    const keys = new Set(p.models.snapshots.steps.value.map((s) => s.key));
    let { views } = past.at(-1)!;
    if ([...views.keys()].some((k) => !keys.has(k))) {
      views = new Map([...views].filter(([k]) => keys.has(k)));
      past[past.length - 1] = { now: before, used, views };
    }
    const names = namesOf(p);
    const refs = Object.keys(before);
    const ref = refs[random(refs.length)];
    const depth = () => p.models.history.steps.value[0]?.id;
    const step = depth();
    const kinds = ref ? Kinds : Empty;
    let kind = kinds[random(kinds.length)];
    if (kind === 'load' && refs.length > 6) kind = 'remove';
    const view = [...views.keys()][random(views.size)];
    if (
      (kind === 'undo' && past.length < 2) ||
      (kind === 'redo' && !p.models.history.canRedo.value) ||
      (kind === 'session-over' && !saved.length) ||
      (kind === 'show-view' && !view) ||
      // (what is built by the engine alone is not in the steps that a redo goes through)
      (kind === 'copy' && p.models.history.canRedo.value)
    )
      continue;
    count?.(kind);
    log.push(`${kind} ${before[ref] ?? ''}`);
    const at = `seed ${seed}: ${log.join(', ')}`;
    if (kind === 'undo' || kind === 'redo') {
      await p.run(`history.${kind}`);
      if (kind === 'undo') undone.push(past.pop()!);
      else past.push(undone.pop()!);
      expect(numbersOf(p), at).toEqual(past.at(-1)!.now);
      continue;
    }
    if (kind === 'session') {
      const s = await save();
      saved.push(s);
      await disposeAll();
      p = await plugin();
      await open(s.bytes);
      expect(numbersOf(p), at).toEqual(before);
      past = [{ now: before, used: before, views: s.views }];
      undone = [];
      continue;
    }
    if (kind === 'save-view') {
      const { data } = await p.run<{ key: string }>('snapshot.add', {});
      views.set(data!.key, before);
      continue;
    }
    if (kind === 'session-over') {
      const s = saved[random(saved.length)];
      await open(s.bytes);
      expect(numbersOf(p), at).toEqual(s.now);
      past.push({ now: s.now, used: s.now, views: new Map(s.views) });
      undone = [];
      continue;
    }
    if (kind === 'show-view') {
      await p.run('snapshot.apply', { key: view });
      // (it takes the place of all that was open, so no other has a number of its own)
      expect(numbersOf(p), at).toEqual(views.get(view));
    }
    if (kind === 'load') await load(p, random(2) ? '1grm_updated.cif' : '1cbs_updated.cif');
    if (kind === 'copy') await copy(p, ref);
    if (kind === 'remove') await p.run('structure.remove', { structure: ref });
    if (kind === 'preset')
      await p.run('structure.apply-preset', { target: `@${ref}`, preset: 'polymer-and-ligand', mode: 'replace' });
    if (kind === 'set-model') {
      const of = p.models.scene.modelsOf(ref)!.of;
      await p.run('structure.set-model', { structure: ref, model: random(of) }).catch(() => undefined);
    }
    if (kind === 'default' || kind === 'all-models') await hierarchy(p, ref, kind);
    if (kind === 'document')
      await p.run('data.load-mvs', { data: Documents[random(Documents.length)], document: 'main', readAs: 'host' });
    const now = numbersOf(p);
    const all = Object.values(now);
    expect(new Set(all).size, `${at}: ${all}`).toBe(all.length);
    expect(all, at).not.toContain('none');
    // `#2` beside `#2.1` would be two things
    for (const n of all)
      if (!n.includes('.'))
        expect(
          all.filter((m) => topOf(m) === n),
          at,
        ).toEqual([n]);
    if (kind !== 'show-view')
      for (const [r, n] of Object.entries(now)) if (before[r] !== undefined) expect(n, at).toBe(before[r]);
    const own = Object.entries(now).filter(([r]) => before[r] === undefined);
    if (kind === 'default' || kind === 'all-models')
      expect([...new Set(own.map(([, n]) => topOf(n)))], at).toEqual([topOf(before[ref])]);
    // what is new has a number that no other had since nothing was open; a document's may be in place of one
    else if (kind !== 'show-view') {
      const now2 = namesOf(p);
      const had = new Set(Object.values(used).map(topOf));
      for (const [r, n] of own) {
        const isInPlace =
          kind === 'document' &&
          Object.entries(before).some(([g, m]) => !(g in now) && m === n && names.get(g) === now2.get(r));
        if (!isInPlace && used[r] !== n) expect(had.has(topOf(n)), `${at}: ${n}`).toBe(false);
      }
    }
    const then = { now, used: all.length ? { ...used, ...now } : {}, views };
    // (a view shown, or a step of the engine alone, is none of the history's)
    if (depth() === step) past[past.length - 1] = then;
    else {
      past.push(then);
      undone = [];
    }
  }
}

describe('the structures’ numbers, as a rule', () => {
  it('a place in the list stays when it shows another model', async () => {
    const p = await plugin();
    await load(p, '1grm_updated.cif');
    const [ref] = Object.keys(numbersOf(p));
    await hierarchy(p, ref, 'all-models');
    const all = Object.entries(numbersOf(p));
    expect(all.map(([, n]) => n)).toEqual(['1.1', '1.2', '1.3', '1.4', '1.5']);
    await p.run('structure.set-model', { structure: all[0][0], model: 2 });
    expect(Object.entries(numbersOf(p))).toEqual(all);
    // which model each shows is said by its name
    const names = [...sceneDisplayLabels(p.models.scene.roots.value).values()];
    expect(names).toEqual(['1GRM model 3', '1GRM model 2', '1GRM model 3 (2)', '1GRM model 4', '1GRM model 5']);
  });

  it('what is made again has its own number, not a removed one’s', async () => {
    const p = await plugin();
    await load(p, '1cbs_updated.cif');
    const [first] = Object.keys(numbersOf(p));
    await copy(p, first);
    const second = Object.keys(numbersOf(p)).find((r) => r !== first)!;
    await p.run('structure.remove', { structure: first });
    await hierarchy(p, second, 'default');
    expect(Object.values(numbersOf(p))).toEqual(['2']);
    await p.run('history.undo');
    await p.run('history.undo');
    expect(numbersOf(p)[first]).toBe('1');
  });

  it('a saved view brings its structures back with the numbers they had', async () => {
    const p = await plugin();
    for (const name of ['1cbs_updated.cif', '1grm_updated.cif'] as const) await load(p, name);
    const all = numbersOf(p);
    await p.run('snapshot.add', { title: 'both' });
    for (const structure of Object.keys(all)) await p.run('structure.remove', { structure });
    await load(p, '1cbs_updated.cif');
    expect(Object.values(numbersOf(p))).toEqual(['1']);
    const { data } = await p.run<{ bytes: Uint8Array }>('session.save', {});
    await p.run('snapshot.apply', { key: 'both' });
    expect(numbersOf(p)).toEqual(all);
    await load(p, '1cbs_updated.cif');
    expect(Object.values(numbersOf(p))).toEqual(['1', '2', '3']);
    // the session has them with the view
    const q = await plugin();
    await q.run('data.load-files', { files: [{ name: 's.molsx', bytes: data!.bytes }] });
    await q.run('snapshot.apply', { key: 'both' });
    expect(numbersOf(q)).toEqual(all);
  });

  it('holds over a short random run', () => randomRun(1, 8));

  it('holds over random runs', { tags: ['medium'] }, async () => {
    for (let seed = 2; seed < 14; seed++) {
      await randomRun(seed, 25);
      await disposeAll();
    }
  });
});
