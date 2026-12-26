/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import * as fs from 'node:fs';
import * as os from 'node:os';
import * as path from 'node:path';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { StateTransform } from '@molstar/core/state';
import { setFSModule } from '@molstar/core/util/data-source';
import { PluginContext } from '@molstar/engine/context';
import { PluginSpec } from '@molstar/engine/spec';
import { RawData } from '@molstar/engine/state/transforms/data/fetch';
import { TransformStructureConformation } from '@molstar/engine/state/transforms/structure/hierarchy';
import { StructureComponent } from '@molstar/engine/state/transforms/structure/selection';
import { MVSData } from '@molstar/mvs-builder/mvs-data';
import { MolViewSpec } from '../behavior.js';
import { loadMVS } from '../load.js';
import { loadMVSDocument, type MVSDocumentOptions, mvsDocumentPrefix } from '../load-document.js';
import { MVSDocumentRecord } from '../document/record.js';
import { MVSRuntimeRegistry } from '../registry.js';

// A document of a page (load.md §2, §7).

setFSModule(fs);

interface Node {
  kind: string;
  params?: object;
  custom?: object;
  ref?: string;
  children?: Node[];
}

const file = (name: string) => `file://${process.cwd()}/data/examples/${name}`;
const Files = { crn: file('1crn.cif'), cbs: file('1cbs_full.bcif') };

const structure = (url: string, children: Node[], ref?: string, params: object = { type: 'model' }): Node => ({
  kind: 'download',
  params: { url },
  children: [
    {
      kind: 'parse',
      params: { format: url.endsWith('.bcif') ? 'bcif' : 'mmcif' },
      children: [{ kind: 'structure', params, ...(ref ? { ref } : {}), children }],
    },
  ],
});
const show = (selector: unknown, color = 'red', type = 'ball_and_stick', ref?: string): Node => ({
  kind: 'component',
  params: { selector },
  ...(ref ? { ref } : {}),
  children: [{ kind: 'representation', params: { type }, children: [{ kind: 'color', params: { color } }] }],
});
const residue = (n: number) => ({ label_asym_id: 'A', label_seq_id: n });
const doc = (...children: Node[]) =>
  MVSData.fromMVSJ(
    JSON.stringify({ metadata: { version: '1', timestamp: '2026-01-01T00:00:00Z' }, root: { kind: 'root', children } }),
  );

const plugins: PluginContext[] = [];
afterEach(() => {
  for (const p of plugins.splice(0)) p.dispose();
});

const dispose = (p: PluginContext) => plugins.splice(plugins.indexOf(p), 1)[0].dispose();

async function make() {
  const plugin = new PluginContext({ registry: [MVSRuntimeRegistry], behaviors: [PluginSpec.Behavior(MolViewSpec)] });
  await plugin.init();
  plugins.push(plugin);
  return plugin;
}

const load = (plugin: PluginContext, data: MVSData, options: Partial<MVSDocumentOptions> = {}) =>
  loadMVSDocument(plugin, data, { document: 'main', ...options });

const cellsOf = (plugin: PluginContext, transformer?: string) =>
  [...plugin.state.data.cells.values()].filter(
    (c) =>
      c.transform.ref !== StateTransform.RootRef &&
      c.transform.transformer !== MVSDocumentRecord &&
      (!transformer || c.transform.transformer.id.endsWith(transformer)),
  );
const drawn = (plugin: PluginContext) => cellsOf(plugin, 'structure-representation-3d');
const structures = (plugin: PluginContext) => cellsOf(plugin, 'structure-from-model');

/** The picture: a line a node, what it is, its status, then what is below it, in no order; refs as what they name. */
function picture(plugin: PluginContext) {
  const { tree, cells } = plugin.state.data;
  const say = (ref: string): string => {
    const t = tree.transforms.get(ref);
    const cell = cells.get(ref)!;
    const flags = Object.entries(t.state).filter(([k, v]) => v && k !== 'isCollapsed');
    const of = (t.dependsOn ?? []).map((d) => tree.transforms.get(d).tags?.join() ?? '?').sort();
    // (the document's record is no part of it)
    const below = tree.children
      .get(ref)
      .toArray()
      .filter((r) => tree.transforms.get(r).transformer !== MVSDocumentRecord)
      .map(say)
      .sort();
    const line = [t.transformer.id, cell.status, cell.obj ? 'made' : 'none', t.tags ?? [], of, flags, t.params ?? {}];
    return [line.map((x) => (typeof x === 'string' ? x : JSON.stringify(x))).join(' '), ...below]
      .join('\n')
      .replaceAll('\n', '\n  ');
  };
  return say(StateTransform.RootRef);
}

/** What was made again or updated since: by ref, objects that are not the ones of before. */
function watch(plugin: PluginContext) {
  const before = new Map(cellsOf(plugin).map((c) => [c.transform.ref, c.obj]));
  const touched = new Set<string>();
  plugin.state.data.events.object.updated.subscribe((e) => void touched.add(e.ref));
  return {
    /** The cells of before that are there as they were. */
    kept: () => cellsOf(plugin).filter((c) => before.get(c.transform.ref) === c.obj && !touched.has(c.transform.ref)),
    same: (ref: string) => plugin.state.data.cells.get(ref)?.obj === before.get(ref) && !touched.has(ref),
  };
}

describe('what keeps its cells', () => {
  const kept = async (a: MVSData, b: MVSData) => {
    const plugin = await make();
    await load(plugin, a);
    const refs = {
      structures: structures(plugin).map((c) => c.transform.ref),
      drawn: drawn(plugin).map((c) => c.transform.ref),
    };
    const w = watch(plugin);
    await load(plugin, b);
    return {
      structures: refs.structures.map(w.same),
      drawn: refs.drawn.map(w.same),
      plugin,
      now: { structures: structures(plugin).length, drawn: drawn(plugin).length },
    };
  };
  const one = show(residue(1), 'red');
  const two = show(residue(2), 'green');

  it('a part put in front, in the middle, moved, taken away: its neighbours', async () => {
    const between = show(residue(3), 'blue');
    const a = doc(structure(Files.crn, [one, two]));
    for (const parts of [
      [between, one, two],
      [one, between, two],
      [two, one],
    ]) {
      const r = await kept(a, doc(structure(Files.crn, parts)));
      expect(r.structures).toEqual([true]);
      expect(r.drawn).toEqual([true, true]);
      expect(r.now.drawn).toBe(parts.length);
    }
    const r = await kept(a, doc(structure(Files.crn, [two])));
    expect(r.structures).toEqual([true]);
    expect(r.drawn).toEqual([false, true]);
    expect(r.now.drawn).toBe(1);
  });

  it('a structure put in front, two swapped, the first taken away: the other, its file not read again', async () => {
    const crn = structure(Files.crn, [one]);
    const cbs = structure(Files.cbs, [two]);
    const front = await kept(doc(crn), doc(cbs, crn));
    expect([front.structures, front.drawn, front.now.structures]).toEqual([[true], [true], 2]);
    const swapped = await kept(doc(crn, cbs), doc(cbs, crn));
    expect([swapped.structures, swapped.drawn]).toEqual([
      [true, true],
      [true, true],
    ]);
    const gone = await kept(doc(crn, cbs), doc(cbs));
    expect([gone.structures, gone.drawn, gone.now.structures]).toEqual([[false, true], [false, true], 1]);
  });

  it('a `ref` says what a node is whatever it holds: its cells are updated in place', async () => {
    const plugin = await make();
    await load(plugin, doc(structure(Files.crn, [show(residue(1), 'red', 'ball_and_stick', 'x'), two], 's')));
    const refs = () => cellsOf(plugin).map((c) => c.transform.ref);
    const before = new Set(refs());
    await load(plugin, doc(structure(Files.crn, [two, show(residue(9), 'blue', 'ball_and_stick', 'x')], 's')));
    expect(new Set(refs())).toEqual(before);
  });

  it('a recolored representation is updated, nothing else', async () => {
    const plugin = await make();
    await load(plugin, doc(structure(Files.crn, [one, two])));
    const w = watch(plugin);
    const n = cellsOf(plugin).length;
    const r = await load(plugin, doc(structure(Files.crn, [show(residue(1), 'yellow'), two])));
    expect(r).toEqual({ failed: [], changed: true, camera: false, due: false, guesses: [], selectors: [], empty: [] });
    expect(w.kept()).toHaveLength(n - 1);
    expect(await load(plugin, doc(structure(Files.crn, [show(residue(1), 'yellow'), two])))).toMatchObject({
      changed: false,
    });
  });

  it('a model stepped through is one cell updated; a second model of the file leaves the first alone', async () => {
    const plugin = await make();
    const at = (model_index: number) => structure(Files.crn, [one], undefined, { type: 'model', model_index });
    await load(plugin, doc(at(0)));
    const refs = cellsOf(plugin).map((c) => c.transform.ref);
    const w = watch(plugin);
    const models = () => cellsOf(plugin, 'model-from-trajectory');
    const [first] = models();
    await load(plugin, doc(at(1), at(0)));
    expect(models()).toHaveLength(2);
    expect(w.same(first.transform.ref)).toBe(true);
    await load(plugin, doc(at(0)));
    expect(cellsOf(plugin).map((c) => c.transform.ref)).toEqual(refs);
  });

  it('a `transform` added to a structure and taken away: the parts below keep their cells', async () => {
    const moved: Node = { kind: 'transform', params: { translation: [10, 0, 0] } };
    const plugin = await make();
    await load(plugin, doc(structure(Files.crn, [one, two])));
    const before = drawn(plugin).map((c) => c.transform.ref);
    const x = () => (drawn(plugin)[0].obj!.data as any).sourceData.boundary.sphere.center[0];
    const at = x();
    await load(plugin, doc(structure(Files.crn, [moved, one, two])));
    expect(drawn(plugin).map((c) => c.transform.ref)).toEqual(before);
    expect(x()).toBeCloseTo(at + 10);
    await load(plugin, doc(structure(Files.crn, [one, two])));
    expect(drawn(plugin).map((c) => c.transform.ref)).toEqual(before);
    expect(x()).toBeCloseTo(at);
  });

  it('a primitive follows the structure it names when that one is another', async () => {
    const lines: Node = {
      kind: 'primitives',
      params: {},
      children: [
        {
          kind: 'primitive',
          params: {
            kind: 'tube',
            start: { structure_ref: 's', expressions: [residue(1)] },
            end: { structure_ref: 's', expressions: [residue(5)] },
          },
        },
      ],
    };
    const plugin = await make();
    await load(plugin, doc(structure(Files.crn, [one], 's'), lines));
    await load(plugin, doc(structure(Files.cbs, [one], 's'), lines));
    const fresh = await make();
    await load(fresh, doc(structure(Files.cbs, [one], 's'), lines));
    expect(picture(plugin)).toBe(picture(fresh));
    for (const c of cellsOf(plugin)) expect(c.status, c.errorText).toBe('ok');
    // moved, and put back: its `ref` is on the transform, then on the structure again
    const at = () =>
      (cellsOf(plugin, 'shape-representation-3d')[0].obj!.data as any).repr.renderObjects[0].values.boundingSphere.ref
        .value.center[0];
    const x = at();
    const moved: Node = { kind: 'transform', params: { translation: [10, 0, 0] } };
    await load(plugin, doc(structure(Files.cbs, [moved, one], 's'), lines));
    expect(at()).toBeCloseTo(x + 10);
    await load(plugin, doc(structure(Files.cbs, [one], 's'), lines));
    expect(at()).toBeCloseTo(x);
  });
});

describe('what is not the document’s', () => {
  const base = (color: string) => doc(structure(Files.crn, [show(residue(1), color), show(residue(2))]));

  it('an app’s component, its transform and what hangs on them stay, while their structure does', async () => {
    const plugin = await make();
    await load(plugin, base('red'));
    const s = structures(plugin)[0].transform.ref;
    const b = plugin.build();
    b.to(s).apply(StructureComponent, { type: { name: 'static', params: 'polymer' }, label: 'mine' }, { ref: 'mine' });
    b.toRoot().apply(RawData, { data: 'x' }, { ref: 'beside', dependsOn: ['mine'] });
    await b.commit();
    const w = watch(plugin);
    await load(plugin, base('blue'));
    expect(w.same('mine')).toBe(true);
    expect(plugin.state.data.cells.has('beside')).toBe(true);

    // a person moves the structure: the document's parts are below the move, and stay there
    await plugin.build().to(s).insert(TransformStructureConformation, {}, { ref: 'move' }).commit();
    const isBelowMove = (ref: string): boolean =>
      ref === 'move' ||
      (ref !== StateTransform.RootRef && isBelowMove(plugin.state.data.tree.transforms.get(ref).parent));
    const moved = () => ['mine', ...drawn(plugin).map((c) => c.transform.ref)].map(isBelowMove);
    expect(moved()).toEqual([true, true, true]);
    await load(plugin, base('green'));
    expect(moved()).toEqual([true, true, true]);

    await load(plugin, doc(structure(Files.cbs, [show(residue(1))])));
    for (const ref of ['mine', 'move', 'beside']) expect(plugin.state.data.cells.has(ref)).toBe(false);
  });

  it('another page’s document, a file opened, the list of snapshots', async () => {
    const plugin = await make();
    await loadMVS(plugin, base('red'), { keepCamera: true });
    const opened = cellsOf(plugin).map((c) => c.transform.ref);
    const entries = plugin.managers.snapshot.state.entries;
    await load(plugin, base('blue'), { document: 'a' });
    await load(plugin, base('green'), { document: 'b' });
    const w = watch(plugin);
    await load(plugin, doc(), { document: 'a' });
    expect(cellsOf(plugin).filter((c) => c.transform.ref.startsWith(mvsDocumentPrefix('a')))).toHaveLength(0);
    expect(opened.every(w.same)).toBe(true);
    expect(w.kept()).toHaveLength(opened.length * 2);
    expect(plugin.managers.snapshot.state.entries).toBe(entries);
    // and a file opened replaces it all, as ever
    await loadMVS(plugin, base('red'), { keepCamera: true });
    expect(cellsOf(plugin).map((c) => c.transform.ref)).toEqual(opened);
  });

  it('a node a person folded and hid stays so when its color is said anew', async () => {
    const plugin = await make();
    await load(plugin, base('red'));
    const [r] = drawn(plugin);
    plugin.state.data.updateCellState(r.transform.ref, { isHidden: true, isCollapsed: true });
    await load(plugin, base('blue'));
    expect(plugin.state.data.cells.get(r.transform.ref)!.state).toMatchObject({
      isCollapsed: true,
      isHidden: true,
    });
  });
});

describe('failures and order', () => {
  const quiet = () => {
    const spies = [
      vi.spyOn(console, 'error').mockImplementation(() => {}),
      vi.spyOn(console, 'warn').mockImplementation(() => {}),
    ];
    return () => spies.forEach((s) => s.mockRestore());
  };

  it('a file that cannot be read is said, the rest is there; it is read again when asked', async () => {
    const loud = quiet();
    const plugin = await make();
    const missing = path.join(fs.realpathSync(os.tmpdir()), `mvs-document-${process.pid}.cif`);
    const bad = structure(`file://${missing}`, [show(residue(1))]);
    const good = structure(Files.crn, [show(residue(1))]);
    // in a transaction, as a command runs it: the failed node does not take the rest back
    let r: Awaited<ReturnType<typeof load>> | undefined;
    await plugin.runTask(plugin.state.data.transaction(async () => void (r = await load(plugin, doc(bad, good)))));
    expect(r!.failed).toHaveLength(1);
    expect(drawn(plugin).filter((c) => c.obj)).toHaveLength(1);
    // it waits: an update elsewhere does not read it again, and says nothing of it
    fs.copyFileSync('data/examples/1crn.cif', missing);
    try {
      const other = doc(bad, structure(Files.crn, [show(residue(1), 'blue')]));
      expect((await load(plugin, other)).failed).toMatchObject([{ isNew: false }]);
      expect(drawn(plugin).filter((c) => c.obj)).toHaveLength(1);
      expect((await load(plugin, other, { retry: true })).failed).toEqual([]);
      expect(drawn(plugin).filter((c) => c.obj)).toHaveLength(2);
      const w = watch(plugin);
      await load(plugin, other);
      expect(w.kept()).toHaveLength(cellsOf(plugin).length);
    } finally {
      fs.rmSync(missing, { force: true });
      loud();
    }
  });

  it('a document that is not valid, and a story, change nothing', async () => {
    const loud = quiet();
    const plugin = await make();
    await load(plugin, doc(structure(Files.crn, [show(residue(1))])));
    const before = plugin.state.data.tree;
    await expect(load(plugin, doc({ kind: 'nonsense' }))).rejects.toThrow();
    await expect(load(plugin, MVSData.stateToStates(doc() as never))).rejects.toThrow(/one scene/);
    expect(plugin.state.data.tree).toBe(before);
    loud();
  });

  it('a new structure is read, and drawn, before the old one goes: never a moment without a picture', async () => {
    const plugin = await make();
    await load(plugin, doc(structure(Files.crn, [show(residue(1))])));
    let least = Infinity;
    const count = () => (least = Math.min(least, drawn(plugin).filter((c) => c.obj).length));
    const { events } = plugin.state.data;
    for (const e of [events.object.created, events.object.removed, events.object.updated, events.cell.removed])
      e.subscribe(count);
    await load(plugin, doc(structure(Files.cbs, [show(residue(1))])));
    expect(least).toBe(1);
    expect(structures(plugin)).toHaveLength(1);
  });

  it('refs of files and stories are what they were', async () => {
    const plugin = await make();
    await loadMVS(plugin, doc(structure(Files.crn, [show(residue(1)), show(residue(2))])), { keepCamera: true });
    for (const c of cellsOf(plugin)) expect(c.transform.ref).toMatch(/^!mvs:[0-9a-f]+:\d+$/);
    expect(drawn(plugin).map((c) => c.transform.ref)).toMatchInlineSnapshot(`
      [
        "!mvs:dfe2fe6fbc3bc7ef:0",
        "!mvs:f9fe7d0e80cdaa0e:0",
      ]
    `);
  });
});

describe('laws', () => {
  /** A small deterministic generator (mulberry32). */
  const random = (seed: number) => () => {
    seed = (seed + 0x6d2b79f5) | 0;
    let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
  type Scene = {
    url: string;
    ref?: string;
    model: number;
    moved: boolean;
    parts: { at: number; color: string; type: string; ref?: string }[];
  }[];
  const generator = (seed: number) => {
    const next = random(seed);
    const pick = <T>(xs: readonly T[]) => xs[Math.floor(next() * xs.length)];
    const part = () => ({
      at: 1 + Math.floor(next() * 5),
      color: pick(['red', 'green', 'blue']),
      type: pick(['ball_and_stick', 'spacefill', 'line']),
      ...(next() < 0.3 ? { ref: pick(['p', 'q', 'r']) } : {}),
    });
    const some = <T>(max: number, f: () => T) => Array.from({ length: Math.floor(next() * (max + 1)) }, f);
    const one = () => ({
      url: pick([Files.crn, Files.cbs]),
      model: next() < 0.2 ? 1 : 0,
      moved: next() < 0.3,
      ...(next() < 0.3 ? { ref: pick(['s', 't']) } : {}),
      parts: some(3, part),
    });
    const scene = (): Scene => some(3, one);
    /** One thing kept, moved, added, dropped or changed. */
    const close = (s: Scene): Scene => {
      const out = structuredClone(s);
      const list = (out.length && next() < 0.7 ? pick(out).parts : out) as unknown[];
      const at = Math.floor(next() * (list.length + 1));
      const what = pick(['add', 'drop', 'move', 'change', 'keep']);
      const make = () => (list === (out as unknown[]) ? one() : part());
      if (what === 'add') list.splice(at, 0, make());
      else if (what === 'drop') list.splice(at, 1);
      else if (what === 'move' && list.length) list.splice(at, 0, ...list.splice(Math.floor(next() * list.length), 1));
      else if (what === 'change' && at < list.length) list[at] = { ...(list[at] as object), ...(make() as object) };
      return out;
    };
    return { scene, close };
  };
  const written = (s: Scene) =>
    doc(
      ...s.map((x) =>
        structure(
          x.url,
          [
            ...(x.moved ? [{ kind: 'transform', params: { translation: [5, 0, 0] } }] : []),
            ...x.parts.map((q) => show(residue(q.at), q.color, q.type, q.ref)),
          ],
          x.ref,
          { type: 'model', model_index: x.model },
        ),
      ),
    );

  const check = async (from: number, to: number) => {
    // (the second model of these files is not there: a failed node is part of the picture)
    const spies = [
      vi.spyOn(console, 'error').mockImplementation(() => {}),
      vi.spyOn(console, 'warn').mockImplementation(() => {}),
    ];
    for (let seed = from; seed < to; seed++) {
      const g = generator(seed);
      const updated = await make();
      let scene = g.scene();
      await load(updated, written(scene));
      for (let i = 0; i < 4; i++) {
        scene = i % 3 === 2 ? g.scene() : g.close(scene);
        await load(updated, written(scene));
        const mounted = await make();
        await load(mounted, written(scene));
        const expected = picture(mounted);
        dispose(mounted);
        expect(picture(updated), `seed ${seed}, update ${i}`).toBe(expected);
        // written again: nothing
        const tree = updated.state.data.tree;
        expect((await load(updated, written(scene))).changed, `seed ${seed}, update ${i}, again`).toBe(false);
        expect(updated.state.data.tree).toBe(tree);
      }
      dispose(updated);
    }
    for (const s of spies) s.mockRestore();
  };

  it('a mount of b is a mount of a and an update to b', () => check(0, 6));
  it('over many trees', { tags: ['medium'], timeout: 120_000 }, () => check(100, 180));
});
