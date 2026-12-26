/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The band described again (plugin › Sequence › Tracks, Following and Edits): the secondary structure follows the
// model, and what a person changed in Seq* stays with the structure. No DOM.

import { readFileSync } from 'node:fs';
import type { Node } from '@molstar/core/repr/tree';
import { SecondaryStructureProvider } from '@molstar/model/props/computed/secondary-structure';
import { afterEach, describe, expect, it, vi } from 'vitest';
import type { LoadResult } from '../../../load/types.js';
import type { StructPluginInternals } from '../../../plugin.js';
import type { SequenceTrackProvider } from '../../../spec.js';
import { DefaultStructPluginSpec } from '../../../spec-default.js';
import { testStructPlugin, trackSays } from '../../../testing.js';
import { LinkTableCounts } from '../describe.js';
import { type BandEdits, changeEdits, editsFor, MaxStarts, NoneKept } from '../edits.js';
import { assemblyCif } from './copies.js';

let p: StructPluginInternals | undefined;
afterEach(async () => {
  vi.restoreAllMocks();
  await p?.dispose();
  p = undefined;
});

const values = (id: string, more: Partial<SequenceTrackProvider> = {}): SequenceTrackProvider => ({
  id,
  label: id,
  layer: () => ({ values: (at) => at.unit.model.modelNum }),
  ...more,
});
async function make(...tracks: SequenceTrackProvider[]) {
  p = (await testStructPlugin({
    features: [...DefaultStructPluginSpec().features!, { id: 'tests', title: 'Tests', sequenceTracks: tracks }],
    replace: true,
  })) as StructPluginInternals;
  return p;
}
async function load(q: StructPluginInternals, cif: string) {
  const r = await q.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await q.settle();
  return (r.value as LoadResult).structures[0];
}
async function run(q: StructPluginInternals, id: string, args: object = {}) {
  const r = await q.commands.run(id as never, args as never);
  if (!r.ok) throw new Error(r.message);
  await q.settle();
  return r;
}
const root = (q: StructPluginInternals) => q.models.sequence.current!.spec.root.value;
function find(n: Node, test: (n: Node) => boolean, out: Node[] = []): Node[] {
  if (n.kind === 'view' && n.id === 'text') return out;
  if (test(n)) out.push(n);
  for (const c of n.children ?? []) find(c, test, out);
  return out;
}
const tracks = (q: StructPluginInternals) =>
  find(root(q), (n) => n.kind === 'track').map((n) => [n.id, n.params?.hidden === true ? 'hidden' : n.params?.height]);
const elements = (q: StructPluginInternals) =>
  find(root(q), (n) => n.kind === 'ranges').map((n) => (n.params as any).rows.start.length);

/** An edit of the band as a person makes it in Seq*: a step of the plugin's history. */
async function edit(q: StructPluginInternals, ...ops: object[]) {
  const r = await q.models.sequence.current!.spec.edit('Edit', (e) => void e.apply({ ops } as never));
  expect(r.issues.filter((i) => i.severity === 'error')).toEqual([]);
  expect(r.changed).toBe(true);
  await q.settle();
}
const Section = ['views', 'main', 'structure'];
const set = (track: string, key: string, value: unknown) => ({ op: 'set', at: [...Section, track], key, value });

/** `assemblyCif`'s chain in `models` models. */
function modelsCif(models: number, residues = 60) {
  const one = assemblyCif(1, residues);
  const lines = one.split('\n');
  const atoms = lines.filter((l) => l.startsWith('ATOM'));
  const rest = Array.from({ length: models - 1 }, (_, m) =>
    atoms.map((l, i) => l.replace(/^ATOM \d+/, `ATOM ${(m + 1) * residues + i + 1}`).replace(/ 1$/, ` ${m + 2}`)),
  );
  return `${one}${rest.flat().join('\n')}\n`;
}
/** The repository's 1CBS without its assignment, and a second model pulled apart (nothing to bond: all coil). */
function foldedThenNot() {
  const cif = readFileSync(new URL('../../../../../../../data/examples/1cbs_updated.cif', import.meta.url), 'utf8')
    .split('\n#\n')
    .filter((b) => !/^_struct_(conf|conf_type|sheet|sheet_range|sheet_order|sheet_hbond)\./m.test(b));
  const i = cif.findIndex((b) => /^_atom_site\./m.test(b));
  const names = [...cif[i].matchAll(/^_atom_site\.(\S+)/gm)].map((m) => m[1]);
  const [x, model, id] = ['Cartn_x', 'pdbx_PDB_model_num', 'id'].map((n) => names.indexOf(n));
  const atoms = cif[i].split('\n').filter((l) => /^(ATOM|HETATM)/.test(l));
  const second = atoms.map((l, n) => {
    const v = l.match(/'[^']*'|"[^"]*"|\S+/g)!;
    v[id] = String(atoms.length + n + 1);
    for (const k of [x, x + 1, x + 2]) v[k] = (Number(v[k]) * 3).toFixed(3);
    v[model] = '2';
    return v.join(' ');
  });
  cif[i] = `${cif[i].trimEnd()}\n${second.join('\n')}`;
  return cif.join('\n#\n');
}

describe('the secondary structure follows the model', () => {
  it('shared by the models of a file: nothing computed, nothing described again, its words the frame’s own', async () => {
    const q = await make();
    const attach = vi.spyOn(SecondaryStructureProvider, 'attach');
    const structure = await load(q, modelsCif(3));
    expect(elements(q)).toEqual([2]);
    const before = root(q);
    attach.mockClear();
    const apply = vi.spyOn(q.models.sequence.current!.spec, 'apply');
    await run(q, 'structure.set-model', { structure, model: 2 });
    expect(root(q)).toBe(before);
    expect(apply).not.toHaveBeenCalled();
    expect(trackSays(q, 'secondary', 3, { item: true })).not.toMatchObject({ note: expect.stringContaining('frame') });
  });

  it('computed where the file has none: each model’s own, the picture before kept until it is there', async () => {
    const q = await make();
    const structure = await load(q, foldedThenNot());
    const [folded] = elements(q);
    expect(folded).toBeGreaterThan(5);
    const shown: number[] = [];
    const spec = q.models.sequence.current!.spec;
    const off = spec.root.listen(() => shown.push(elements(q).length));
    await run(q, 'structure.set-model', { structure, model: 1 });
    // one description, with the second model's (none); never one without the track's data before it
    expect(shown).toEqual([0]);
    await run(q, 'structure.set-model', { structure, model: 0 });
    expect(elements(q)).toEqual([folded]);
    expect(shown).toEqual([0, 1]);
    off();
  });
});

describe('what a person changed in the band', () => {
  it('stays with the structure described again for another model: hidden, sized, moved; undone step by step', async () => {
    const q = await make(values('tests.a'), values('tests.b'));
    const structure = await load(q, modelsCif(3));
    await run(q, 'sequence.set-tracks', { structure, tracks: ['ruler', 'letters', 'secondary', 'tests.a', 'tests.b'] });
    await edit(q, set('tests.a', 'hidden', true));
    await edit(q, set('tests.b', 'height', 44));
    await edit(q, { op: 'move', at: [...Section, 'tests.b'], parent: Section, place: { after: null } });
    const changed = tracks(q);
    expect(changed[0]).toEqual(['tests.b', 44]);
    expect(changed).toContainEqual(['tests.a', 'hidden']);
    const built = LinkTableCounts.built;
    await run(q, 'structure.set-model', { structure, model: 2 });
    // the same chains: the link stands
    expect(LinkTableCounts.built).toBe(built);
    expect(tracks(q)).toEqual(changed);
    const bar = find(root(q), (n) => n.kind === 'values')[0].params as any;
    expect(bar.values[0]).toBe(3);
    // the band's own setting changed: a track more, the edits kept
    await run(q, 'sequence.remove-track', { structure, track: 'secondary' });
    expect(tracks(q)).toEqual(changed.filter(([id]) => id !== 'secondary'));
    // back through the steps
    await run(q, 'history.undo');
    await run(q, 'history.undo');
    await run(q, 'history.undo');
    expect(tracks(q)[0]).toEqual(['ruler', undefined]);
    expect(tracks(q)).toContainEqual(['tests.b', 44]);
  });

  it('another structure has none of it; another assembly keeps the tracks’', async () => {
    const q = await make(values('tests.a'));
    const a = await load(q, assemblyCif(3, 40));
    await run(q, 'sequence.add-track', { structure: a, track: 'tests.a' });
    await edit(q, set('tests.a', 'hidden', true));
    const units = () => find(root(q), (n) => n.kind === 'unit').length;
    expect(units()).toBe(3);
    await run(q, 'structure.set-assembly', { structure: a, assembly: 'model' });
    expect(units()).toBe(1);
    expect(tracks(q)).toContainEqual(['tests.a', 'hidden']);
    const b = await load(q, assemblyCif(1, 40).replaceAll('ASM', 'BSM'));
    await run(q, 'sequence.show', { structure: b });
    await run(q, 'sequence.add-track', { structure: b, track: 'tests.a' });
    expect(tracks(q)).toContainEqual(['tests.a', undefined]);
  });

  it('a track left out meanwhile (its read failed) is as it was left when it is there again', async () => {
    let fail = false;
    const read = new Set<object>();
    const q = await make(
      values('tests.a', {
        prepare: ({ data }) =>
          read.has(data!.model)
            ? undefined
            : Promise.resolve().then(() => {
                if (fail) throw new Error('offline');
                read.add(data!.model);
              }),
        layer: ({ data }) => {
          if (!read.has(data!.model)) throw new Error('not read');
          return { values: () => 1 };
        },
      }),
    );
    const structure = await load(q, modelsCif(2));
    await run(q, 'sequence.add-track', { structure, track: 'tests.a' });
    await edit(q, set('tests.a', 'height', 44));
    fail = true;
    await run(q, 'structure.set-model', { structure, model: 1 });
    expect(tracks(q).map(([id]) => id)).not.toContain('tests.a');
    fail = false;
    await run(q, 'sequence.add-track', { structure, track: 'tests.a' });
    expect(tracks(q)).toContainEqual(['tests.a', 44]);
  });
});

/** `assemblyCif`'s chain under operators 1 and 2 in assembly 1, 3 and 4 in assembly 2; their names are the same. */
const twoAssemblies = () =>
  assemblyCif(4, 40)
    .replace("1 'author_defined_assembly'", "1 'author_defined_assembly'\n2 'author_defined_assembly'")
    .replace("1 '(1-4)' A", "1 '(1-2)' A\n2 '(3-4)' A");
const other = (cif: string) => cif.replaceAll('ASM', 'BSM');
const saved = async (q: StructPluginInternals) => ((await run(q, 'session.save')) as any).value.bytes as Uint8Array;
const ids = (q: StructPluginInternals) => tracks(q).map(([id]) => id);

describe('the edits are the structure’s', () => {
  const Hidden = ['tests.a', 'hidden'];
  const Shown = ['tests.a', undefined];
  async function edited() {
    const q = await make(values('tests.a'));
    const structure = await load(q, modelsCif(1));
    await run(q, 'sequence.add-track', { structure, track: 'tests.a' });
    return { q, structure };
  }

  it('another entry under its ref has none of them; the first one back has', async () => {
    const { q, structure } = await edited();
    await edit(q, set('tests.a', 'hidden', true));
    const { data } = q.host.engine.state;
    const raw = [...data.cells.values()].find((c) => typeof (c.transform.params as any)?.data === 'string')!;
    const update = async (cif: string) => {
      const params = { ...(raw.transform.params as object), data: cif };
      await q.host.engine.runTask(data.updateTree(data.build().to(raw.transform.ref).update(params)));
      await q.settle();
    };
    await update(other(modelsCif(1, 90)));
    expect(q.models.scene.structureData(structure)?.model.entryId).toBe('BSM');
    expect(q.models.sequence.structure.value).toBe(structure);
    expect(find(root(q), (n) => n.kind === 'sequence')[0].params?.letters).toHaveLength(90);
    expect(tracks(q)).toContainEqual(Shown);
    await update(modelsCif(1));
    expect(tracks(q)).toContainEqual(Hidden);
  });

  it('another structure shown and back: there, each once; the steps go back whichever is shown', async () => {
    const { q, structure: a } = await edited();
    await edit(q, set('tests.a', 'hidden', true));
    await edit(q, set('tests.a', 'height', 44));
    const b = await load(q, other(modelsCif(1)));
    const show = (structure: string) => run(q, 'sequence.show', { structure });
    await show(b);
    expect(ids(q)).not.toContain('tests.a');
    await show(a);
    expect(tracks(q)).toContainEqual(Hidden);
    expect(Object.values(q.models.sequence.state.edits.value.own).map((l) => l.length)).toEqual([2]);
    // B's load is the last step: back over it, then A's edit undone while A is shown
    await run(q, 'history.undo');
    await run(q, 'history.undo');
    await show(a);
    expect(tracks(q)).toContainEqual(Hidden);
    expect(find(root(q), (n) => n.id === 'tests.a')[0].params?.height).toBeUndefined();
    await run(q, 'history.redo');
    expect(find(root(q), (n) => n.id === 'tests.a')[0].params?.height).toBe(44);
  });

  it('a step of a structure not shown changes its edits, and its band has them when it is shown', async () => {
    const q = await make(values('tests.a'));
    const a = await load(q, modelsCif(1));
    const b = await load(q, other(modelsCif(1)));
    const show = (structure: string) => run(q, 'sequence.show', { structure });
    await show(a);
    await run(q, 'sequence.add-track', { structure: a, track: 'tests.a' });
    await edit(q, set('tests.a', 'hidden', true));
    await show(b);
    await run(q, 'history.undo');
    expect(q.models.sequence.structure.value).toBe(b);
    await show(a);
    expect(tracks(q)).toContainEqual(Shown);
    // done with B shown, A shown now
    await run(q, 'history.redo');
    expect(tracks(q)).toContainEqual(Hidden);
  });

  it('a session gives what it saved, in the same plugin and in a fresh one', async () => {
    const { q, structure } = await edited();
    const clean = await saved(q);
    await edit(q, set('tests.a', 'hidden', true));
    await edit(q, { op: 'move', at: [...Section, 'tests.a'], parent: Section, place: { after: null } });
    await edit(q, set('letters', 'height', 60));
    const changed = tracks(q);
    const dirty = await saved(q);
    await run(q, 'session.open', { data: clean });
    expect(q.models.sequence.structure.value).toBe(structure);
    expect(tracks(q)).toContainEqual(Shown);
    await run(q, 'history.undo');
    expect(tracks(q)).toEqual(changed);
    await run(q, 'session.open', { data: clean });
    await run(q, 'session.open', { data: dirty });
    expect(tracks(q)).toEqual(changed);
    await q.dispose();

    const fresh = await make(values('tests.a'));
    await run(fresh, 'session.open', { data: dirty });
    // saved again before the band shows anything, too
    const again = await saved(fresh);
    await run(fresh, 'sequence.show', { structure });
    expect(tracks(fresh)).toEqual(changed);
    await run(fresh, 'session.open', { data: clean });
    expect(tracks(fresh)).toContainEqual(Shown);
    await run(fresh, 'session.open', { data: again });
    expect(tracks(fresh)).toEqual(changed);
  });

  it('a session saved with no band set takes the edits made since', async () => {
    const q = await make();
    await load(q, modelsCif(1));
    const clean = await saved(q);
    await edit(q, set('letters', 'height', 60));
    await run(q, 'session.open', { data: clean });
    expect(tracks(q)).toContainEqual(['letters', undefined]);
  });

  it('an edit of one copy is not another copy’s, though their operators’ names are the same', async () => {
    const q = await make(values('tests.a'));
    const structure = await load(q, twoAssemblies());
    await run(q, 'sequence.set-chains', { structure, chains: 'all', apart: true });
    await run(q, 'sequence.add-track', { structure, track: 'tests.a' });
    const names = () => q.models.scene.structureData(structure)!.units.map((u) => u.conformation.operator.name);
    const hidden = () => tracks(q).filter(([, v]) => v === 'hidden').length;
    const first = names();
    await edit(q, { op: 'set', at: ['views', 'main', 'u1', 'tests.a'], key: 'hidden', value: true });
    expect(hidden()).toBe(1);
    await run(q, 'structure.set-assembly', { structure, assembly: '2' });
    expect(names()).toEqual(first);
    expect(hidden()).toBe(0);
    await run(q, 'structure.set-assembly', { structure, assembly: '1' });
    expect(hidden()).toBe(1);
    // moved as a whole: the same copies, so nothing is described again, and an edit made is still theirs after
    const update = vi.spyOn(q.models.sequence.current!, 'update');
    await run(q, 'move.nudge', { ref: structure, by: [7, 0, 0], turn: { axis: [0, 1, 0], angle: 30 } });
    expect(update).not.toHaveBeenCalled();
    await run(q, 'structure.set-assembly', { structure, assembly: '2' });
    await run(q, 'structure.set-assembly', { structure, assembly: '1' });
    expect(hidden()).toBe(1);
  });

  it('a track added after a move is last; the band’s own order or color set since is the band’s', async () => {
    const q = await make(values('tests.a'), values('tests.b'), values('tests.c'));
    const structure = await load(q, modelsCif(1));
    const setTracks = (...list: string[]) => run(q, 'sequence.set-tracks', { structure, tracks: list });
    await setTracks('ruler', 'letters', 'tests.a', 'tests.b');
    await edit(q, { op: 'move', at: [...Section, 'tests.b'], parent: Section, place: { after: null } });
    await run(q, 'sequence.add-track', { structure, track: 'tests.c' });
    expect(ids(q)).toEqual(['tests.b', 'ruler', 'letters', 'tests.a', 'tests.c']);
    await setTracks('tests.c', 'tests.a', 'ruler', 'letters', 'tests.b');
    expect(ids(q)).toEqual(['tests.c', 'tests.a', 'ruler', 'letters', 'tests.b']);
    const letters = () => find(root(q), (n) => n.kind === 'layer' && n.id === 'letters')[0].params?.color as any;
    const at = [...Section, 'letters', 'letters'];
    await edit(q, { op: 'set', at, key: 'color', value: '#d62728' });
    await run(q, 'sequence.set-colors', { structure, theme: 'hydrophobicity' });
    expect(JSON.stringify(letters())).toContain('hydrophobicity');
  });

  it('the starts are bounded, the one changed longest ago first; a structure in the scene keeps its own', () => {
    const edits: BandEdits = [{ op: { op: 'set', at: ['views'], key: 'hidden', value: true } }];
    const scene: { ref: string; of: string }[] = [];
    let kept = NoneKept;
    const change = (of: string) => (kept = changeEdits(kept, { ref: `r${of}`, of }, [...edits], scene, () => true));
    for (let i = 0; i < MaxStarts; i++) change(`e${i}`);
    // loaded with a start that then goes
    scene.push({ ref: 'a', of: 'e1' });
    change('e0');
    change('one more');
    const starts = Object.keys(kept.starts);
    expect([starts.length, starts.includes('e0'), starts.includes('e1')]).toEqual([MaxStarts, true, false]);
    expect(editsFor(kept, scene[0])).toEqual(edits);
  });

  it('two copies of an entry start alike, then each goes its own way; showing one changes neither', async () => {
    const { q, structure: a } = await edited();
    const show = (structure: string) => run(q, 'sequence.show', { structure });
    await edit(q, set('letters', 'height', 30));
    const c = await load(q, modelsCif(1));
    await show(a);
    await edit(q, set('tests.a', 'height', 44));
    // C, which has no such track, shown by a focus in it
    await run(q, 'focus.set', { target: { structures: [c], select: { address: 'A:5' } } });
    expect(q.models.sequence.structure.value).toBe(c);
    expect(tracks(q)).toContainEqual(['letters', 30]);
    await run(q, 'sequence.add-track', { structure: c, track: 'tests.a' });
    expect(tracks(q)).toContainEqual(Shown);
    await edit(q, set('tests.a', 'hidden', true));
    const bytes = await saved(q);
    await run(q, 'sequence.remove-track', { structure: c, track: 'tests.a' });
    for (const _ of [0, 1]) {
      await show(a);
      expect(tracks(q)).toContainEqual(['tests.a', 44]);
      await run(q, 'session.open', { data: bytes });
      await show(c);
      expect(tracks(q)).toContainEqual(Hidden);
    }
  });

  it('a session keeps which list a new copy starts from: the one changed last, a copy gone since too', async () => {
    const { q, structure: a } = await edited();
    const height = async (structure: string, value: number) => {
      await run(q, 'sequence.show', { structure });
      await edit(q, set('letters', 'height', value));
    };
    const starts = async () => {
      await run(q, 'session.open', { data: await saved(q) });
      const structure = await load(q, modelsCif(1));
      await run(q, 'sequence.show', { structure });
      const height = tracks(q).find(([id]) => id === 'letters')![1];
      await run(q, 'structure.remove', { structure });
      return height;
    };
    const c = await load(q, modelsCif(1));
    await height(c, 30);
    await height(a, 40);
    expect(await starts()).toBe(40);
    await height(c, 50);
    await run(q, 'structure.remove', { structure: c });
    expect(await starts()).toBe(50);
    await run(q, 'sequence.show', { structure: a });
    expect(tracks(q)).toContainEqual(['letters', 40]);
  });

  it('a track that comes late has what was changed in it, whatever was changed meanwhile', async () => {
    let on = true;
    const q = await make(values('tests.a', { version: () => on, layer: () => (on ? { values: () => 1 } : undefined) }));
    const structure = await load(q, modelsCif(1));
    await run(q, 'sequence.add-track', { structure, track: 'tests.a' });
    const again = async (now: boolean) => {
      on = now;
      await run(q, 'sequence.show', { structure: null });
      await run(q, 'sequence.show', { structure });
    };
    await edit(q, set('tests.a', 'hidden', true));
    await edit(q, { op: 'move', at: [...Section, 'letters'], parent: Section, place: { after: 'tests.a' } });
    const all = tracks(q);
    await again(false);
    expect(ids(q)).toEqual(['ruler', 'secondary', 'letters']);
    await edit(q, set('ruler', 'height', 20));
    await again(true);
    expect(tracks(q)).toEqual(all.map(([id, v]) => [id, id === 'ruler' ? 20 : v]));
  });

  it('a chain is named by an address, never by words', async () => {
    const q = await make(values('tests.a'));
    const structure = await load(q, assemblyCif(2, 40));
    await run(q, 'sequence.add-track', { structure, track: 'tests.a' });
    await edit(q, set('tests.a', 'label', 'snRNP u1'));
    await run(q, 'structure.set-assembly', { structure, assembly: 'model' });
    expect(find(root(q), (n) => n.id === 'tests.a')[0].params?.label).toBe('snRNP u1');
  });
});

describe('a track stopped while it is read', () => {
  it('is not added, and nobody waits for the read', async () => {
    let signal: AbortSignal | undefined;
    const prepare: SequenceTrackProvider['prepare'] = (c) => ((signal = c.signal), new Promise(() => {}));
    const q = await make(values('tests.a', { prepare }));
    const structure = await load(q, modelsCif(1));
    const stop = new AbortController();
    const args = { structure, track: 'tests.a' };
    const going = q.commands.run('sequence.add-track', args, { signal: stop.signal } as never);
    await vi.waitFor(() => expect(signal).toBeDefined());
    stop.abort();
    expect(await going).toMatchObject({ ok: false, code: 'aborted' });
    expect(q.models.sequence.band(structure).tracks).not.toContain('tests.a');
  });
});
