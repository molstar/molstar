/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The rule of the edits (plugin › Sequence › Tracks, Edits) against the band: loads, copies, switches, another entry
// under a ref, edits, moves, the band's commands, undo, redo and sessions at random, each structure shown after each. No DOM.

import type { Node } from '@molstar/core/repr/tree';
import { afterEach, describe, expect, it } from 'vitest';
import type { LoadResult } from '../../../load/types.js';
import type { StructPluginInternals } from '../../../plugin.js';
import type { SequenceTrackProvider } from '../../../spec.js';
import { DefaultStructPluginSpec } from '../../../spec-default.js';
import { testStructPlugin } from '../../../testing.js';
import { assemblyCif } from './copies.js';

let p: StructPluginInternals | undefined;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});

/** Two assemblies of a chain, two copies each under operators of the same names: a copy is `<assembly>` of `u1`. */
const entryCif = (entry: string) =>
  assemblyCif(4, 20)
    .replace("1 'author_defined_assembly'", "1 'author_defined_assembly'\n2 'author_defined_assembly'")
    .replace("1 '(1-4)' A", "1 '(1-2)' A\n2 '(3-4)' A")
    .replaceAll('ASM', entry);

/** What a person changed: heights by track, a label by copy, the letters' color (over the band's scheme), the order. */
interface Edits {
  readonly values?: Readonly<Record<string, number>>;
  readonly color?: { readonly value: string; readonly over: string };
  readonly moved?: true;
}
interface Said {
  readonly entry: string;
  /** The band's tracks; the order they are shown in, where the rule says it in a line (none: not looked at). */
  readonly tracks: readonly string[];
  readonly order?: readonly string[];
  readonly scheme: string;
  readonly assembly: string;
  readonly edits: Edits;
  /** Whether they are its own by now, not what it started from; its own as another entry, which was under its ref. */
  readonly own?: true;
  readonly others: Readonly<Record<string, Edits>>;
}
/**
 * The rule: a structure's edits are its own once they or another copy's are changed; what one with none of its own starts
 * from is its entry's list changed last.
 */
interface Rule {
  readonly all: Readonly<Record<string, Said>>;
  readonly starts: Readonly<Record<string, Edits>>;
}
const ownIn = (all: Rule['all'], entry: string): Rule['all'] =>
  Object.fromEntries(Object.entries(all).map(([ref, s]) => [ref, s.entry === entry ? { ...s, own: true } : s]));
const change = (r: Rule, ref: string, to: Partial<Said>): Rule => {
  const all = { ...r.all, [ref]: { ...r.all[ref], ...to } };
  if (!to.edits) return { ...r, all };
  const { entry } = r.all[ref];
  return { all: ownIn(all, entry), starts: { ...r.starts, [entry]: to.edits } };
};
const any = (e: Edits | undefined) => !!e && (!!Object.keys(e.values ?? {}).length || !!e.color || !!e.moved);
/** A session holds the structures there: their edits, and their entries' starts. */
const opened = ({ all, starts }: Rule): Rule => {
  let out: Rule['all'] = Object.fromEntries(
    Object.entries(all).map(([ref, { own: _, ...s }]) => [ref, { ...s, others: {} }]),
  );
  const kept: Record<string, Edits> = {};
  for (const { entry, edits } of Object.values(all)) {
    if (starts[entry]) kept[entry] = starts[entry];
    if (any(edits) || any(starts[entry])) out = ownIn(out, entry);
  }
  return { all: out, starts: kept };
};
const without = (values: Edits['values'], id: string) =>
  Object.fromEntries(Object.entries(values ?? {}).filter(([k]) => k !== id));

/** Numbers of 0 to `n - 1`, the same for a seed. */
const numbers = (seed: number) => (n: number) => {
  seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0;
  return Math.floor((seed / 2 ** 32) * n);
};

async function check(seed: number, steps: number) {
  const next = numbers(seed);
  const pick = <T>(list: readonly T[]) => list[next(list.length)];
  // `tests.b`: an extension that comes and goes
  let on = true;
  const track = (id: string, is: () => boolean): SequenceTrackProvider => ({
    id,
    label: id,
    version: is,
    layer: () => (is() ? { values: () => 1 } : undefined),
  });
  const sequenceTracks = [track('tests.a', () => true), track('tests.b', () => on)];
  p = (await testStructPlugin({
    features: [...DefaultStructPluginSpec().features!, { id: 'tests', title: 'Tests', sequenceTracks }],
    replace: true,
  })) as StructPluginInternals;
  const q = p;
  const run = async (id: string, args: object = {}) => {
    const r = await q.commands.run(id as never, args as never);
    if (!r.ok) throw new Error(`${id}: ${r.message}`);
    await q.settle();
    return r.value as any;
  };
  const child = (...path: string[]) =>
    path.reduce<Node | undefined>(
      (n, id) => n?.children?.find((c) => c.id === id),
      q.models.sequence.current!.spec.root.value,
    );
  const show = async (structure: string) => {
    await run('sequence.show', { structure: null });
    await run('sequence.show', { structure });
  };
  const Section = ['views', 'main', 'structure'];
  const Copy = ['data', 'structure', 'u1'];
  const Letters = [...Section, 'letters', 'letters'];

  let rule: Rule = { all: {}, starts: {} };
  const past: Rule[] = [];
  let future: Rule[] = [];
  let session: { bytes: Uint8Array; rule: Rule } | undefined;
  const log: string[] = [];
  let last = '';
  const step = (to: Rule) => {
    past.push(rule);
    future = [];
    rule = to;
  };
  const edit = async (op: object) => {
    const r = await q.models.sequence.current!.spec.edit('Edit', (e) => void e.apply({ ops: [op] } as never));
    expect(r.changed, `seed ${seed}\n${log.join('\n')}`).toBe(true);
    await q.settle();
  };
  const shown = (tracks: readonly string[]) => tracks.filter((t) => t !== 'tests.b' || on);
  const Ops: Record<string, (ref: string, said: Said, i: number) => Promise<unknown>> = {
    async load() {
      if (Object.keys(rule.all).length > 1) return;
      const entry = pick(['ASM', 'BSM']);
      const r = (await run('data.load-data', { data: entryCif(entry), format: 'mmcif' })) as LoadResult;
      const tracks = q.models.sequence.band(r.structures[0]).tracks.filter((t) => t !== 'ruler');
      const edits = rule.starts[entry] ?? {};
      const said = { entry, tracks, scheme: '', assembly: '1', edits, others: {} };
      step({
        ...rule,
        all: { ...rule.all, [r.structures[0]]: { ...said, ...(edits.moved ? {} : { order: tracks }) } },
      });
    },
    async value(ref, said, i) {
      await show(ref);
      const id = pick([...shown(said.tracks), ...(said.assembly === 'model' ? [] : ['u1', 'u1'])]);
      const value = 20 + i;
      if (id === 'u1') await edit({ op: 'set', at: Copy, key: 'label', value: `${value}` });
      else await edit({ op: 'set', at: [...Section, id], key: 'height', value });
      const key = id === 'u1' ? said.assembly : id;
      step(change(rule, ref, { edits: { ...said.edits, values: { ...said.edits.values, [key]: value } } }));
    },
    async color(ref, said, i) {
      if (!said.tracks.includes('letters')) return;
      await show(ref);
      const value = `#0000${20 + i}`;
      await edit({ op: 'set', at: Letters, key: 'color', value });
      step(change(rule, ref, { edits: { ...said.edits, color: { value, over: said.scheme } } }));
    },
    async move(ref, said) {
      const { order } = said;
      if (!order || shown(order).length < order.length || order.length < 2) return;
      const id = pick(order);
      const rest = order.filter((t) => t !== id);
      // often after the track that goes
      const at = next(2) && id !== 'tests.b' ? rest.indexOf('tests.b') + 1 : next(rest.length + 1);
      const to = [...rest.slice(0, at), id, ...rest.slice(at)];
      if (`${to}` === `${order}` || `${to}` === `${said.tracks}`) return;
      await show(ref);
      const place = { after: at ? rest[at - 1] : 'ruler' };
      await edit({ op: 'move', at: [...Section, id], parent: Section, place });
      step(change(rule, ref, { order: to, edits: { ...said.edits, moved: true } }));
    },
    async track(ref, said) {
      const id = pick(['tests.a', 'tests.b', 'tests.b', 'letters']);
      const { values, color, moved } = said.edits;
      if (said.tracks.includes(id)) {
        const had = values?.[id] !== undefined || (id === 'letters' && !!color);
        // (whether one of its moves ends too is more than a line)
        if (moved && !had) return;
        await run('sequence.remove-track', { structure: ref, track: id });
        const tracks = said.tracks.filter((t) => t !== id);
        const edits = { ...said.edits, values: without(values, id), ...(id === 'letters' ? { color: undefined } : {}) };
        const order = moved ? undefined : tracks;
        step(change(rule, ref, had ? { tracks, order, edits } : { tracks, order }));
      } else if (id !== 'tests.b' || on) {
        await run('sequence.add-track', { structure: ref, track: id });
        step(change(rule, ref, { tracks: [...said.tracks, id], order: said.order && [...said.order, id] }));
      }
    },
    async tracks(ref, said) {
      if (said.tracks.length < 2) return;
      // there and back: a move of before must not come back with the order it was made in
      const [first, second, ...rest] = said.tracks;
      const tracks = [second, first, ...rest];
      await run('sequence.set-tracks', { structure: ref, tracks: ['ruler', ...tracks] });
      const { moved, ...edits } = said.edits;
      step(change(rule, ref, moved ? { tracks, order: tracks, edits } : { tracks, order: tracks }));
    },
    async colors(ref, said) {
      const scheme = pick(['', 'hydrophobicity', 'uniform'].filter((t) => t !== said.scheme));
      await run('sequence.set-colors', { structure: ref, theme: scheme || 'default' });
      const { color, ...edits } = said.edits;
      step(change(rule, ref, color ? { scheme, edits } : { scheme }));
    },
    async assembly(ref, said) {
      const assembly = pick(['1', '2', 'model'].filter((a) => a !== said.assembly));
      await run('structure.set-assembly', { structure: ref, assembly });
      step(change(rule, ref, { assembly }));
    },
    async replace(ref, said) {
      // two in a row are one step
      if (last === 'replace') return;
      const entry = said.entry === 'ASM' ? 'BSM' : 'ASM';
      const { cells } = q.host.engine.state.data;
      let cell = cells.get(ref)!;
      while (typeof (cell.transform.params as any)?.data !== 'string') cell = cells.get(cell.transform.parent)!;
      await run('state.update', { ref: cell.transform.ref, params: { data: entryCif(entry) } });
      const { own: _, ...rest } = said;
      const own = said.others[entry] && { own: true as const };
      const edits = said.others[entry] ?? rule.starts[entry] ?? {};
      const others = said.own ? { ...said.others, [said.entry]: said.edits } : said.others;
      const all = {
        ...rule.all,
        [ref]: { ...rest, ...own, entry, edits, others, order: edits.moved ? undefined : said.tracks },
      };
      step({ ...rule, all });
    },
    async late() {
      on = !on;
    },
    async undo() {
      if (!past.length) return;
      await run('history.undo');
      future.push(rule);
      rule = past.pop()!;
    },
    async redo() {
      if (!future.length) return;
      await run('history.redo');
      past.push(rule);
      rule = future.pop()!;
    },
    async save() {
      session = { bytes: (await run('session.save')).bytes, rule };
    },
    async open() {
      if (!session) return;
      await run('session.open', { data: session.bytes });
      step(opened(session.rule));
    },
  };
  const Often = [
    'value',
    'value',
    'move',
    'move',
    'track',
    'track',
    'track',
    'tracks',
    'tracks',
    'assembly',
    'assembly',
    'late',
    'late',
    'undo',
    'save',
  ];
  const names = [...Object.keys(Ops), ...Often];

  for (let i = 0; i < steps; i++) {
    const refs = Object.keys(rule.all);
    const ref = refs.length ? pick(refs) : '';
    const op = refs.length ? pick(names) : 'load';
    log.push(`${op} ${refs.indexOf(ref)}`);
    await Ops[op](ref, rule.all[ref], i);
    last = op;
    for (const [structure, { tracks, order, scheme, assembly, edits }] of Object.entries(rule.all)) {
      await show(structure);
      const color = child(...Letters)?.params?.color;
      const has = {
        heights: shown(tracks).map((id) => [id, child(...Section, id)?.params?.height]),
        label: Number(child(...Copy)?.params?.label) || undefined,
        color: String(color).startsWith('#') ? color : undefined,
        order: order && child(...Section)?.children?.flatMap(({ id }) => (tracks.includes(id!) ? [id] : [])),
      };
      const says = {
        heights: shown(tracks).map((id) => [id, edits.values?.[id]]),
        label: edits.values?.[assembly],
        color: tracks.includes('letters') && edits.color?.over === scheme ? edits.color.value : undefined,
        order: order && shown(order),
      };
      expect(has, `seed ${seed}, ${Object.keys(rule.all).indexOf(structure)}:\n${log.join('\n')}`).toEqual(says);
    }
  }
}

describe('the edits, at random', () => {
  // these four fail when a new order leaves the moves, a moved unit goes, a moved track forgets what it was after, or a
  // session drops a copy's own list; MOLSTAR_SEQUENCE_EDITS_SEEDS=80 runs seeds 1 to 80
  const many = Number(process.env.MOLSTAR_SEQUENCE_EDITS_SEEDS ?? 0);
  const seeds = many ? Array.from({ length: many }, (_, i) => i + 1) : [3, 12, 25, 26];
  for (const seed of seeds) it(`seed ${seed}`, () => check(seed, 60));
});
