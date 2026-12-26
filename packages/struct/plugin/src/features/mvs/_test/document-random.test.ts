/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import type { Structure as Molecule } from '@molstar/model/model/structure';
import { StructureElement, StructureProperties } from '@molstar/model/model/structure';
import { StateTransform } from '@molstar/core/state';
import { mvsDocumentPrefix } from '@molstar/mvs/load-document';
import { Bcif, Crn, type CuedAssets, cuedPlugin, metadata, mvsx } from '../../../_test/cued-assets.js';
import type { LoadResult } from '../../../load/types.js';
import type { StructPluginInternals } from '../../../plugin.js';
import { standInCanvasHost } from '../../../testing-canvas.js';
import {
  type Doc,
  type Look,
  line,
  lineOf,
  linesOf,
  look,
  type Name,
  Names,
  newWorld,
  type Part,
  type PartNow,
  partLine,
  type Scene,
  type Structure,
  type StructureNow,
  update,
  type World,
} from './document-rule.js';

// Documents of an app over a whole plugin, at random, held to the rule (`document-rule.ts`): updates between what a
// person and the app do, undo, a session (here and in another plugin), a canvas that comes later, files that fail,
// stops, updates that overtake each other. Equal structures and parts are common on purpose: a wrong identity shows by
// the app's parts and the person's changes.

/** A small deterministic generator (mulberry32). */
const random = (seed: number) => () => {
  seed = (seed + 0x6d2b79f5) | 0;
  let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
  t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
  return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
};

const Colors = { red: 0xff0000, green: 0x008000, blue: 0x0000ff, yellow: 0xffff00, person: 0x123456 };
const nameOf = (color: number) => Object.entries(Colors).find(([, c]) => c === color)?.[0] ?? `#${color.toString(16)}`;

/** In an archive: the document that names it is an `.mvsx`. */
const Zipped = 'in.cif';

function generator(seed: number) {
  const next = random(seed);
  const pick = <T>(xs: readonly T[]) => xs[Math.floor(next() * xs.length)];
  const chance = (p: number) => next() < p;
  let mark = 0;
  /** The structure somebody changed last: the page's next change is often of it. */
  const last = { mark: 0 };
  const part = (): Part => ({
    at: pick([1, 2, 3]),
    color: pick(['red', 'green', 'blue']),
    type: pick(['ball_and_stick', 'spacefill']),
    size: chance(0.8) ? 1 : 2,
    opacity: chance(0.8) ? 1 : 0.5,
  });
  const some = <T>(max: number, f: () => T) => Array.from({ length: Math.floor(next() * (max + 1)) }, f);
  const structure = (): Structure => ({
    mark: ++mark,
    url: chance(0.7) ? Crn : chance(0.8) ? Bcif : Zipped,
    moved: chance(0.2),
    parts: some(3, part),
  });
  /** A `ref` is one node's. */
  const named = (doc: Doc): Doc => {
    const used = new Set<string>();
    for (const n of [...doc.structures, ...doc.structures.flatMap((s) => s.parts)])
      if (n.ref && used.has(n.ref)) delete n.ref;
      else if (n.ref) used.add(n.ref);
    return doc;
  };
  const doc = (): Doc => ({ structures: some(3, structure) });
  const changeLook = (p: Look, to: Look) => {
    const key = pick(['color', 'color', 'size', 'opacity'] as const);
    if (key === 'color') p.color = to.color;
    else if (key === 'size') p.size = p.size === 1 ? 2 : 1;
    else p.opacity = p.opacity === 1 ? 0.5 : 1;
  };
  /** One thing kept, moved, added, dropped, copied or changed. */
  const close = (d: Doc): Doc => {
    const out = structuredClone(d);
    const what = pick([
      'add',
      'drop',
      'move',
      'copy',
      'copy',
      'change',
      'change',
      'change',
      'canvas',
      'camera',
      'keep',
      'ref',
    ]);
    if (what === 'canvas') {
      if (out.background && chance(0.5)) delete out.background;
      else out.background = pick(['red', 'green', 'blue']);
      return out;
    }
    if (what === 'camera') {
      if (out.camera && chance(0.5)) delete out.camera;
      else out.camera = 1 + Math.floor(next() * 50);
      return out;
    }
    const theirs = chance(0.6) ? out.structures.findIndex((s) => s.mark === last.mark) : -1;
    const inside =
      out.structures.length && chance(0.6) ? (out.structures[theirs] ?? pick(out.structures)).parts : undefined;
    if (what === 'change' && inside?.length) {
      const p = pick(inside);
      if (chance(0.35)) p.type = part().type;
      else changeLook(p, part());
      return out;
    }
    const list = (inside ?? out.structures) as (Part | Structure)[];
    const i = !inside && theirs >= 0 ? theirs : Math.floor(next() * list.length);
    const at = Math.floor(next() * (list.length + 1));
    const isFull = list.length > (inside ? 3 : 4);
    if (what === 'add' && !isFull) list.splice(at, 0, inside ? part() : structure());
    if (!list.length) return out;
    if (what === 'drop') list.splice(i, 1);
    if (what === 'move') list.splice(at, 0, ...list.splice(i, 1));
    if (what === 'copy' && !isFull) {
      const copy = structuredClone(list[i]);
      delete copy.ref;
      for (const p of (copy as Structure).parts ?? []) delete p.ref;
      if ('mark' in copy) copy.mark = ++mark;
      list.splice(at, 0, copy);
    }
    if (what === 'ref') list[i].ref = `r${++mark}`;
    if (what === 'change' && !inside) (list[i] as Structure).moved = !(list[i] as Structure).moved;
    return named(out);
  };
  return { next, pick, chance, doc, close, last };
}

const written = (d: Doc) =>
  JSON.stringify({
    metadata,
    root: {
      kind: 'root',
      children: [
        ...d.structures.map((s) => ({
          kind: 'download',
          params: { url: s.url },
          children: [
            {
              kind: 'parse',
              params: { format: s.url === Bcif ? 'bcif' : 'mmcif' },
              children: [
                {
                  kind: 'structure',
                  params: { type: 'model' },
                  ...(s.ref ? { ref: s.ref } : {}),
                  children: [
                    ...(s.moved ? [{ kind: 'transform', params: { translation: [5, 0, 0] } }] : []),
                    ...s.parts.map((p) => ({
                      kind: 'component',
                      params: { selector: { label_asym_id: 'A', label_seq_id: p.at } },
                      ...(p.ref ? { ref: p.ref } : {}),
                      children: [
                        {
                          kind: 'representation',
                          params: { type: p.type, size_factor: p.size },
                          children: [
                            { kind: 'color', params: { color: p.color } },
                            { kind: 'opacity', params: { opacity: p.opacity } },
                          ],
                        },
                      ],
                    })),
                  ],
                },
              ],
            },
          ],
        })),
        ...(d.background ? [{ kind: 'canvas', params: { background_color: d.background } }] : []),
        ...(d.camera
          ? [{ kind: 'camera', params: { target: [d.camera, 0, 0], position: [d.camera, 0, 50], up: [0, 1, 0] } }]
          : []),
      ],
    },
  });

let p: StructPluginInternals;
let assets: CuedAssets;
afterEach(() => p?.dispose());

const data = () => p.host.engine.state.data;
const kindOf = (t: StateTransform) => t.transformer.id.split('.')[1];
const run = async (id: string, args: object = {}) => {
  const r = await p.commands.run(id as 'history.undo', args as never);
  if (!r.ok) throw new Error(`${id}: ${r.message}`);
  await p.settle();
  return r;
};
type Wish = { camera?: 'apply' | 'keep' | 'orientation'; retry?: boolean };
const dataOf = async (d: Doc): Promise<string | Uint8Array> =>
  d.structures.some((s) => s.url === Zipped) ? mvsx(written(d), { [Zipped]: '1crn.cif' }) : written(d);
const load = async (d: Doc, more: Wish = {}, options?: object, document: Name = 'main') =>
  send(await dataOf(d), more, options, document);
const send = async (data: string | Uint8Array, more: Wish = {}, options?: object, document: Name = 'main') => {
  const r = await p.api.data.loadMvs({ data, document, readAs: 'host', ...more } as never, options as never);
  return r as {
    ok: boolean;
    message?: string;
    value?: LoadResult & { overtaken?: boolean };
    result?: { changed?: boolean };
  };
};

interface Actual {
  name: Name;
  ref: string;
  parts: { ref: string; look: string }[];
  line: string;
}
/** The document's structures as they are, by what they show. */
function actual(): Actual[] {
  const { tree, cells } = data();
  const below = (ref: string): StateTransform[] => {
    const out: StateTransform[] = [];
    for (const c of tree.children.get(ref).toArray()) out.push(tree.transforms.get(c), ...below(c));
    return out;
  };
  const named = (ts: StateTransform[]) =>
    ts
      .flatMap((t) => t.tags ?? [])
      .find((t) => t.startsWith('mvs-ref:'))
      ?.slice(8);
  const out: Actual[] = [];
  for (const c of cells.values()) {
    if (kindOf(c.transform) !== 'structure-from-model') continue;
    const name = Names.find((n) => c.transform.ref.startsWith(mvsDocumentPrefix(n)))!;
    let url = '';
    for (let t = c.transform; t.ref !== StateTransform.RootRef; t = tree.transforms.get(t.parent))
      if (kindOf(t) === 'download') url = (t.params as { url: { url: string } | string }).url as string;
    if (typeof url !== 'string') url = (url as { url: string }).url;
    const all = below(c.transform.ref);
    const moves = all.filter((t) => kindOf(t) === 'transform-structure-conformation');
    const parts: Actual['parts'] = [];
    const apps: number[] = [];
    const looks: string[] = [];
    for (const t of all) {
      if (kindOf(t) !== 'structure-component') continue;
      const { label } = t.params as { label: string };
      if (label.startsWith('app ')) {
        apps.push(Number(label.slice(4)));
        continue;
      }
      const l = StructureElement.Location.create(cells.get(t.ref)!.obj!.data as Molecule);
      l.unit = l.structure.units[0];
      l.element = l.unit.elements[0];
      const at = StructureProperties.residue.label_seq_id(l);
      const [r] = below(t.ref);
      expect(cells.get(r.ref)!.status).toBe('ok');
      const { type, colorTheme, sizeTheme } = r.params as {
        type: { name: string; params: { alpha: number } };
        colorTheme: { params: { value: number } };
        sizeTheme: { params: { value?: number; scale?: number } };
      };
      const hidden = !!r.state.isHidden;
      const said = {
        at,
        type: type.name === 'spacefill' ? 'spacefill' : 'ball_and_stick',
        ref: named([t]),
      };
      const size = sizeTheme.params.value ?? sizeTheme.params.scale!;
      looks.push(partLine(said, { color: nameOf(colorTheme.params.value), size, opacity: type.params.alpha }, hidden));
      parts.push({ ref: t.ref, look: looks.at(-1)! });
    }
    const own = [c.transform, ...moves];
    const at = { url, moved: moves.length > 0, ref: named(own) };
    out.push({ name, ref: c.transform.ref, parts, line: line(name, at, looks, apps) });
  }
  return out;
}

async function session(seed: number, steps: number) {
  const g = generator(seed);
  // (a session's addresses are read as a file's: opened only where one may read them)
  const sessions = g.chance(0.5);
  const said: string[] = [];
  const canvas = { on: false };
  const start = async () => {
    ({ p, assets } = await cuedPlugin(sessions ? { file: ['files.test'] } : {}));
    canvas.on = false;
  };
  const attach = async () => {
    await p.attachCanvas(standInCanvasHost().host as never);
    await p.settle();
    canvas.on = true;
  };
  await start();
  if (g.chance(0.7)) await attach();
  const color = () => nameOf(Number(p.models.canvas.look().value.background.color));
  let world: World = newWorld(color());
  /** What the page says next is a change of its last one, or of the one an undo or a session brought back. */
  let page: World['docs'] = { main: g.doc(), other: { structures: [] } };
  /** Undo's and redo's worlds: the camera is no part of them. */
  let undo: World[] = [];
  let redo: World[] = [];
  /** What the plugin's own document said of the camera last: an opening is not of it, and undone it holds again. */
  let here: World['camera'] = world.camera;
  const back = (to: World): World => {
    if (!world.opened) here = world.camera;
    return { ...to, camera: { ...(to.opened ? to.camera : here), now: world.camera.now } };
  };
  let saved: { bytes: Uint8Array; world: World } | undefined;
  const step = (w: World) => {
    undo.push(world);
    redo = [];
    world = w;
  };
  const at = () => `seed ${seed}: ${said.slice(-6).join('; ')}`;
  const picture = () =>
    actual()
      .map((a) => a.line)
      .sort();
  const check = () => {
    expect(picture(), at()).toEqual(linesOf(world.scenes[0]));
    if (!canvas.on) return;
    expect(color(), at()).toBe(world.canvas.now);
    if (world.camera.now) expect(p.host.engine.canvas3d!.camera.state.target[0], at()).toBeCloseTo(world.camera.now);
  };
  type Answer = Awaited<ReturnType<typeof load>>;
  /** `name` says `d`, `one` change from what it said before. */
  const updated = (
    d: Doc,
    r: Answer,
    { name = 'main' as Name, one = false, wish = {} as Wish, isLast = true } = {},
  ) => {
    expect(r.ok, `${at()}: ${r.message}`).toBe(true);
    if (r.value!.overtaken) return;
    const guess = r.value!.issues.some((i) => i.code === 'struct.mvs.document-twins');
    const seen = { lines: isLast ? picture() : undefined, hasCanvas: canvas.on, isCertain: one && !guess, ...wish };
    const { world: w, strayed, unsure } = update(world, name, d, seen);
    const text = () => `\n${linesOf(world.scenes[0]).join('\n')}\nsaid ${JSON.stringify(d)}\n${seen.lines?.join('\n')}`;
    if (!strayed) expect(w.scenes.length, `${at()}: not a right picture${text()}`).toBeGreaterThan(0);
    expect(w.scenes.length, `${at()}: too many ways`).toBeLessThan(500);
    if (r.result?.changed === false) world = w;
    else step(w);
    // one change: what was put on a structure is on it still, or it was said that it may not be
    if (seen.isCertain) expect(strayed, `${at()}: the app's part`).toBe(false);
    if (one && !unsure) expect(guess, `${at()}: a guess where none is`).toBe(false);
    page = { ...page, [name]: d };
  };
  /** What the page goes on from, and whether that is what the plugin holds. */
  const next = (name: Name): Doc => {
    if (g.chance(0.5)) page = { ...page, [name]: world.docs[name] };
    return page[name];
  };
  const say = async (name: Name, wish: Wish = {}) => {
    const from = next(name);
    const isClose = g.chance(0.8);
    const d = isClose ? g.close(from) : g.doc();
    if (name === 'other') {
      delete d.background;
      delete d.camera;
    }
    updated(d, await load(d, wish, undefined, name), { name, one: isClose && from === world.docs[name], wish });
  };
  /** A change of one thing there is, in every scene it may be in; false: which one it is cannot be told. */
  const change = (s: Actual, f: (now: StructureNow) => boolean): World | undefined => {
    const w = structuredClone(world);
    for (const scene of w.scenes) {
      const same = scene[s.name].filter((x) => x.there && lineOf(s.name, x) === s.line);
      if (same.length !== 1 || !f(same[0])) return undefined;
      g.last.mark = same[0].said.mark;
    }
    return w;
  };
  const changePart = (s: Actual, look: string, f: (now: PartNow) => void) =>
    change(s, ({ parts }) => {
      const same = parts.filter((x) => x.there && partLine(x.said, x.look, x.hidden) === look);
      if (same.length === 1) f(same[0]);
      return same.length === 1;
    });
  const act: Record<string, () => Promise<void>> = {
    update: () => say('main'),
    other: () => say('other'),
    async camera() {
      const wish: Wish = { camera: g.pick(['apply', 'keep', 'orientation'] as const) };
      await say('main', wish);
    },
    /** Three on their way at once, some of them stopped: the last that stands is shown. */
    async burst() {
      const ds = [g.close(next('main'))];
      for (let i = 0; i < 2; i++) ds.push(g.close(ds.at(-1)!));
      const stops = ds.map(() => (g.chance(0.3) ? new AbortController() : undefined));
      // (sent in one go: the order is the calls')
      const datas = await Promise.all(ds.map(dataOf));
      const answers = datas.map((d, i) => send(d, {}, stops[i] ? { signal: stops[i]!.signal } : undefined));
      for (let n = Math.floor(g.next() * 4); n > 0; n--) await new Promise((r) => setTimeout(r, 0));
      for (const s of stops) s?.abort();
      const rs = await Promise.all(answers);
      const shown = rs.flatMap((r, i) => (r.ok && !r.value!.overtaken ? [i] : []));
      const stands = rs.flatMap((_, i) => (stops[i] ? [] : [i]));
      if (stands.length) expect(shown.at(-1), `${at()}: the last that stands`).toBeGreaterThanOrEqual(stands.at(-1)!);
      // (of several shown one after another only the last one's picture is there to see)
      for (const i of shown) updated(ds[i], rs[i], { isLast: i === shown.at(-1) });
    },
    async stop() {
      const stop = new AbortController();
      const { created } = data().events.object;
      const sub = created.subscribe(() => stop.abort());
      const d = g.doc();
      const r = await load(d, {}, { signal: stop.signal });
      sub.unsubscribe();
      if (r.ok) updated(d, r);
    },
    /** Its files do not come; then they do, and it is said again. */
    async fail() {
      const d = g.close(next('main'));
      assets.cue = () => 'fail';
      const first = await load(d);
      expect(first.ok, `${at()}: ${first.message}`).toBe(true);
      assets.cue = () => 'answer';
      updated(d, await load(d, { retry: true }));
      // (it may have been two steps)
      undo = [];
      redo = [];
    },
    async hide() {
      const s = g.pick(actual());
      if (!s?.parts.length) return;
      const part = g.pick(s.parts);
      let visible = false;
      const w = changePart(s, part.look, (now) => {
        visible = now.hidden;
        now.hidden = !now.hidden;
      });
      if (!w) return;
      // (as a viewer's eye does: the node and what is under it, one step)
      const refs = [part.ref, ...data().tree.children.get(part.ref).toArray()];
      const r = await p.commands.group('Eye', async (scope) => {
        for (const selector of refs)
          await scope.run('state.set-visibility' as 'history.undo', { selector, visible } as never);
      });
      expect(r.ok).toBe(true);
      step(w);
    },
    /** A person's color, size or opacity. */
    async edit() {
      const s = g.pick(actual());
      if (!s?.parts.length) return;
      const part = g.pick(s.parts);
      const what = g.pick(['color', 'size', 'opacity'] as const);
      const its = { color: 'person', size: 3, opacity: 0.25 };
      const isSpacefill = part.look.includes('spacefill');
      let isNew = true;
      const w = changePart(s, part.look, (now) => {
        if (now.look[what] === its[what]) isNew = false;
        now.look = { ...now.look, [what]: its[what] };
      });
      if (!w || !isNew) return;
      const [ref] = data().tree.children.get(part.ref).toArray();
      const path = {
        color: 'colorTheme.params.value',
        size: isSpacefill ? 'sizeTheme.params.scale' : 'sizeTheme.params.value',
        opacity: 'type.params.alpha',
      }[what];
      await run('state.update', { ref, path, params: what === 'color' ? Colors.person : its[what] });
      step(w);
    },
    async remove() {
      const s = g.pick(actual());
      if (!s) return;
      const part = s.parts.length && g.chance(0.6) ? g.pick(s.parts) : undefined;
      const away = (now: { there: boolean }) => {
        now.there = false;
        return true;
      };
      const w = part ? changePart(s, part.look, away) : change(s, away);
      if (!w) return;
      await run('state.remove', { ref: part?.ref ?? s.ref });
      step(w);
    },
    async app() {
      const s = g.pick(actual());
      if (!s) return;
      const marks = new Set<number>();
      const w = change(s, (now) => {
        marks.add(now.said.mark);
        now.apps.push(now.said.mark);
        return now.apps.length === 1;
      });
      if (!w || marks.size > 1) return;
      const params = { type: { name: 'static', params: 'polymer' }, label: `app ${[...marks][0]}` };
      await run('state.apply', { parent: s.ref, transformer: 'ms-plugin.structure-component', params });
      step(w);
    },
    async background() {
      if (!canvas.on || world.canvas.now === 'yellow') return;
      await run('canvas.set', { look: { background: { color: Colors.yellow } } });
      step({ ...world, canvas: { ...world.canvas, now: 'yellow' } });
    },
    async undo() {
      if (!undo.length) return;
      redo.push(world);
      world = back(undo.pop()!);
      await run('history.undo');
    },
    async redo() {
      if (!redo.length) return;
      undo.push(world);
      world = back(redo.pop()!);
      await run('history.redo');
    },
    async save() {
      // (an archive's files are in no session of this form)
      if (Object.values(world.docs).some((d) => d.structures.some((s) => s.url === Zipped))) return;
      const r = await run('session.save', { form: 'tree' });
      saved = { bytes: (r.value as unknown as { bytes: Uint8Array }).bytes, world: structuredClone(world) };
      // (what a session says was said of the canvas is not believed: it has what it shows)
      saved.world.canvas = { now: color() };
    },
    async open() {
      if (!saved || !canvas.on || !sessions) return;
      await run('session.open', { data: saved.bytes });
      if (!world.opened) here = world.camera;
      step({ ...structuredClone(saved.world), opened: true });
    },
    /** The page is opened again, and the session in it. */
    async elsewhere() {
      if (!saved || !sessions) return;
      p.dispose();
      await start();
      await attach();
      await run('session.open', { data: saved.bytes });
      world = { ...structuredClone(saved.world), opened: true };
      here = world.camera;
      undo = [];
      redo = [];
    },
    async canvas() {
      if (canvas.on) return;
      await attach();
      // (an undo to before the document leaves nothing to look at)
      if (world.loaded) world = { ...world, camera: look(world, world, true) };
    },
  };
  said.push('mount');
  updated(page.main, await load(page.main));
  await p.settle();
  check();
  for (let i = 0; i < steps; i++) {
    const what = g.pick(Acts);
    said.push(what);
    await act[what]();
    await p.settle();
    check();
  }
  p.dispose();
}

const Acts = [
  ...['update', 'update', 'update', 'update', 'other', 'burst', 'camera', 'stop', 'fail'],
  ...['hide', 'edit', 'edit', 'remove', 'app', 'background'],
  ...['undo', 'redo', 'save', 'open', 'elsewhere', 'canvas'],
];

describe('documents of an app at random', () => {
  // (the seeds that, of a hundred, find the most of what breaks when one line of the rule is taken out of the code)
  for (const seed of [41, 99, 107, 19]) it(`seed ${seed}`, () => session(seed, 15));
  it('over many seeds', { tags: ['medium'], timeout: 240_000 }, async () => {
    for (let seed = 100; seed < 160; seed++) await session(seed, 25);
  });
});
