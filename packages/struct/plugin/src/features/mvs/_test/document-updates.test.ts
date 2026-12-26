/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import type { StateObjectCell } from '@molstar/core/state';
import {
  Bcif,
  Crn,
  type CuedAssets,
  cuedPlugin,
  metadata,
  mvsj,
  mvsx,
  structureNode,
} from '../../../_test/cued-assets.js';
import type { LoadEvent, LoadMvsArgs, LoadMvsResult } from '../../../load/types.js';
import type { StructPluginInternals } from '../../../plugin.js';
import { fakeFont } from '../../../selection/_test/font.js';
import { standInCanvasHost } from '../../../testing-canvas.js';

// An app's document (plugin › Loading › MolViewSpec › A document of an app), case by case: what the random test
// (`document-random.test.ts`) meets by chance or not at all.

let p: StructPluginInternals;
let assets: CuedAssets;
afterEach(() => p?.dispose());
/** `file`: hosts an opened file may read, for what an undo reads again is the app's own by its record. */
const make = async (options: Parameters<typeof cuedPlugin>[0] = {}) => {
  ({ p, assets } = await cuedPlugin(options));
};
const attach = async () => {
  await p.attachCanvas(standInCanvasHost().host as never);
  await p.settle();
};

type Answer = { ok: boolean; code?: string; message?: string; value?: LoadMvsResult; result?: { changed?: boolean } };
const send = (data: string | Uint8Array, args: Partial<LoadMvsArgs> = {}, options: object = {}) =>
  p.api.data.loadMvs(
    { data, document: 'main', readAs: 'host', ...args } as LoadMvsArgs,
    options as never,
  ) as Promise<Answer>;
const say = async (data: string | Uint8Array, args: Partial<LoadMvsArgs> = {}, options: object = {}) => {
  const r = await send(data, args, options);
  if (!r.ok) throw new Error(r.message);
  await p.settle();
  return { ...r.value!, changed: r.result?.changed !== false };
};
const run = async (id: string, args: object = {}) => {
  const r = await p.commands.run(id as 'history.undo', args as never);
  if (!r.ok) throw new Error(`${id}: ${r.message}`);
  await p.settle();
  return r;
};

const data = () => p.host.engine.state.data;
const cells = (transformer: string): StateObjectCell[] =>
  [...data().cells.values()].filter((c) => c.transform.transformer.id.endsWith(transformer));
const structures = () => cells('structure-from-model');
const parts = () => cells('structure-representation-3d');
const colors = () =>
  parts()
    .map((c) => (c.transform.params as { colorTheme: { params: { value: number } } }).colorTheme.params.value)
    .sort((a, b) => a - b);
const Red = 0xff0000;
const Blue = 0x0000ff;
const Green = 0x008000;

const part = (at: number, color = 'red', type = 'ball_and_stick') => ({
  kind: 'component',
  params: { selector: { label_asym_id: 'A', label_seq_id: at } },
  children: [{ kind: 'representation', params: { type }, children: [{ kind: 'color', params: { color } }] }],
});
const structure = (url: string, children: object[], ref?: string) => {
  const node = structureNode(url) as ReturnType<typeof structureNode>;
  Object.assign(node.children[0].children[0], { children, ...(ref ? { ref } : {}) });
  return node;
};
const camera = (x: number) => ({
  kind: 'camera',
  params: { target: [x, 0, 0], position: [x, 0, 50], up: [0, 1, 0] },
});
const lookedAt = () => p.host.engine.canvas3d!.camera.state.target[0];

describe('what a document says and what others did', () => {
  it('a primitive whose `structure_ref` names another structure now follows it', async () => {
    await make();
    const label = {
      kind: 'primitives',
      children: [
        {
          kind: 'primitive',
          params: {
            kind: 'label',
            text: 'here',
            position: { structure_ref: 's', expression_schema: { auth_seq_id: 1 } },
          },
        },
      ],
    };
    await say(mvsj(structure(Crn, [part(1)], 's'), structure(Bcif, [part(1)], 't'), label));
    const it = () => cells('mvs.primitives-data').concat(cells('mvs-inline-primitive-data'))[0].transform;
    const at = () => {
      const [ref] = it().dependsOn!;
      return data().tree.transforms.get(ref).ref;
    };
    const named = (name: string) =>
      structures().find((c) => c.transform.tags?.includes(`mvs-ref:${name}`))!.transform.ref;
    const before = { params: it().params, at: at() };
    expect(before.at).toBe(named('s'));
    await say(mvsj(structure(Crn, [part(1)], 't'), structure(Bcif, [part(1)], 's'), label));
    expect(it().params).toEqual(before.params);
    expect(at()).toBe(named('s'));
    expect(at()).not.toBe(before.at);
  });

  it("an update's drawings are those of the document loaded at once: a text's edge, its place, what it stands out with", async () => {
    fakeFont();
    const said = (custom: object | undefined, params: object = {}) =>
      mvsj(
        structure(Crn, [
          {
            kind: 'primitives',
            params,
            ...(custom ? { custom } : {}),
            children: [
              { kind: 'primitive', params: { kind: 'label', text: 'here', position: { auth_seq_id: 1 } } },
              { kind: 'primitive', params: { kind: 'ellipsoid', center: { auth_seq_id: 2 }, radius: 1 } },
            ],
          },
        ]),
      );
    const drawn = () =>
      cells('shape-representation-3d').flatMap((c) => {
        if (!c.obj?.data) return [];
        const { repr } = c.obj.data as {
          repr: { state: { pickable: boolean }; renderObjects: { type: string; values: Record<string, any> }[] };
        };
        return repr.renderObjects.map(({ type, values: v }) => ({
          type,
          pickable: repr.state.pickable,
          alpha: v.alpha.ref.value,
          ...(type === 'text'
            ? { edge: [...v.uBorderColor.ref.value], width: v.uBorderWidth.ref.value, z: v.uOffsetZ.ref.value }
            : {}),
        }));
      });
    const docs = [
      said({ molstar_label_params: { borderColor: 0xff0000, borderWidth: 0.3, offsetZ: 2 } }),
      said({ molstar_label_params: { borderColor: 0x0000ff, borderWidth: 0.2, offsetZ: 4 } }, { opacity: 0.5 }),
      said(undefined, { snapshot_key: 'next', label_opacity: 0.5 }),
      said(undefined),
    ];
    const mounted: unknown[] = [];
    for (const d of docs) {
      await make();
      await say(d);
      mounted.push(drawn());
      await p.dispose();
    }
    expect(new Set(mounted.map((m) => JSON.stringify(m))).size).toBe(docs.length);
    await make();
    for (const [i, d] of docs.entries()) {
      await say(d);
      expect(drawn(), `update ${i}`).toEqual(mounted[i]);
    }
    setCanvasModule(undefined as never);
    clearFontAtlasCache();
  });

  it('a background it says is somebody’s, whatever its color; no longer said, the look has its own again', async () => {
    await make();
    await attach();
    const { canvas } = p.models;
    const own = canvas.look().value.background.color;
    await p.behaviors.setEnabled('look.behavior.background-follows-ui', true);
    await p.settle();
    const back = (color: string) => mvsj({ kind: 'canvas', params: { background_color: color } });
    for (const color of ['black', 'navy']) {
      await say(back(color));
      expect([canvas.backgroundSet().value, canvas.shownBackground().value], color).toEqual([true, undefined]);
    }
    await say(mvsj(structure(Crn, [part(1)])));
    expect(canvas.backgroundSet().value).toBe(false);
    expect([canvas.look().value.background.color, canvas.shownBackground().value]).toEqual([own, 0xffffff]);
    await run('history.undo');
    expect(canvas.backgroundSet().value).toBe(true);
  });

  it('a structure a person removed stays away; one difference in it brings all of it back', async () => {
    await make();
    const doc = (color: string, other = 'red') =>
      mvsj(structure(Crn, [part(1), part(2, color)]), structure(Bcif, [part(1, other)]));
    await say(doc('red'));
    const [gone] = structures();
    await run('state.remove', { ref: gone.transform.ref });
    expect(parts()).toHaveLength(1);
    await say(doc('red', 'blue'));
    expect([structures().length, colors()]).toEqual([1, [Blue]]);
    await say(doc('green', 'blue'));
    expect([structures().length, colors()]).toEqual([2, [Blue, Green, Red]]);
  });

  it('a part a person removed stays away when its structure is moved, or no longer', async () => {
    await make();
    const doc = (...moves: object[]) => mvsj(structure(Crn, [...moves, part(1), part(2, 'blue')]));
    const move = { kind: 'transform', params: { translation: [5, 0, 0] } };
    await say(doc());
    await run('state.remove', { ref: cells('structure-component')[0].transform.ref });
    await say(doc(move));
    expect(colors()).toEqual([Blue]);
    await say(doc());
    expect(colors()).toEqual([Blue]);
  });

  it('a removed twin does not come back when the other is said differently', async () => {
    await make();
    await say(mvsj(structure(Crn, [part(1)]), structure(Crn, [part(1)])));
    await run('state.remove', { ref: structures()[1].transform.ref });
    // (which of two equal ones is the one that changed: the one that is there)
    await say(mvsj(structure(Crn, [part(1)]), structure(Crn, [part(1)]), camera(1)));
    expect(structures()).toHaveLength(1);
    const r = await say(mvsj(structure(Crn, [part(1)]), camera(1)));
    expect([structures().length, r.issues]).toEqual([1, []]);
  });

  it('a new twin never takes the ref of one that is there', async () => {
    await make();
    const refs = () => structures().map((c) => c.transform.ref);
    await say(mvsj(structure(Crn, [part(1)]), structure(Crn, [part(2)])));
    const [first, second] = refs();
    await say(mvsj(structure(Crn, [part(2)])));
    expect(refs()).toEqual([second]);
    await say(mvsj(structure(Crn, [part(3)]), structure(Crn, [part(2)])));
    expect(refs()).toContain(second);
    expect(new Set(refs()).size).toBe(2);
    expect(first).not.toBe(second);
  });

  it('one structure given a `ref`: the others that show the same model stay', async () => {
    await make();
    const doc = (ref?: string) => mvsj(structure(Crn, [part(1)], ref), structure(Crn, [part(2)]));
    await say(doc());
    const [, other] = structures().map((c) => c.obj);
    await say(doc('a'));
    expect(structures().map((c) => c.obj)).toContain(other);
  });

  it('twins one of which holds an app’s part: a guess is said, and none is made with a `ref`', async () => {
    await make();
    const twins = (a: string, b: string, ref?: string) =>
      mvsj(structure(Crn, [part(1, a)], ref), structure(Crn, [part(1, b)]));
    for (const ref of [undefined, 'mine']) {
      await say(twins('red', 'green', ref));
      const held = structures().find((c) => !ref || c.transform.tags?.includes(`mvs-ref:${ref}`))!;
      const params = { type: { name: 'static', params: 'polymer' }, label: 'app' };
      await run('state.apply', { parent: held.transform.ref, transformer: 'ms-plugin.structure-component', params });
      const { issues } = await say(twins('blue', 'yellow', ref));
      expect(issues.map((i) => i.code)).toEqual(ref ? [] : ['struct.mvs.document-twins']);
      if (!ref) expect(issues[0].message).toMatch(/structure nodes from 1crn\.cif look alike.*give each a `ref`/);
      await say(mvsj());
    }
  });

  it('one made equal to another: which of them it was is a guess, and said', async () => {
    await make();
    await say(mvsj(structure(Crn, [part(1)]), structure(Crn, [])));
    const params = { type: { name: 'static', params: 'polymer' }, label: 'app' };
    const parent = structures()[0].transform.ref;
    await run('state.apply', { parent, transformer: 'ms-plugin.structure-component', params });
    const { issues } = await say(mvsj(structure(Crn, []), structure(Crn, [])));
    expect(issues.map((i) => i.code)).toEqual(['struct.mvs.document-twins']);
  });

  it("of two that say the same, the one with an app's part keeps its place", async () => {
    await make();
    /** The cells of the document's structures, in its order. */
    const ofDocument = () => {
      const said = [...data().cells.values()].find((c) => c.transform.ref.endsWith(':said'))!.transform.params as {
        said: { cells: { ref: string }[] };
      };
      const refs = new Set(structures().map((c) => c.transform.ref));
      return said.said.cells.map((c) => c.ref).filter((r) => refs.has(r));
    };
    await say(mvsj(structure(Crn, []), structure(Crn, [])));
    const before = ofDocument();
    expect(before.length).toBe(2);
    const params = { type: { name: 'static', params: 'polymer' }, label: 'app' };
    await run('state.apply', { parent: before[1], transformer: 'ms-plugin.structure-component', params });
    const { issues } = await say(mvsj(structure(Crn, []), structure(Crn, []), structure(Bcif, [])));
    expect(issues).toEqual([]);
    expect(ofDocument().slice(0, 2)).toEqual(before);
  });

  it('what is new in a component a person hid is hidden with it', async () => {
    await make();
    const doc = (type: string) => mvsj(structure(Crn, [part(1, 'red', type), part(2)]));
    await say(doc('ball_and_stick'));
    const [component] = cells('structure-component');
    // (as a viewer's eye does: with what is under it)
    for (const { transform } of [component, parts().find((c) => c.transform.parent === component.transform.ref)!])
      await run('state.set-visibility', { selector: transform.ref, visible: false });
    await say(doc('spacefill'));
    expect(
      parts()
        .map((c) => !!c.state.isHidden)
        .sort(),
    ).toEqual([false, true]);
  });

  it('a file that failed in an undo is read again by the next update', async () => {
    await make();
    await say(mvsj(structure(Crn, [part(1)])));
    await say(mvsj(structure(Bcif, [part(1)])));
    assets.cue = () => 'fail';
    await run('history.undo');
    expect(parts().filter((c) => c.obj)).toHaveLength(0);
    assets.cue = () => 'answer';
    expect(await say(mvsj(structure(Crn, [part(1)])))).toMatchObject({ changed: true, issues: [] });
    expect(parts().filter((c) => c.obj)).toHaveLength(1);
  });
});

describe('its camera and the canvas', () => {
  it('a camera named before there is anything to see is applied to what comes', async () => {
    await make();
    await attach();
    const heard: LoadEvent[] = [];
    p.registry.listen('loaded', (e) => heard.push(e as LoadEvent));
    await say(mvsj(camera(7)));
    await say(mvsj(structure(Crn, [part(1)]), camera(7)));
    expect(lookedAt()).toBeCloseTo(7);
    expect(heard.map((e) => [e.first, e.camera])).toEqual([[true, true]]);
    // emptied and filled again: from there still
    await say(mvsj(camera(7)));
    p.host.engine.canvas3d!.camera.setState({ target: [3, 0, 0] as never }, 0);
    await say(mvsj(structure(Crn, [part(1)]), camera(7)));
    expect(lookedAt()).toBeCloseTo(7);
  });

  it('an undo leaves the camera, and the document said again does not move it', async () => {
    await make();
    await attach();
    const doc = (color: string, x: number) => mvsj(structure(Crn, [part(1, color)]), camera(x));
    await say(doc('red', 7));
    await say(doc('red', 9));
    await run('history.undo');
    expect(lookedAt()).toBeCloseTo(9);
    // (said last: 9)
    await say(doc('blue', 9));
    p.host.engine.canvas3d!.camera.setState({ target: [3, 0, 0] as never }, 0);
    await say(doc('green', 9));
    expect(lookedAt()).toBeCloseTo(3);
  });

  it('a session opened has its own camera: the document it holds, said again, does not move it', async () => {
    await make({ file: ['files.test'] });
    await attach();
    const doc = (color: string) => mvsj(structure(Crn, [part(1, color)]), camera(7));
    await say(doc('red'));
    p.host.engine.canvas3d!.camera.setState({ target: [3, 0, 0] as never }, 0);
    const { bytes } = (await run('session.save', { form: 'tree' })).value as unknown as { bytes: Uint8Array };
    await p.dispose();
    await make({ file: ['files.test'] });
    await attach();
    await run('session.open', { data: bytes });
    const at = lookedAt();
    const before = structures().map((c) => c.obj);
    await say(doc('blue'));
    expect([lookedAt(), colors()]).toEqual([at, [Blue]]);
    expect(structures().map((c) => c.obj)).toEqual(before);
  });

  it('two documents and one canvas: who spoke last shows, and what was before any comes back', async () => {
    await make();
    await attach();
    const color = () => p.host.engine.canvas3d!.props.renderer.backgroundColor as number;
    const doc = (background_color?: string) =>
      background_color ? mvsj({ kind: 'canvas', params: { background_color } }) : mvsj();
    const before = color();
    await say(doc('red'), { document: 'a' });
    await say(doc('blue'), { document: 'b' });
    expect(color()).toBe(Blue);
    await say(doc('red'), { document: 'a' });
    expect(color()).toBe(Blue);
    await say(doc('green'), { document: 'a' });
    expect(color()).toBe(Green);
    await say(doc(), { document: 'a' });
    expect(color()).toBe(Blue);
    await say(doc(), { document: 'b' });
    expect(color()).toBe(before);
  });
});

const sleep = (ms: number) => new Promise((r) => setTimeout(r, ms));

describe('updates that overtake each other', () => {
  /** An update of which `Bcif` does not come. */
  const waiting = async (doc: string, args: Partial<LoadMvsArgs> = {}, options: object = {}) => {
    const { length } = assets.reads;
    assets.cue = (url) => (url === Bcif ? 'hang' : 'answer');
    const r = send(doc, args, options);
    for (let i = 0; !assets.reads.slice(length).some((x) => x.url === Bcif); i++) {
      if (i > 2000) throw new Error('not asked for');
      await new Promise((f) => setTimeout(f, 1));
    }
    return r_(r);
  };
  /** (a promise in an object: awaiting it must not wait for the run) */
  const r_ = (answer: Promise<Answer>) => ({ answer });
  const shown = mvsj(structure(Crn, [part(1)]));

  it('its files are read before it has the lane: others run meanwhile', async () => {
    await make();
    await say(shown);
    const slow = await waiting(mvsj(structure(Bcif, [part(1)])));
    // (`settle` would wait for the slow one)
    const other = await p.commands.run('canvas.set', { look: { background: { color: Blue } } } as never);
    expect([other.ok, colors()]).toEqual([true, [Red]]);
    const r = await send(mvsj(structure(Crn, [part(1, 'blue')])));
    expect(r).toMatchObject({ ok: true });
    expect(await slow.answer).toMatchObject({ ok: true, value: { overtaken: true }, result: { changed: false } });
    await p.settle();
    expect(colors()).toEqual([Blue]);
    // it made no step
    expect(p.models.history.steps.value).toHaveLength(3);
  });

  it('an update that ended leaves nothing on the signal it was given', async () => {
    await make();
    const { signal } = new AbortController();
    // the caller's signal and what the runs make of it: a listener left there keeps the plugin as long as the caller
    const theirs = new Set<unknown>([signal]);
    const left = new Set<unknown>();
    let listened = 0;
    const any = AbortSignal.any.bind(AbortSignal);
    vi.spyOn(AbortSignal, 'any').mockImplementation((from) => {
      const made = any(from);
      if ([...from].some((x) => theirs.has(x))) theirs.add(made);
      return made;
    });
    const { addEventListener: add, removeEventListener: remove } = EventTarget.prototype;
    vi.spyOn(AbortSignal.prototype, 'addEventListener').mockImplementation(function (this: AbortSignal, ...a) {
      if (theirs.has(this)) {
        left.add(a[1]);
        listened++;
      }
      return add.apply(this, a as never);
    });
    vi.spyOn(AbortSignal.prototype, 'removeEventListener').mockImplementation(function (this: AbortSignal, ...a) {
      left.delete(a[1]);
      return remove.apply(this, a as never);
    });
    await say(shown, {}, { signal });
    await say(mvsj(structure(Bcif, [part(1)])), {}, { signal });
    expect(listened).toBeGreaterThan(0);
    expect(left.size).toBe(0);
  });

  it('a file both name is read once, and one the newer does not name no longer', async () => {
    await make();
    assets.cue = () => 'hang';
    void send(mvsj(structure(Crn, [part(1)]), structure(Bcif, [part(1)]))).catch(() => {});
    await assets.asked(2);
    const signals = assets.reads.map((r) => [r.url, r.options.signal] as const);
    assets.cue = () => 'answer';
    void send(mvsj(structure(Crn, [part(2)]))).catch(() => {});
    await sleep(20);
    const of = (url: string) => signals.find(([u]) => u === url)![1]!;
    expect([of(Crn).aborted, of(Bcif).aborted]).toEqual([false, true]);
    expect(assets.reads.filter((r) => r.url === Crn)).toHaveLength(1);
  });

  it('one that is not valid overtakes none', async () => {
    await make();
    await say(shown);
    let go!: () => void;
    const held = new Promise<void>((r) => {
      go = r;
    });
    const group = p.commands.group('Hold', async () => held);
    const good = send(mvsj(structure(Crn, [part(1, 'blue')])));
    const bad = send(mvsj({ kind: 'nonsense' }));
    await new Promise((r) => setTimeout(r, 20));
    go();
    await group;
    expect(await bad).toMatchObject({ ok: false });
    expect((await good).value?.overtaken).toBeUndefined();
    expect(colors()).toEqual([Blue]);
  });

  it('what an overtaken one asked for passes to the newer: `retry` and `camera`', async () => {
    await make();
    await attach();
    const doc = (color: string) =>
      mvsj(structure(Crn, [part(1, color)]), structure('https://files.test/late.cif', [part(1)]), camera(7));
    await say(doc('red'));
    p.host.engine.canvas3d!.camera.setState({ target: [3, 0, 0] as never }, 0);
    const reads = () => assets.reads.filter((r) => r.url.endsWith('late.cif')).length;
    const before = reads();
    const more = JSON.parse(doc('red'));
    more.root.children.push(structure(Bcif, [part(1)]));
    const asked = await waiting(JSON.stringify(more), { retry: true, camera: 'apply' });
    const once = reads();
    const r = await say(doc('blue'));
    expect(await asked.answer).toMatchObject({ value: { overtaken: true } });
    expect(r.overtaken).toBeUndefined();
    // the first asked for it, the newer again (it is not there)
    expect([once - before, reads() - once]).toEqual([1, 1]);
    expect(lookedAt()).toBeCloseTo(7);
  });

  it('one that is stopped is no longer the newest, and changes nothing', async () => {
    await make();
    await say(shown);
    const tree = data().tree;
    const stop = new AbortController();
    const slow = await waiting(mvsj(structure(Bcif, [part(1)])), {}, { signal: stop.signal });
    stop.abort();
    expect(await slow.answer).toMatchObject({ ok: false, code: 'aborted' });
    expect(data().tree).toBe(tree);
    expect(await say(mvsj(structure(Crn, [part(1, 'blue')])))).toMatchObject({ changed: true });
  });

  /** The lane held until `go`. */
  const hold = () => {
    let go!: () => void;
    const held = new Promise<void>((r) => {
      go = r;
    });
    const group = p.commands.group('Hold', async () => held);
    return async () => {
      go();
      await group;
    };
  };
  const colored = (color: string, ...more: object[]) => mvsj(structure(Crn, [part(1, color)]), ...more);

  it('a newer one that is stopped takes nothing with it: the one before is shown', async () => {
    await make();
    await say(shown);
    const go = hold();
    const a = send(colored('blue'));
    await sleep(20);
    const stop = new AbortController();
    const b = send(colored('green'), {}, { signal: stop.signal });
    await sleep(20);
    stop.abort();
    await go();
    expect(await b).toMatchObject({ ok: false, code: 'aborted' });
    expect((await a).value?.overtaken).toBeUndefined();
    expect(colors()).toEqual([Blue]);
  });

  it('nor one whose run fails after it wrote, nor one a guard refuses: the older goes on', async () => {
    let n = 0;
    const fails = [
      () =>
        p.runner.addFinish(async () => {
          if (colors()[0] === Green && !n++) throw new Error('late');
        }),
      // (the older's run makes way, the newer's is refused)
      () => p.runner.addGuard(() => (++n === 2 ? { code: 'struct.x', message: 'refused' } : undefined)),
    ];
    for (const fail of fails) {
      await make();
      await say(shown);
      const go = hold();
      const a = send(colored('blue'));
      await sleep(20);
      const b = send(colored('green'));
      await sleep(20);
      n = 0;
      const off = fail();
      await go();
      expect(await b).toMatchObject({ ok: false });
      off();
      const older = await a;
      expect([older.ok, older.value?.overtaken]).toEqual([true, undefined]);
      expect(colors()).toEqual([Blue]);
    }
  });

  it('nor one stopped while the one before still read: its files are read again', async () => {
    await make();
    await say(shown);
    const a = await waiting(mvsj(structure(Bcif, [part(1, 'blue')])));
    const stop = new AbortController();
    const slow = 'https://files.test/1cbs_updated.cif';
    assets.cue = (url) => (url === Bcif || url === slow ? 'hang' : 'answer');
    const b = send(mvsj(structure(slow, [part(1, 'green')])), {}, { signal: stop.signal });
    await sleep(20);
    assets.cue = () => 'answer';
    stop.abort();
    expect(await b).toMatchObject({ ok: false });
    expect((await a.answer).value).toMatchObject({ issues: [] });
    expect((await a.answer).value?.overtaken).toBeUndefined();
    expect(colors()).toEqual([Blue]);
  });

  it('the one sent last is shown, whichever was read last', async () => {
    await make();
    await say(mvsj());
    // (an archive takes longer to read)
    const files = { 'files/a.bcif': '1cbs_full.bcif' };
    const older = await mvsx(mvsj(structure('files/a.bcif', [part(1, 'red')])), files);
    const [a, b] = await Promise.all([send(older), send(colored('blue'))]);
    expect([a.value?.overtaken, b.value?.overtaken]).toEqual([true, undefined]);
    expect(colors()).toEqual([Blue]);
  });

  it('a link reads nothing and stops no update', async () => {
    await make({ file: ['files.test'] });
    await say(shown);
    const go = hold();
    const a = send(colored('blue'));
    await sleep(20);
    const before = assets.reads.length;
    const link = { data: mvsj(structure(Bcif, [part(1, 'green')])), document: 'main' };
    const b = p.commands.run('data.load-mvs', link as never, { origin: 'link' });
    await sleep(20);
    expect(assets.reads.length).toBe(before);
    await go();
    expect((await b).ok).toBe(false);
    expect((await a).value?.overtaken).toBeUndefined();
    expect(colors()).toEqual([Blue]);
  });

  it('`camera` is of the camera it was sent with: the newer’s own is applied', async () => {
    await make();
    await attach();
    await say(colored('red', camera(5)));
    const go = hold();
    const a = send(colored('blue', camera(7)), { camera: 'keep' });
    await sleep(20);
    const b = send(colored('green', camera(9)));
    await sleep(20);
    await go();
    await Promise.all([a, b]);
    await p.settle();
    expect(lookedAt()).toBeCloseTo(9);
  });

  it('one stopped as it wrote the canvas gives its colors back', async () => {
    await make();
    await p.attachCanvas(standInCanvasHost().host as never);
    const doc = (color: string) => mvsj({ kind: 'canvas', params: { background_color: color } });
    await say(doc('red'));
    const { engine } = p.host;
    const stop = new AbortController();
    const write = vi.spyOn(engine, 'setCanvas3DProps').mockImplementationOnce((...args) => {
      write.mockRestore();
      engine.setCanvas3DProps(...args);
      stop.abort();
    });
    expect(await send(doc('blue'), {}, { signal: stop.signal })).toMatchObject({
      ok: false,
      code: 'aborted',
    });
    await p.settle();
    expect(engine.canvas3d!.props.renderer.backgroundColor).toBe(0xff0000);
  });

  it('one inside a group is not overtaken', async () => {
    await make();
    const answers: Answer[] = [];
    const load = (scope: { run: unknown }, color: string) =>
      (scope.run as (id: string, args: object) => Promise<Answer>)('data.load-mvs', {
        data: mvsj(structure(Crn, [part(1, color)])),
        document: 'main',
        readAs: 'host',
      }).then((r) => answers.push(r));
    const g = p.commands.group('Two', async (scope) => {
      await load(scope, 'red');
      await load(scope, 'green');
    });
    const later = say(mvsj(structure(Crn, [part(1, 'blue')])));
    await g;
    await later;
    expect(answers.map((r) => [r.ok, r.value?.overtaken])).toEqual([
      [true, undefined],
      [true, undefined],
    ]);
    expect(colors()).toEqual([Blue]);
  });
});

describe('an archive', () => {
  it('a file that is the same in the next archive is not read again', async () => {
    await make();
    const archive = (color: string) =>
      mvsx(
        JSON.stringify({
          metadata,
          root: { kind: 'root', children: [structure('files/a.cif', [part(1, color)])] },
        }),
        { 'files/a.cif': '1crn.cif' },
      );
    expect((await say(await archive('red'))).issues).toEqual([]);
    const before = structures().map((c) => c.obj);
    const r = await say(await archive('blue'));
    expect([r.issues, colors()]).toEqual([[], [Blue]]);
    expect(structures().map((c) => c.obj)).toEqual(before);
    // and an undo finds it
    await run('history.undo');
    expect(colors()).toEqual([Red]);
  });
});

describe('a document said again as it is', () => {
  const watched = (work: () => Promise<Answer>) => {
    let ran = 0;
    const add = p.runner.addGuard(() => {
      ran++;
      return undefined;
    });
    return work()
      .then((r) => [r.ok, r.result?.changed, ran] as const)
      .finally(add);
  };
  // (the guards are asked once before the answer, and again by a run)
  const AtOnce = [true, false, 1];
  const doc = (color = 'red', ...more: object[]) => mvsj(structure(Crn, [part(1, color)]), ...more);
  const bytes = (text: string) => new TextEncoder().encode(text);

  it('is answered at once, no run made, after a person’s change too', async () => {
    await make();
    await say(doc());
    expect(await watched(() => send(doc()))).toEqual(AtOnce);
    const [cell] = [...p.host.engine.state.data.cells.values()].filter((c) => c.obj?.type.name === 'Structure 3D');
    await p.commands.run('state.remove', { ref: cell.transform.ref } as never);
    await p.settle();
    expect(await watched(() => send(doc()))).toEqual(AtOnce);
    expect(colors()).toEqual([]);
  });

  it('bytes changed in place are seen', async () => {
    await make();
    const data = bytes(doc('blue'));
    await say(data as never);
    expect(await watched(() => send(data as never))).toEqual(AtOnce);
    data.set(bytes(doc('cyan')));
    await say(data as never);
    expect(colors()).toEqual([0x00ffff]);
  });

  it('not after an undo, with a failed file, a wish, another reader, nor while something runs', async () => {
    await make({ file: ['files.test'] });
    const isRun = async (work: () => Promise<Answer>) => expect((await watched(work))[2]).toBeGreaterThan(1);
    await say(doc());
    await say(doc('blue'));
    await p.commands.run('history.undo', {});
    await p.settle();
    await isRun(() => send(doc('blue')));
    expect(colors()).toEqual([Blue]);
    // (nor to one that is stopped already)
    const stopped = await send(doc('blue'), {}, { signal: AbortSignal.abort() });
    expect(stopped).toMatchObject({ ok: false, code: 'aborted' });
    await isRun(() => send(doc('blue'), { retry: true }));
    await isRun(() => send(doc('blue'), { camera: 'apply' }));
    await isRun(() => send(doc('blue'), { readAs: 'url' }));
    const go = p.commands.group('Hold', () => sleep(20));
    await isRun(() => send(doc('blue'), { readAs: 'url' }));
    await go;
    assets.cue = (url) => (url === Bcif ? 'fail' : 'answer');
    const failing = mvsj(structure(Bcif, [part(1)]));
    await send(failing);
    await isRun(() => send(failing));
  });
});
