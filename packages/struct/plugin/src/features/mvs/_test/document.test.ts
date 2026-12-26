/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import { type Structure, StructureElement } from '@molstar/model/model/structure';
import type { LoadEvent, LoadMvsArgs, LoadResult } from '../../../load/types.js';
import type { StructPluginInternals } from '../../../plugin.js';
import { testSecurityDefaults } from '../../../security/policy.js';
import { DefaultStructPluginSpec } from '../../../spec-default.js';
import { testStructPlugin } from '../../../testing.js';
import { standInCanvasHost } from '../../../testing-canvas.js';

// `data.load-mvs` with `document` (plugin › Loading › MolViewSpec › A document of an app).

const Url = 'https://files.test/1cbs_full.bcif';
interface Scene {
  color?: string;
  url?: string;
  /** Beside the structure. */
  more?: object[];
}
const structure = ({ color = 'red', url = Url }: Scene) => ({
  kind: 'download',
  params: { url },
  children: [
    {
      kind: 'parse',
      params: { format: url.endsWith('bcif') ? 'bcif' : 'mmcif' },
      children: [
        {
          kind: 'structure',
          params: { type: 'model' },
          children: [
            {
              kind: 'component',
              params: { selector: 'polymer' },
              children: [
                {
                  kind: 'representation',
                  params: { type: 'cartoon' },
                  children: [{ kind: 'color', params: { color } }],
                },
              ],
            },
          ],
        },
      ],
    },
  ],
});
const metadata = { version: '1', timestamp: '2026-01-01T00:00:00Z' };
const scene = (s: Scene = {}) =>
  JSON.stringify({ metadata, root: { kind: 'root', children: [structure(s), ...(s.more ?? [])] } });

let p: StructPluginInternals | undefined;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});

/** The hosts the app itself may read, and those an opened file may. */
async function make(run = ['files.test'], file: string[] = []) {
  const { test } = { test: testSecurityDefaults({ hosts: run }) };
  p = (await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    fixtures: ['1cbs_full.bcif', '1crn.cif'],
    config: { security: { test: { ...test, file: testSecurityDefaults({ hosts: file }).file } } },
  })) as StructPluginInternals;
  return p;
}

type Options = Parameters<StructPluginInternals['api']['data']['loadMvs']>[1];
const load = async (q: StructPluginInternals, data: string, args: Partial<LoadMvsArgs> = {}, options?: Options) => {
  const r = await q.api.data.loadMvs({ data, document: 'main', readAs: 'host', ...args } as LoadMvsArgs, options);
  if (!r.ok) throw Object.assign(new Error(r.message), { detail: r.detail });
  await q.settle();
  return { ...(r.value as LoadResult), changed: r.result?.changed !== false };
};
const run = async (q: StructPluginInternals, id: string, args: object) => {
  const r = await q.commands.run(id as 'history.undo', args as never);
  if (!r.ok) throw new Error(`${id}: ${r.message}`);
  await q.settle();
  return r.value as unknown as { ref: string };
};
const cells = (q: StructPluginInternals) => q.host.engine.state.data.cells;
const REA = { select: { address: 'A 200' } };

describe('a document of an app', () => {
  it('a selector with a field there is not, and one of no atom, are told apart; a file says the first too', async () => {
    const q = await make(['files.test'], ['files.test']);
    const of = (selector: unknown) => scene().replace('"polymer"', JSON.stringify(selector));
    const wrong = await load(q, of({ chain: 'A', residue: 200 }));
    expect(wrong.issues).toMatchObject([{ code: 'struct.mvs.selector-field' }]);
    expect(wrong.issues![0].message).toContain("{ auth_asym_id: 'A', auth_seq_id: 200 }");
    const none = await load(q, of({ auth_asym_id: 'Z' }));
    expect(none.issues).toMatchObject([{ code: 'struct.mvs.selects-nothing' }]);
    expect((await load(q, of({ auth_seq_id: 200 }))).issues).toEqual([]);
    const file = await load(q, of({ chain: 'A' }), { document: undefined, readAs: undefined }, { origin: 'host' });
    expect(file.issues).toMatchObject([{ code: 'struct.mvs.selector-field' }]);
  });

  it('a selector whose pattern is not taken selects nothing and is told, the rest is drawn; the page may say its own', async () => {
    const q = await make(['files.test'], ['files.test']);
    const of = (regex: string) => {
      const test = MS.core.str.match([MS.re(regex), MS.ammp('label_comp_id')]);
      const molql = MS.struct.generator.atomGroups({ 'residue-test': test });
      return scene().replace('"polymer"', JSON.stringify({ molql }));
    };
    const file = { readAs: undefined };
    for (const document of ['main', undefined]) {
      const r = await load(q, of('^(?!HOH$)R'), { ...file, document }, { origin: 'host' });
      expect(r.issues).toMatchObject([{ code: 'struct.mvs.selector-field' }]);
      expect(r.issues![0].message).toMatch(/^component\.selector selects nothing: The pattern/);
      expect([...cells(q).values()].some((c) => c.obj?.type.name === 'Structure')).toBe(true);
      expect((await load(q, of('^(R+E+A+)+$'), { ...file, document }, { origin: 'host' })).issues).toEqual([]);
    }
    expect((await load(q, of('^(?!HOH$)R'), { readAs: 'host' })).issues).toEqual([]);
  });

  it('of a hundred heavy queries some are run, and the rest is said once; the next change has its own bound', async () => {
    const q = await make(['files.test'], ['files.test']);
    const heavy = (i: number, letters: number) => {
      const text = MS.core.str.concat(['x'.repeat(letters), MS.core.type.str([MS.ammp('id')])]);
      return MS.struct.generator.atomGroups({ 'atom-test': MS.core.str.match([MS.re(`x.*x.*y${i}`), text]) });
    };
    const document = JSON.parse(scene());
    const find = (n: { kind: string; children?: any[] }): any =>
      n.kind === 'structure' ? n : n.children?.map(find).find(Boolean);
    const part = (molql: unknown) => ({
      kind: 'component',
      params: { selector: { molql } },
      children: [{ kind: 'representation', params: { type: 'ball_and_stick' } }],
    });
    const parts = (heavies: number, letters = 180) => {
      const next = structuredClone(document);
      find(next.root).children.push(
        ...Array.from({ length: heavies }, (_, i) => part(heavy(i, letters))),
        part(MS.struct.generator.atomGroups({ 'atom-test': MS.core.rel.eq([MS.ammp('auth_seq_id'), 45]) })),
      );
      return JSON.stringify(next);
    };
    const args = { readAs: undefined };
    const r = await load(q, parts(100), args, { origin: 'host' });
    const together = r.issues!.filter((i) => i.message.includes('Together the queries'));
    expect(together).toHaveLength(1);
    expect(together[0].message).toMatch(/^Not shown: \d\d nodes: Together the queries here ask and compare too much/);
    const structures = () => [...cells(q).values()].filter((c) => c.obj?.type.name === 'Structure').length;
    // (the light one, though the last)
    expect(structures()).toBeGreaterThan(1);
    // (one that is too much alone)
    const alone = (await load(q, parts(1, 2000), args, { origin: 'host' })).issues!;
    expect(alone.map((i) => i.message)).toEqual([
      expect.stringMatching(/^Not shown: The query asks and compares too much/),
    ]);
    expect((await load(q, parts(1), args, { origin: 'host' })).issues!.map((i) => i.message).join()).not.toMatch(
      /Together/,
    );
  });

  it('a primitive placed by such a query is left out, the others stay', async () => {
    const q = await make(['files.test'], ['files.test']);
    const at = (regex: string) => {
      const test = MS.core.str.match([MS.re(regex), MS.ammp('label_comp_id')]);
      return { molql: MS.struct.generator.atomGroups({ 'residue-test': test }) };
    };
    const tube = (tooltip: string, regex: string) => ({
      kind: 'primitive',
      params: { kind: 'tube', start: at(regex), end: [0, 0, 0], tooltip },
    });
    const document = JSON.parse(scene());
    const find = (n: { kind: string; children?: any[] }): any =>
      n.kind === 'structure' ? n : n.children?.map(find).find(Boolean);
    find(document.root).children.push({
      kind: 'primitives',
      children: [tube('Left out', '^(?!HOH$)R'), tube('Stays', '^REA$')],
    });
    const r = await load(q, JSON.stringify(document), { readAs: undefined }, { origin: 'host' });
    expect(r.issues).toMatchObject([{ code: 'struct.mvs.selector-field' }]);
    expect(r.issues![0].message).toMatch(/^tube\.start selects nothing: The pattern/);
    const made = JSON.stringify([...cells(q).values()].map((c) => c.transform.params));
    expect(made).toContain('Stays');
    expect(made).not.toContain('Left out');
  });

  it('an update leaves what a person and the app made: focus, selection, measurement, component, story', async () => {
    const q = await make();
    await load(q, scene());
    await run(q, 'focus.set', { target: REA });
    await run(q, 'selection.set', { target: REA });
    await run(q, 'measurement.add', { kind: 'orientation', targets: [REA] });
    await run(q, 'component.add', { target: REA });
    const all = () => new Map([...cells(q)].map(([ref, c]) => [ref, c.obj] as const));
    const before = all();
    const { value: focus } = q.models.focus.current;
    expect(focus).toBeDefined();

    const r = await load(q, scene({ color: 'blue' }));
    expect(r).toMatchObject({ changed: true, issues: [] });
    expect([...all().keys()]).toEqual([...before.keys()]);
    const changed = [...all()].filter(([ref, obj]) => obj !== before.get(ref)).map(([ref]) => ref);
    expect(changed.filter((ref) => !ref.startsWith('!mvs-document:'))).toEqual([]);
    expect(q.models.focus.current.value).toBe(focus);
    expect(q.models.selection.parts.value.size).toBe(1);
    expect(q.models.snapshots.steps.value).toEqual([]);
    expect(await load(q, scene({ color: 'blue' }))).toMatchObject({ changed: false });
  });

  it('a hundred updates of one gesture are one step, taken back at once', async () => {
    const q = await make(['files.test'], ['files.test']);
    await load(q, scene());
    const steps = q.models.history.steps.value.length;
    const color = () =>
      [...cells(q).values()]
        .filter((c) => c.transform.transformer.id.endsWith('structure-representation-3d'))
        .map((c) => JSON.stringify((c.transform.params as { colorTheme: object }).colorTheme));
    const before = color();
    for (let i = 0; i < 100; i++) {
      const hex = `#0000${(i + 100).toString(16).padStart(2, '0')}`;
      await q.api.data.loadMvs({ data: scene({ color: hex }), document: 'main', readAs: 'host' } as LoadMvsArgs, {
        gesture: 'slider',
      });
    }
    await q.settle();
    expect(q.models.history.steps.value).toHaveLength(steps + 1);
    expect(color()).not.toEqual(before);
    await run(q, 'history.undo', {});
    expect(color()).toEqual(before);
    // and the app goes on from there
    expect(await load(q, scene({ color: 'green' }))).toMatchObject({ changed: true, issues: [] });
  });

  it('a file that fails is an issue, the rest is there; `retry` reads it again', async () => {
    const q = await make();
    const missing = structure({ url: 'https://files.test/nothing.cif' });
    const r = await load(q, scene({ more: [missing] }));
    expect(r.issues).toMatchObject([{ code: 'struct.mvs.node-failed', severity: 'warning' }]);
    expect(r.issues[0].message).toMatch(/^Not shown: /);
    expect(r.structures).toHaveLength(1);
    // it is in every answer while it fails, and in the Log once
    const logged = () => q.issues.value.filter((i) => i.code === 'struct.mvs.node-failed').length;
    const once = logged();
    expect((await load(q, scene({ color: 'blue', more: [missing] }))).issues).toHaveLength(1);
    expect(logged()).toBe(once);
    expect((await load(q, scene({ color: 'blue', more: [missing] }), { retry: true })).issues).toHaveLength(1);
  });

  it('a story, and a text that is no document, are refused and change nothing', async () => {
    const q = await make();
    await load(q, scene());
    const now = () => [...cells(q)].map(([ref, c]) => [ref, c.transform.version, c.obj?.id]);
    const before = now();
    const snapshots = ['a', 'b'].map((key) => ({ root: JSON.parse(scene()).root, metadata: { key } }));
    const story = JSON.stringify({ kind: 'multiple', metadata, snapshots });
    await expect(load(q, story)).rejects.toMatchObject({ detail: { code: 'struct.mvs.document-story' } });
    await expect(load(q, '{ no')).rejects.toMatchObject({ detail: { code: 'struct.mvs.invalid' } });
    await expect(load(q, scene({ more: [{ kind: 'nonsense' }] }))).rejects.toThrow();
    expect(now()).toEqual(before);
  });

  it('is read as a file unless `readAs` says whose it is, never as more than its run', async () => {
    const q = await make(['files.test'], []);
    const refused = /^Not shown: https:.* is not allowed/;
    expect((await load(q, scene(), { readAs: undefined })).issues[0].message).toMatch(refused);
    expect((await load(q, scene(), { retry: true })).issues).toEqual([]);
    const as = (origin: 'file' | 'link') => load(q, scene({ color: 'blue' }), {}, { origin });
    await expect(as('file')).rejects.toMatchObject({ detail: { code: 'struct.command.scope-widened' } });
    // (a link runs no load of data at all)
    await expect(as('link')).rejects.toMatchObject({ detail: { code: 'struct.security.link-refused' } });
  });

  it('options that need a document, or that it does not take, are refused by name', async () => {
    const q = await make();
    for (const args of [
      { document: '' },
      { document: undefined },
      { document: undefined, readAs: undefined, retry: true },
      { snapshots: 'append' },
      { firstSnapshot: 'a' },
    ] as Partial<LoadMvsArgs>[])
      await expect(load(q, scene(), args), JSON.stringify(args)).rejects.toMatchObject({
        detail: { code: 'struct.mvs.document-options' },
      });
  });

  it('updates not waited for: the last one is what is there; one stopped leaves the picture of before', async () => {
    const q = await make();
    const colors = ['red', 'green', 'blue', '#010203'];
    await Promise.all(colors.map((color) => load(q, scene({ color }))));
    const shown = () => JSON.stringify([...cells(q).values()].map((c) => c.transform.params));
    expect(shown()).toContain(String(0x010203));
    const before = [...cells(q)].map(([ref, c]) => [ref, c.transform.version, c.status]);
    const stop = new AbortController();
    const stopped = load(q, scene({ url: 'https://files.test/1crn.cif' }), {}, { signal: stop.signal });
    // (once its file is there, before it is drawn)
    q.host.engine.state.data.events.object.created.subscribe(() => stop.abort());
    await expect(stopped).rejects.toThrow();
    await q.settle();
    expect([...cells(q)].map(([ref, c]) => [ref, c.transform.version, c.status])).toEqual(before);
  });

  it('a session with a document’s cells opens, and the app updates them', async () => {
    const q = await make(['files.test'], ['files.test']);
    await load(q, scene());
    const saved = q.host.engine.state.data.getSnapshot();
    const refs = [...cells(q).keys()];
    await load(q, scene({ url: 'https://files.test/1crn.cif' }));
    await q.host.engine.runTask(q.host.engine.state.data.setSnapshot(saved));
    expect([...cells(q).keys()].sort()).toEqual(refs.sort());
    await load(q, scene({ color: 'blue' }));
    expect([...cells(q).keys()].sort()).toEqual(refs);
    for (const c of cells(q).values()) expect(c.status).toBe('ok');
  });

  it('a structure changed for another, undone and redone', async () => {
    // (an undo reads what it brings back as a file's: any load's does)
    const q = await make(['files.test'], ['files.test']);
    await load(q, scene());
    const residues = () =>
      [...cells(q).values()]
        .filter((c) => c.transform.transformer.id.endsWith('structure-from-model'))
        .map((c) => (c.obj?.data as { elementCount: number } | undefined)?.elementCount);
    const before = residues();
    await load(q, scene({ url: 'https://files.test/1crn.cif' }));
    const after = residues();
    expect(after).not.toEqual(before);
    await run(q, 'history.undo', {});
    expect(residues()).toEqual(before);
    await run(q, 'history.redo', {});
    expect(residues()).toEqual(after);
  });
});

describe('its canvas and camera', () => {
  const canvasNode = (background_color: string, custom?: object) => ({
    kind: 'canvas',
    params: { background_color },
    ...(custom ? { custom: { molstar_postprocessing: custom } } : {}),
  });
  const attached = async () => {
    const q = await make();
    const standIn = standInCanvasHost();
    await q.attachCanvas(standIn.host as never);
    await q.settle();
    const props = () => q.host.engine.canvas3d!.props;
    return { q, props };
  };

  it('writes only what it names, and puts that back when it no longer does', async () => {
    const { q, props } = await attached();
    const before = structuredClone(props());
    await load(q, scene());
    expect(props()).toEqual(before);
    await load(q, scene({ more: [canvasNode('#102030')] }));
    expect(props().renderer.backgroundColor).toBe(0x102030);
    expect(props().postprocessing).toEqual(before.postprocessing);
    expect(props().trackball).toEqual(before.trackball);
    await load(q, scene({ more: [canvasNode('#102030', { enable_outline: true })] }));
    expect(props().postprocessing.outline.name).toBe('on');
    await load(q, scene());
    expect(props()).toEqual(before);
  });

  it('what somebody changed since is theirs', async () => {
    const { q, props } = await attached();
    await load(q, scene({ more: [canvasNode('#102030')] }));
    const { renderer } = props();
    q.host.engine.setCanvas3DProps({ renderer: { ...renderer, backgroundColor: 0x445566 as never } });
    await load(q, scene());
    expect(props().renderer.backgroundColor).toBe(0x445566);
  });

  it('its camera when it says it differently, unless told; `loaded` says which', async () => {
    const { q } = await attached();
    const heard: LoadEvent[] = [];
    q.registry.listen('loaded', (e) => heard.push(e as LoadEvent));
    const at = (x: number) => ({ kind: 'camera', params: { target: [x, 0, 0], position: [x, 0, 50], up: [0, 1, 0] } });
    const { camera } = q.host.engine.canvas3d!;
    const target = () => camera.state.target[0];
    await load(q, scene({ more: [at(7)] }));
    expect(target()).toBeCloseTo(7);
    // a person turns it: an update of something else leaves it
    camera.setState({ target: [3, 0, 0] as never }, 0);
    await load(q, scene({ color: 'blue', more: [at(7)] }));
    expect(target()).toBeCloseTo(3);
    await load(q, scene({ color: 'blue', more: [at(7)] }), { camera: 'apply' });
    expect(target()).toBeCloseTo(7);
    await load(q, scene({ color: 'blue', more: [at(9)] }));
    expect(target()).toBeCloseTo(9);
    await load(q, scene({ color: 'blue', more: [at(11)] }), { camera: 'keep' });
    expect(target()).toBeCloseTo(9);
    // (nothing new was made by the updates)
    expect(heard.map((e) => [e.first, e.camera])).toEqual([[true, true]]);
    await load(q, scene({ url: 'https://files.test/1crn.cif', more: [at(11)] }));
    expect(heard.map((e) => [e.first, e.camera])).toEqual([
      [true, true],
      [false, false],
    ]);
  });
});

describe('themes among the colors of a representation', () => {
  it('a layer’s theme gets the data it reads: secondary structure under a colored residue', async () => {
    const q = await make();
    const root = JSON.parse(scene()).root;
    const [representation] = root.children[0].children[0].children[0].children[0].children;
    representation.children = [
      { kind: 'color', params: {}, custom: { molstar_color_theme_name: 'secondary-structure' } },
      { kind: 'color', params: { color: '#ff0000', selector: { label_asym_id: 'A', label_seq_id: 1 } } },
    ];
    await load(q, JSON.stringify({ metadata, root }));
    const cell = [...cells(q).values()].find((c) =>
      c.transform.transformer.id.endsWith('structure-representation-3d'),
    )!;
    const params = cell.transform.params as { colorTheme: { name: string } };
    expect(params.colorTheme.name).toBe('mvs-multilayer');
    const { repr, sourceData } = cell.obj!.data as {
      repr: { theme: { color: { color: (l: unknown, secondary: boolean) => number } } };
      sourceData: Structure;
    };
    const colors: number[] = [];
    const l = StructureElement.Location.create(sourceData);
    for (const unit of sourceData.units) {
      l.unit = unit;
      for (let i = 0; i < unit.elements.length; i++) {
        l.element = unit.elements[i];
        colors.push(repr.theme.color.color(l, false));
      }
    }
    expect(colors[0]).toBe(0xff0000);
    // the helices, the strands and the rest (one color, were the secondary structure not there)
    expect(new Set(colors.slice(20)).size).toBeGreaterThan(2);
  });
});
