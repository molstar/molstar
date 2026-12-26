/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testSecurityDefaults } from '@molstar/struct-plugin/security/policy';
import { recordingAssets, testStructPlugin } from '@molstar/struct-plugin/testing';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { type ExampleScript, ExampleScripts } from '../examples.js';
import { CommandLanguage } from '../struct-plugin.js';
import { commandLanguageModels } from '../struct/plugin.js';
import type { ScriptFile } from '../struct/stub.js';

// The command language on Struct* (_spec §11.1): the lazy extension over the default composition, 1CBS from the
// examples given as a file. Each example script runs whole through the console's model (as a drop and Enter do); a
// submission is one step, all or nothing; every error of a text is said before anything runs; a script file opened
// goes to the composer and runs nothing (EC-289). No network.

const examples = new URL('../../../../../data/examples/', import.meta.url);
const fixture = (name: string): Uint8Array => new Uint8Array(readFileSync(new URL(name, examples)));

// Measurement texts are drawn into a font atlas, which Node has no canvas for: a stand-in that draws nothing.
beforeAll(() => {
  const context = {
    measureText: () => ({ width: 8 }),
    clearRect() {},
    fillText() {},
    getImageData: (_x: number, _y: number, w: number, h: number) => ({ data: new Uint8ClampedArray(w * h * 4) }),
  };
  setCanvasModule({ createCanvas: () => ({ getContext: () => context }) });
});
// The module state this file changed, put back (files share their worker's modules: AGENTS.md): the canvas module and
// the atlases drawn with it (a cached atlas makes a later file's labels without a canvas)
afterAll(() => {
  setCanvasModule(undefined as never);
  clearFontAtlasCache();
});

const plugins: StructPlugin[] = [];
afterEach(async () => {
  vi.unstubAllGlobals();
  for (const p of plugins.splice(0)) await p.dispose();
});

async function plugin(): Promise<StructPlugin> {
  const p = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [CommandLanguage],
  });
  plugins.push(p);
  return p;
}

async function with1cbs(): Promise<StructPlugin> {
  const p = await plugin();
  const r = await p.commands.run(
    'data.load-files',
    { files: [{ name: '1cbs.cif', bytes: fixture('1cbs_updated.cif') }] },
    {
      origin: 'host',
    },
  );
  expect(r.ok, r.message).toBe(true);
  await p.settle();
  return p;
}

type Run = {
  ok: boolean;
  message?: string;
  value?: unknown;
  code?: string;
  detail?: { code?: string; data?: unknown };
};
const run = (p: StructPlugin, dialect: 'pymol' | 'vmd', source: string, files: ScriptFile[] = []) =>
  (p.commands as unknown as { run(id: string, args: object, o?: object): Promise<Run> }).run(
    'script.run',
    { dialect, source, files },
    { origin: 'person' },
  );

/** The scene as plain data: each structure's components and their representations' types. */
function sceneOf(p: StructPlugin): string[] {
  const out: string[] = [];
  for (const s of p.models.scene.roots.value) {
    if (s.kind !== 'structure') continue;
    for (const c of p.models.scene.children(s.id).value) {
      if (c.kind !== 'component') continue;
      const reps = p.models.scene
        .children(c.id)
        .value.filter((r) => r.kind === 'representation')
        .map((r) => r.label);
      out.push(`${c.label}: ${reps.join(', ')}`);
    }
  }
  return out;
}

/** The example's lines that need a canvas (the camera's moves, the display), left out headless. */
const NeedsCanvas = {
  pymol: /^\s*(orient|zoom|center|turn|move|reset)\b/,
  vmd: /^\s*(display|axes|rotate|translate|scale)\b/,
  chimerax: /^\s*(view|turn|zoom|camera|set bgColor)\b/,
};

async function replay(example: ExampleScript) {
  const p = await plugin();
  const console = commandLanguageModels((await loaded(p)).models)!.console;
  const files: ScriptFile[] = [
    ...example.scripts.map((s) => ({
      name: s.name,
      bytes: new TextEncoder().encode(
        s.text
          .split('\n')
          .filter((line) => !NeedsCanvas[example.dialect].test(line))
          .join('\n'),
      ),
    })),
    ...example.structures.map((s) => ({ name: s.name, bytes: fixture(s.example) })),
  ];
  console.addFiles(files);
  await console.submit('');
  return { p, entries: console.entries.value };
}

/** The plugin with the extension loaded (what a first use does). */
async function loaded(p: StructPlugin): Promise<StructPlugin> {
  const r = await p.extensions.load('command-language');
  expect(r).toEqual({ ok: true });
  return p;
}

describe('the command language on Struct*: the example scripts', () => {
  for (const example of ExampleScripts) {
    it(`${example.title}: runs whole, no error, no warning but the known ones`, async () => {
      const { entries } = await replay(example);
      expect(entries.map((e) => e.input)).toEqual([example.scripts[0].name]);
      const [entry] = entries;
      const said = entry.lines.map((l) => `${l.kind}: ${l.text}`).join('\n');
      expect(entry.state, said).toBe('done');
      const known = example.warns ?? [];
      const warned = entry.lines.filter((l) => l.kind === 'warning').map((l) => l.text);
      expect(
        warned.filter((w) => !known.some((k) => w.includes(k))),
        said,
      ).toEqual([]);
    });
  }
});

describe('the command language on Struct*: a submission', () => {
  it('is lazy: the stub lists script.run and the formats; the first run loads it', async () => {
    const p = await with1cbs();
    expect(p.extensions.list.value.find((e) => e.id === 'command-language')?.state).toBe('stub');
    expect(p.models.formats.value.filter((f) => f.owner === 'command-language').map((f) => [f.id, f.state])).toEqual([
      ['pymol-script', 'lazy'],
      ['vmd-script', 'lazy'],
      ['chimerax-script', 'lazy'],
    ]);
    // the stub declares no params (the app's start carries no shape); the loaded command brings them
    expect(CommandLanguage.stub.commands?.find((c) => c.id === 'script.run')?.params).toBeUndefined();
    const r = await run(p, 'pymol', 'color red, chain A');
    expect(r.ok, r.message).toBe(true);
    expect(p.extensions.list.value.find((e) => e.id === 'command-language')?.state).toBe('loaded');
    const params = (p.commands.get('script.run') as { params?: () => object }).params?.();
    expect(Object.keys(params ?? {})).toEqual(['dialect', 'source', 'files', 'folder', 'download']);
    expect(r.message).toMatch(/^Colored \d+ atoms #ff0000\.$/);
    // no alias the menu's `pymol ` prefix would shadow
    const alias = (p.commands.get('script.run') as { alias?: string[] }).alias ?? [];
    expect(alias.filter((a) => /^(pymol|vmd) /.test(a))).toEqual([]);
  });

  it('PyMOL: align moves a structure from where a MolViewSpec document placed it; Undo puts it back there', async () => {
    const p = await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
      extensions: [CommandLanguage],
      assets: recordingAssets((url) => fixture(url.split('/').pop()!)),
      config: { security: { test: { file: { hosts: ['lab.example'] } } } } as never,
    });
    plugins.push(p);
    const structure = (ref: string, url: string, ...children: object[]) => ({
      kind: 'download',
      params: { url },
      children: [
        {
          kind: 'parse',
          params: { format: url.endsWith('bcif') ? 'bcif' : 'mmcif' },
          children: [{ kind: 'structure', ref, params: { type: 'model' }, children }],
        },
      ],
    });
    const away = { kind: 'transform', params: { rotation: [1, 0, 0, 0, 1, 0, 0, 0, 1], translation: [40, 0, 0] } };
    const metadata = { version: '1', timestamp: '2026-01-01T00:00:00Z' };
    const children = [
      structure('a', 'https://lab.example/1cbs_full.bcif'),
      structure('b', 'https://lab.example/1crn.cif', away),
    ];
    const data = JSON.stringify({ metadata, root: { kind: 'root', children } });
    const loadedOne = await p.commands.run('data.load-mvs', { data } as never, { origin: 'host' });
    expect(loadedOne.ok, loadedOne.message).toBe(true);
    await p.settle();
    const [, moved] = p.models.scene.roots.value.filter((n) => n.kind === 'structure');
    const matrix = async () => {
      const r = await p.commands.run('move.pose', { ref: moved.id });
      if (!r.ok) throw new Error(r.message);
      return (r.value?.matrix ?? []).map((v) => Math.round(v * 1e4) / 1e4 + 0);
    };
    const align = async () => {
      const r = await run(p, 'pymol', 'align 1crn, 1cbs');
      expect(r.ok, r.message).toBe(true);
      await p.settle();
      return matrix();
    };
    const placed = await matrix();
    expect(placed.slice(12, 15)).toEqual([40, 0, 0]);
    const aligned = await align();
    expect(aligned).not.toEqual(placed);
    await p.commands.run('history.undo', {});
    await p.settle();
    expect(await matrix()).toEqual(placed);
    // where it lands is not of where it was
    await p.commands.run('move.nudge', { ref: moved.id, by: [0, 9, 0], turn: { axis: [0, 1, 0], angle: 50 } } as never);
    await p.settle();
    expect(await align()).toEqual(aligned);
  });

  it('what a command warned of is a line of its own in the Console, said once', async () => {
    const p = await plugin();
    const files = ['1cbs_updated.cif', '1crn.cif'].map((name) => ({ name, bytes: fixture(name) }));
    expect((await p.commands.run('data.load-files', { files }, { origin: 'host' })).ok).toBe(true);
    await p.settle();
    const console = commandLanguageModels((await loaded(p)).models)!.console;
    // (the languages name every target, so a superposition of theirs has nothing to warn of yet: one is put in)
    const warnings = ['The first was passed over', 'The second too'];
    const { group } = p.commands;
    const spy = vi.spyOn(p.commands, 'group').mockImplementation(((label: string, body: never, ...rest: never[]) =>
      (group as (...args: unknown[]) => unknown).call(
        p.commands,
        label,
        (scope: { run(id: string, ...args: unknown[]): Promise<object> }) =>
          (body as (scope: object) => unknown)({
            ...scope,
            run: async (id: string, ...args: unknown[]) => {
              const r = (await scope.run(id, ...args)) as { message?: string; value?: object };
              if (!id.startsWith('superposition.')) return r;
              return {
                ...r,
                message: `${r.message}. ${warnings[0]} (and 1 more)`,
                value: { ...r.value, warnings },
              };
            },
          }),
        ...rest,
      )) as never);
    await console.submit('align 1crn, 1cbs');
    spy.mockRestore();
    const lines = console.entries.value.at(-1)!.lines;
    expect(lines.filter((l) => l.kind === 'warning').map((l) => l.text)).toEqual(warnings);
    expect(lines.filter((l) => l.text.includes(warnings[0]))).toHaveLength(1);
    expect(lines.some((l) => l.kind === 'did' && l.text.startsWith('Superposed onto'))).toBe(true);
  });

  it('PyMOL: one step, which Undo takes back whole', async () => {
    const p = await with1cbs();
    const before = sceneOf(p);
    const steps = p.models.history.steps.value.length;
    const r = await run(p, 'pymol', 'show spheres, resn REA\ncolor red, chain A\nshow sticks, chain A and resi 1-10');
    expect(r.ok, r.message).toBe(true);
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    expect(sceneOf(p)).not.toEqual(before);
    expect((await p.commands.run('history.undo')).ok).toBe(true);
    await p.settle();
    expect(sceneOf(p)).toEqual(before);
  });

  it('a step’s runs say what was done to what in the person’s words (plugin › History › Step labels)', async () => {
    const p = await with1cbs();
    expect((await run(p, 'pymol', 'color red, resn REA')).ok).toBe(true);
    expect(p.models.history.steps.value[0].runs).toContain('Color resn REA red');
    expect((await run(p, 'pymol', 'show sticks, chain A')).ok).toBe(true);
    expect(p.models.history.steps.value[0].runs).toContain('Show chain A as ball & stick');
    for (const s of p.models.history.steps.value.flatMap((x) => x.runs))
      expect(s).not.toMatch(/the query|#ff0000|Show sticks as/);
  });

  it("PyMOL's transparency is how transparent (1 fully, 0.5 half), for every *_transparency", async () => {
    const p = await with1cbs();
    const said = async (line: string) => {
      const r = await run(p, 'pymol', line);
      expect(r.ok, r.message).toBe(true);
      return r.message;
    };
    expect(await said('set transparency, 1, resn REA')).toMatch(/atoms 100% transparent/);
    expect(await said('set cartoon_transparency, 1, chain A')).toMatch(/atoms 100% transparent/);
    expect(await said('set stick_transparency, 0.5, resn REA')).toMatch(/atoms 50% transparent/);
    expect(await said('set sphere_transparency, 0, resn REA')).toMatch(/atoms 0% transparent/);
  });

  it('with nothing loaded: a selection says how to load, a count that there is nothing', async () => {
    const p = await plugin();
    for (const text of ['select chain A', 'select x, resi 5', 'color red, sele'])
      expect(await run(p, 'pymol', text), text).toMatchObject({
        ok: false,
        message: expect.stringMatching(/nothing is loaded\.$/),
        hint: 'Load a structure first: fetch 1cbs.',
      });
    for (const text of ['count_atoms sele', 'count_atoms'])
      expect(
        ((await run(p, 'pymol', text)) as never as { value: { outputs: { text: string }[] } }).value.outputs[0].text,
      ).toBe('0: nothing is loaded');
  });

  it("PyMOL's transparency 1 is the person's look, not a hide: Show keeps it, Hide hides on top", async () => {
    const p = await with1cbs();
    expect((await run(p, 'pymol', 'set transparency, 1, resn REA')).ok).toBe(true);
    const structure = p.models.scene.current.value[0];
    const layers = () => p.models.looks.committedLayers(structure).value.filter((l) => l.kind === 'transparency');
    expect(layers().map((l) => [l.value, l.role])).toEqual([[1, undefined]]);
    // the selection bar's Show finds no hide there: the transparency stays
    await p.commands.run('representation.show', { target: 'ligand' });
    expect(layers().map((l) => l.value)).toEqual([1]);
    // and Hide is not "hidden already": it adds its own layer
    const hide = await p.commands.run('representation.hide', { target: 'ligand' });
    expect(hide.ok && (hide as { changed?: boolean }).changed !== false, hide.message).toBe(true);
    expect(layers().map((l) => [l.value, l.role])).toEqual([
      [1, undefined],
      [1, 'hide'],
    ]);
    await p.commands.run('representation.show', { target: 'ligand' });
    expect(layers().map((l) => [l.value, l.role])).toEqual([[1, undefined]]);
  });

  it('a typed line that does not read stays at the field (reporting › Language: a check before a run), unlogged', async () => {
    const p = await with1cbs();
    const console = commandLanguageModels((await loaded(p)).models)!.console;
    expect(console.inspect('load nonexistent_xyz.pdb').kind).toBe('error');
    expect(await console.submit('load nonexistent_xyz.pdb')).toEqual([]);
    p.models.log.flush();
    expect(p.models.log.entries.value.filter((e) => e.source === 'script')).toEqual([]);
  });

  it('a submitted script refused before it runs is in the plugin’s log, as a failed run is (reporting › One log)', async () => {
    const p = await with1cbs();
    const console = commandLanguageModels((await loaded(p)).models)!.console;
    console.addFiles([{ name: 'bad.pml', bytes: new TextEncoder().encode('load nonexistent_xyz.pdb\n') }]);
    await console.submit('');
    expect(console.entries.value.map((e) => [e.input, e.state])).toContainEqual(['bad.pml', 'failed']);
    p.models.log.flush();
    const logged = p.models.log.entries.value.filter((e) => e.source === 'script' && e.kind === 'error');
    expect(logged.map((e) => e.text).join('\n')).toMatch(/nonexistent_xyz\.pdb/);
    // a runtime failure: the runner's entry, once
    await console.submit('color blue, resn ZZZ');
    p.models.log.flush();
    expect(p.models.log.entries.value.filter((e) => e.text.includes('resn ZZZ'))).toHaveLength(1);
  });

  it('VMD: reps added to the top molecule, in its own step', async () => {
    const p = await with1cbs();
    const r = await run(p, 'vmd', 'mol representation Licorice\nmol selection {resname REA}\nmol addrep top');
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    expect(sceneOf(p).some((c) => c.startsWith('sticks: resname REA'))).toBe(true);
  });

  it('every error of a text is said before anything runs (EC-228)', async () => {
    const p = await with1cbs();
    const before = sceneOf(p);
    const steps = p.models.history.steps.value.length;
    const r = await run(p, 'pymol', 'show sticks, resn REA\nshwo cartoon\ncolor nocolor, chain A');
    expect(r.ok).toBe(false);
    expect(r.code).toBe('invalid');
    expect(r.message?.split('\n')).toHaveLength(2);
    expect(r.message).toMatch(/line 2/);
    expect(r.message).toMatch(/line 3/);
    expect(sceneOf(p)).toEqual(before);
    expect(p.models.history.steps.value.length).toBe(steps);
  });

  it('a runtime failure names its line, and the lines before it are undone (EC-228)', async () => {
    const p = await with1cbs();
    const before = sceneOf(p);
    const steps = p.models.history.steps.value.length;
    const r = await run(p, 'pymol', 'show sticks, resn REA\ncolor red, chain A\ncolor blue, resn ZZZ');
    expect(r.ok).toBe(false);
    expect(r.code).toBe('failed');
    expect(r.message).toMatch(/line 3/);
    expect(r.message).toMatch(/2 lines before it were undone/);
    await p.settle();
    expect(sceneOf(p)).toEqual(before);
    expect(p.models.history.steps.value.length).toBe(steps);
  });

  it('VMD loads with its look: one rep, Lines of everything', async () => {
    const p = await plugin();
    const r = await run(p, 'vmd', 'mol new 1cbs.cif', [{ name: '1cbs.cif', bytes: fixture('1cbs_updated.cif') }]);
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    expect(sceneOf(p)).toEqual(['all: Line']);
  });

  it('an index of VMD is one atom wherever it is written: printed, selected, measured', async () => {
    const p = await with1cbs();
    const said = async (source: string) => {
      const r = await run(p, 'vmd', source);
      expect(r.ok, r.message).toBe(true);
      return r.message!;
    };
    // the file's rows: 1 is the first residue's CA, 4 its CB
    expect(await said('set a [atomselect top "resid 1 and name CA"]\n$a get index')).toMatch(/\b1\b/);
    expect(await said('set b [atomselect top "index 1"]\n$b get {name resid index serial}')).toContain('{CA 1 1 2}');
    expect(await said('set c [atomselect top "index 0"]\n$c get {name index serial}')).toContain('{N 0 1}');
    expect(Number(/[\d.]+/.exec(await said('measure bond {0 1}'))![0])).toBeCloseTo(1.5, 1);
    expect(Number(/[\d.]+/.exec(await said('measure bond {0 4}'))![0])).toBeCloseTo(2.5, 0);
    // a label's reads it as PyMOL's selections do, from 1
    expect(await said('set d [atomselect top "serial 1"]\n$d get index')).toMatch(/\b0\b/);
  });

  it('a script file opened goes to the Console composer and runs nothing (EC-289)', async () => {
    const p = await with1cbs();
    const before = sceneOf(p);
    const steps = p.models.history.steps.value.length;
    const pml = { name: 'style.pml', bytes: new TextEncoder().encode('as cartoon\ncolor red\n') };
    const r = await p.commands.run('data.load-files', { files: [pml] }, { origin: 'person' });
    expect(r.ok, r.message).toBe(true);
    await p.settle();
    const console = commandLanguageModels(p.models)!.console;
    expect(console.files.value.map((f) => f.name)).toEqual(['style.pml']);
    expect(console.entries.value).toEqual([]);
    expect(sceneOf(p)).toEqual(before);
    expect(p.models.history.steps.value.length).toBe(steps);
    // Enter runs it
    await console.submit('');
    expect(console.entries.value.map((e) => [e.input, e.state])).toEqual([['style.pml', 'done']]);
  });
});

const runWith = (p: StructPlugin, source: string, options: object, files: ScriptFile[] = [], dialect = 'pymol') =>
  (p.commands as unknown as { run(id: string, args: object, o?: object): Promise<Run> }).run(
    'script.run',
    { dialect, source, files },
    options,
  );
const namesOf = (p: StructPlugin) => commandLanguageModels(p.models)!.names.value;
/** The names saved, which are the viewer's own. */
const saved = (p: StructPlugin) => p.models.selection.named.value.map((n) => n.name);
const atomsSelected = (p: StructPlugin) => p.models.selection.summary.value.count.atoms;
const camera = async (p: StructPlugin) => {
  const r = await p.commands.run('camera.snapshot', {});
  return JSON.stringify(r.ok ? r.value : undefined);
};

describe('the command language on Struct*: one step, all or nothing (_spec §11.1)', () => {
  it('the names, rep defaults and display are part of the step: Undo takes a name back, so it no longer resolves', async () => {
    const p = await with1cbs();
    expect((await run(p, 'pymol', 'select site, resn REA\nas sticks, site')).ok).toBe(true);
    expect(saved(p)).toEqual(['site']);
    const style = namesOf(p).repDefaults.style;
    expect((await run(p, 'vmd', 'mol representation Licorice')).ok).toBe(true);
    expect(namesOf(p).repDefaults.style).not.toBe(style);
    expect((await p.commands.run('history.undo')).ok).toBe(true);
    expect(namesOf(p).repDefaults.style).toBe(style);
    expect((await p.commands.run('history.undo')).ok).toBe(true);
    await p.settle();
    expect(saved(p)).toEqual([]);
    const r = await run(p, 'pymol', 'show sticks, site');
    expect(r.ok).toBe(false);
    expect(r.code).toBe('invalid');
    expect(r.message).toMatch(/site/);
    // and Redo brings it back
    expect((await p.commands.run('history.redo')).ok).toBe(true);
    expect(saved(p)).toEqual(['site']);
  });

  it('the names are the viewer’s saved ones: read, replaced and removed on either side', async () => {
    const p = await with1cbs();
    const atoms = (text: string) => p.targets.resolve(text).count.atoms;
    const r = await run(p, 'pymol', 'select site, resn REA');
    expect((r.value as { outputs: { text: string }[] }).outputs[0].text).toBe("Named 'resn REA' site (22 atoms).");
    expect(['site', 'vmd: site', 'jmol: site', 'chimerax: site'].map(atoms)).toEqual([22, 22, 22, 22]);
    await p.commands.run('selection.save-named', { name: 'Mine', target: 'resi 45' });
    const said = async (dialect: 'pymol' | 'vmd', source: string) => {
      const { ok, message, value } = await run(p, dialect, source);
      return ok ? (value as { outputs: { text: string }[] }).outputs.map((o) => o.text).join(' ') : message;
    };
    expect(await said('pymol', 'count_atoms mine')).toBe(`${atoms('resi 45')}`);
    expect(await said('vmd', 'set s [atomselect top "Mine or site"]\n$s num')).toBe(`${atoms('resi 45') + 22}`);
    expect(await said('pymol', 'get_names')).toMatch(/ site Mine$/);
    expect((await run(p, 'pymol', 'delete mine')).ok).toBe(true);
    expect(saved(p)).toEqual(['site']);
    // one written over keeps its name, whatever the viewer does with its own
    await run(p, 'pymol', 'select site, resi 45');
    expect([saved(p), atoms('site')]).toEqual([['site'], atoms('resi 45')]);
    expect((await run(p, 'pymol', 'delete all')).ok).toBe(true);
    expect(saved(p)).toEqual([]);
  });

  it('an image not made is said: the step is made without it', async () => {
    const p = await with1cbs();
    const steps = p.models.history.steps.value.length;
    const r = await run(p, 'pymol', 'color red, chain A\npng out.png');
    expect(r.ok, r.message).toBe(true);
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    const outputs = (r.value as { outputs: { kind: string; text: string; source: string }[] }).outputs;
    expect(outputs.map((o) => [o.source, o.kind])).toEqual([
      ['color red, chain A', 'did'],
      ['png out.png', 'warning'],
    ]);
    expect(outputs[1].text).toMatch(/^The image was not saved: /);
  });

  it("a URL-origin run: its inner reads are judged by its scope (a file it opened: the file's hosts)", async () => {
    const assets = recordingAssets((url) => (url.endsWith('/1cbs.cif') ? fixture('1cbs_updated.cif') : undefined));
    const p = await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
      extensions: [CommandLanguage],
      assets,
      // the URL origin may read lab.example; a file may not
      config: { security: { test: { url: { hosts: ['lab.example'] } } } } as never,
    });
    plugins.push(p);
    const source = 'load https://lab.example/1cbs.cif';
    // the step's group carries the run's scope (its inner runs and the behaviors they wake are judged by it)
    const group = vi.spyOn(p.commands, 'group');
    const scope = { origin: 'file' as const };
    const refused = await runWith(p, source, { origin: 'url', scope });
    const step = group.mock.calls.find((c) => String(c[0]).startsWith('PyMOL: '));
    // both say the scope: it is what the guards, the reads and the step's words go by (plugin › Commands › Runner)
    expect(step?.[3]).toMatchObject({ origin: 'file', scope });
    group.mockRestore();
    expect(refused.ok).toBe(false);
    // refused by the file's hosts before it was read
    expect(assets.reads).toEqual([]);
    expect(p.models.scene.roots.value).toEqual([]);
    const r = await runWith(p, source, { origin: 'url' });
    expect(r.ok, r.message).toBe(true);
    expect(assets.reads).toEqual(['https://lab.example/1cbs.cif']);
  });

  describe('a failure takes back every line before it', () => {
    it('a load line', async () => {
      const p = await plugin();
      const steps = p.models.history.steps.value.length;
      const r = await run(p, 'pymol', 'load 1cbs.cif\ncolor blue, resn ZZZ', [
        { name: '1cbs.cif', bytes: fixture('1cbs_updated.cif') },
      ]);
      expect(r.code).toBe('failed');
      await p.settle();
      expect(p.models.scene.roots.value).toEqual([]);
      expect(namesOf(p).objects).toEqual({});
      expect(p.models.history.steps.value.length).toBe(steps);
    });

    it('a selection and a name', async () => {
      const p = await with1cbs();
      const r = await run(p, 'pymol', 'select site, resn REA\ncolor blue, resn ZZZ');
      expect(r.code).toBe('failed');
      await p.settle();
      expect(atomsSelected(p)).toBe(0);
      expect(saved(p)).toEqual([]);
    });

    it('the camera', async () => {
      const p = await with1cbs();
      const before = await camera(p);
      const r = await run(p, 'pymol', 'zoom resn REA, 5\ncolor blue, resn ZZZ');
      expect(r.code).toBe('failed');
      await p.settle();
      expect(await camera(p)).toBe(before);
    });

    it('the camera of an aborted run', async () => {
      const p = await with1cbs();
      const before = await camera(p);
      const at = JSON.stringify(p.models.camera.view().value);
      const abort = new AbortController();
      let moved = false;
      const sub = p.models.camera.view().subscribe(() => {
        if (moved) return;
        moved = JSON.stringify(p.models.camera.view().value) !== at;
        if (moved) abort.abort();
      });
      const r = await runWith(p, 'zoom resn REA, 5\ncolor red, chain A', { origin: 'person', signal: abort.signal });
      sub.unsubscribe();
      expect({ ok: r.ok, moved }).toEqual({ ok: false, moved: true });
      await p.settle();
      expect(await camera(p)).toBe(before);
    });

    it('an aborted run', async () => {
      const p = await with1cbs();
      const before = sceneOf(p);
      const steps = p.models.history.steps.value.length;
      const abort = new AbortController();
      // aborted once its first line named the selection
      const sub = (await loaded(p)).models.selection.named.subscribe((n) => {
        if (n.length) abort.abort();
      });
      const r = await runWith(p, 'select site, resn REA\nshow sticks, resn REA\ncolor red, chain A', {
        origin: 'person',
        signal: abort.signal,
      });
      sub.unsubscribe();
      expect(r.ok).toBe(false);
      await p.settle();
      expect(sceneOf(p)).toEqual(before);
      expect(saved(p)).toEqual([]);
      expect(atomsSelected(p)).toBe(0);
      expect(p.models.history.steps.value.length).toBe(steps);
    });

    it('a file-origin run', async () => {
      const p = await with1cbs();
      const before = sceneOf(p);
      const steps = p.models.history.steps.value.length;
      const r = await runWith(p, 'select site, resn REA\nshow sticks, site\ncolor blue, resn ZZZ', { origin: 'file' });
      expect(r.code).toBe('failed');
      await p.settle();
      expect(sceneOf(p)).toEqual(before);
      expect(saved(p)).toEqual([]);
      expect(p.models.history.steps.value.length).toBe(steps);
    });
  });
});

describe('right after a load', () => {
  const start = async () => {
    let answer!: () => void;
    const asked = new Promise<void>((go) => {
      vi.stubGlobal('fetch', async () => {
        go();
        await new Promise<void>((r) => (answer = r));
        return new Response(fixture('1cbs_updated.cif') as BodyInit);
      });
    });
    const p = await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
      extensions: [CommandLanguage],
      assets: () => ({ manager: new DefaultAssetManager() }),
      config: { security: { test: testSecurityDefaults({ hosts: ['a.test'] }) } } as never,
    });
    plugins.push(p);
    return { p, asked, answer: () => answer() };
  };
  const load = (p: StructPlugin, o: object = {}) =>
    p.commands.run('data.load-url', { url: 'https://a.test/1cbs.cif', format: 'mmcif' }, o as never);
  const script = (p: StructPlugin, source: string, o: object = {}) =>
    p.commands.run('script.run', { dialect: 'pymol', source }, o as never);

  it.each(['color red, chain A', 'color red, 1cbs'])('by code waits for it: %s', async (source) => {
    const { p, asked, answer } = await start();
    const loaded = load(p);
    const ran = script(p, source);
    await asked;
    answer();
    expect(await loaded).toMatchObject({ ok: true });
    expect(await ran).toMatchObject({ ok: true });
  });

  it('a press waits for what its text names, not for another', async () => {
    const { p, asked, answer } = await start();
    const o = { origin: 'person' };
    const loaded = load(p, o);
    await asked;
    expect(await script(p, 'color red, chain A', o)).toMatchObject({ ok: false });
    const ran = script(p, 'color red, 1cbs', o);
    await new Promise((r) => setTimeout(r, 20));
    answer();
    await loaded;
    expect(await ran).toMatchObject({ ok: true });
  });
});
