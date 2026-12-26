/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { isOneOf } from '@molstar/core/util/commands-in-words';
import { DefaultStructPluginSpec } from '../../default.js';
import { MemoryAssets } from '../../features/volume/_test/fixtures.js';
import { createStructPlugin, type StructPlugin } from '../../index.js';
import { colorThemesOf, representationsOf } from '../can.js';
import { testSecurityDefaults } from '../../security/policy.js';
import { fakeImagePass, standInCanvasHost, withImagePass } from '../../testing-canvas.js';

// Every line that `describe({ can })` prints runs as it is printed, on what is loaded (plugin › Reporting › Describing).

const read = (name: string) => new Uint8Array(readFileSync(resolve(process.cwd(), name)));
const Url = 'https://files.example.org';
const Files = {
  [`${Url}/1cbs.bcif`]: read('data/examples/1cbs_full.bcif'),
  [`${Url}/2ocj.bcif`]: read('data/examples/2ocj.bcif'),
  'https://files.rcsb.org/download/1CRN.cif': read('data/examples/1crn.cif'),
  'https://www.ebi.ac.uk/pdbe/coordinates/files/1cbs.ccp4': read('data/examples/volume-blob.ccp4'),
  'https://raw.githubusercontent.com/molstar/molstar/master/examples/mvs/1cbs.mvsj': read('examples/mvs/1cbs.mvsj'),
  'https://www.ebi.ac.uk/pdbe/entry-files/1cbs.bcif': read('data/examples/1cbs_full.bcif'),
};
type Result = { ok: boolean; message?: string; hint?: string; changed?: boolean };

const Silent = { subscribe: () => ({ unsubscribe() {} }) };
const made: { plugin: StructPlugin; standIn: ReturnType<typeof standInCanvasHost> }[] = [];
/** Two copies of one entry in one document, read once. */
const Copies = 'two copies in one document';
const copies = () => {
  const part = {
    kind: 'component',
    params: { selector: 'polymer' },
    children: [{ kind: 'representation', params: { type: 'cartoon' } }],
  };
  const structure = { kind: 'structure', params: { type: 'model' }, children: [part] };
  const parse = { kind: 'parse', params: { format: 'bcif' }, children: [structure, structure] };
  const root = {
    kind: 'root',
    children: [{ kind: 'download', params: { url: `${Url}/1cbs.bcif` }, children: [parse] }],
  };
  return { data: JSON.stringify({ root, metadata: { version: '1', timestamp: '2026-01-01' } }) };
};
async function plugin(ids: readonly string[]) {
  const spec = DefaultStructPluginSpec();
  const hosts = ['files.example.org', 'www.ebi.ac.uk', 'files.rcsb.org', 'raw.githubusercontent.com'];
  const p = await createStructPlugin(
    {
      ...spec,
      config: {
        ...spec.config,
        security: { host: 'test', test: testSecurityDefaults({ hosts }) },
        data: {
          ...spec.config?.data,
          entries: { pdb: { format: 'mmcif', binary: true, url: `${Url}/{id_lower}.bcif`, label: 'PDB' } },
        } as never,
      },
    },
    { assets: () => ({ manager: new MemoryAssets(Files) }) },
  );
  const standIn = standInCanvasHost();
  // (what a handle or a pick listens to: nothing comes)
  const own = (standIn.canvas3d as { input?: object }).input ?? {};
  const input = new Proxy(own, { get: (t, k) => Reflect.get(t, k) ?? Silent });
  Object.assign(standIn.canvas3d, {
    input,
    asyncIdentify: () => undefined,
  });
  await p.attachCanvas(standIn.host);
  made.push({ plugin: p, standIn });
  for (const id of ids) {
    const load =
      id === Copies
        ? p.commands.run('data.load-mvs', copies() as never)
        : p.commands.run('data.load-entry', { ids: id });
    const r = (await load) as Result;
    expect(r.ok, r.message).toBe(true);
  }
  return p;
}
beforeAll(() => {
  const context = {
    measureText: () => ({ width: 8 }),
    clearRect() {},
    fillText() {},
    getImageData: (_x: number, _y: number, w: number, h: number) => ({ data: new Uint8ClampedArray(w * h * 4) }),
  };
  setCanvasModule({ createCanvas: () => ({ getContext: () => context }) } as never);
});
afterAll(async () => {
  for (const m of made) await m.plugin.dispose();
  setCanvasModule(undefined as never);
  clearFontAtlasCache();
});

async function runLine(p: StructPlugin, line: string): Promise<Result> {
  const { standIn } = made.find((m) => m.plugin === p)!;
  const canvas = standIn.canvas3d as { graphics?: unknown };
  const { graphics } = canvas;
  if (line.includes("'export.image'")) withImagePass(standIn, fakeImagePass());
  try {
    // biome-ignore lint/nursery/noImpliedEval: a line of the text, run as it is written
    return await (new Function('plugin', `return (async () => ${line})()`)(p) as Promise<Result>);
  } catch (e) {
    return { ok: false, message: `THREW ${e}` };
  } finally {
    canvas.graphics = graphics;
  }
}
const steps = (p: StructPlugin) => p.models.history.steps.value.length;

// (the quick part: the wishes of `examples.test.ts`, whose lines are run too)
describe('every line, as it is printed', () => {
  for (const ids of [[], ['1cbs']])
    it(`what is first gets there, a line after another: with ${ids[0] ?? 'nothing loaded'}`, {
      tags: ['medium'],
      timeout: 120_000,
    }, async () => {
      vi.spyOn(console, 'warn').mockImplementation(() => {});
      let p = await plugin(ids);
      const all = p.commands.catalogue().map((c) => c.id);
      const wrong: string[] = [];
      for (const id of all.filter((c) => !isOneOf(c, new Set(all)))) {
        const start = steps(p);
        let said = '';
        for (let n = 0; n < 6; n++) {
          const text = await p.describe({ can: id });
          const line = /^ {2}First: [^:]*(?:: [^:]*)*?: (await .*)$/m.exec(text)?.[1];
          if (!line) break;
          if (line === said || n === 5) {
            wrong.push(`${id}: ${line}, again`);
            break;
          }
          said = line;
          const r = await runLine(p, line);
          if (!r.ok) {
            // (a server that no test has)
            if (!r.message?.includes('Not served')) wrong.push(`${id}: ${line}: ${r.message}`);
            break;
          }
        }
        for (let i = 0; i < 12 && steps(p) > start; i++) await p.commands.run('history.undo', {});
        if (steps(p) !== start || p.models.presets?.saved.value.length || p.models.selection?.named.value.length)
          p = await plugin(ids);
      }
      expect(wrong).toEqual([]);
    });
  // (what asks a server that no test has; one representation asks for a GPU)
  const Asks = 'volume.set-streaming';
  for (const ids of [[], ['2ocj'], ['2ocj', '1cbs'], [Copies]])
    it(`with ${ids.length ? ids.join(' and ') : 'nothing loaded'}`, {
      tags: ['medium'],
      timeout: 120_000,
    }, async () => {
      vi.spyOn(console, 'warn').mockImplementation(() => {});
      let p = await plugin(ids);
      const structures = () => p.models.scene.roots.value.filter((n) => n.kind === 'structure').length;
      const loaded = structures();
      expect(loaded).toBe(ids[0] === Copies ? 2 : ids.length);
      const all = p.commands.catalogue().map((c) => c.id);
      const commands = all.filter((c) => !isOneOf(c, new Set(all)));
      const names = [...representationsOf(p), ...colorThemesOf(p)];
      const wrong: string[] = [];
      for (const id of [...commands, ...names]) {
        const text = await p.describe({ can: id });
        // (a representation and a theme of one name, each its line)
        const lines = [...text.matchAll(/^ {2}Run: (.*)$/gm)].map((m) => m[1]);
        const first = /^ {2}(?:First|Given to [^:]*): (.*)$/m.exec(text)?.[1];
        const not = /^ {2}Not now: (.*)$/m.exec(text)?.[1];
        if (!lines.length && !first) wrong.push(`${id}: neither a line nor what is first`);
        for (const line of lines) {
          const before = steps(p);
          const r = await runLine(p, line);
          const isTold = !!not && !!r.message?.startsWith(not.slice(0, 40));
          if (
            !r.ok &&
            !isTold &&
            !(id === Asks && r.message?.includes('Not served')) &&
            !r.message?.includes('requires the GPU')
          )
            wrong.push(`${line}: ${r.message}`);
          for (let i = 0; i < 4 && steps(p) > before; i++) await p.commands.run('history.undo', {});
        }
        // what takes the scene away, or adds to it past the history: the scene again
        if (structures() !== loaded) p = await plugin(ids);
      }
      expect(wrong).toEqual([]);
    });
});
