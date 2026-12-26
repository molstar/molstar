/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructExtension, StructPlugin, AssetManagerProvider } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { recordingAssets, testStructPlugin } from '@molstar/struct-plugin/testing';
import { until } from '@molstar/test-harness/wait';
import { afterEach, describe, expect, it } from 'vitest';
import { Engines } from '../struct/engine.js';
import { AssemblySymmetry, type AssemblySymmetryModel } from '../struct-plugin.js';
import { gatedAssets, HemoglobinSymmetry, hemoglobinCif, RcsbGraphQl, rcsbAnswer } from './struct-fixtures.js';

// The fetch's edges (the package's `_spec`, Plugin part): one query however many ask, a result for a structure removed
// or replaced meanwhile dropped, no status kept for a structure gone, nothing read outside a command's scoped assets
// (no auto-attach), the origins that may not send the query refused, the colors kept for representations gone pruned.

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

/** The engine, for the tests only: the structure's custom-properties node. */
let engine: {
  state: { data: { cells: Map<string, { transform: { transformer: { id: string }; params: unknown } }> } };
};
const Probe: StructExtension = {
  id: 'test-engine-probe',
  title: 'The engine, for the test',
  engineHook(ctx) {
    engine = ctx.engine as never;
  },
};

async function setup(assets: AssetManagerProvider) {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [AssemblySymmetry, Probe],
    assets,
    config: { security: { host: 'app' } },
  });
  const r = await plugin.api.data.loadData({ data: hemoglobinCif(), format: 'mmcif' }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
  await plugin.extensions.load('assembly-symmetry');
  const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
  return { p: plugin, structure };
}

const run = (p: StructPlugin, id: string, args: object, origin = 'person') =>
  p.commands.run(id as never, args as never, { origin } as never) as Promise<{
    ok: boolean;
    message?: string;
    detail?: { code?: string };
  }>;
const model = (p: StructPlugin) =>
  (
    p.models.ext['assembly-symmetry'] as unknown as {
      symmetry: AssemblySymmetryModel & { status: { value: Map<string, unknown> } };
    }
  ).symmetry;

describe('assembly symmetry: the fetch', () => {
  it('a double Fetch (or a Retry while one runs) sends one query; both get its answer', async () => {
    const assets = gatedAssets(HemoglobinSymmetry);
    const { p, structure } = await setup(assets);
    const a = run(p, 'assembly-symmetry.fetch', { structure });
    const b = run(p, 'assembly-symmetry.fetch', { structure });
    await assets.reached();
    expect(model(p).row(structure).value.fetching).toBe(true);
    // one fetch in flight, the second ask joined to it
    expect(model(p).status.value.get(structure)).toMatchObject({ fetching: 1 });
    assets.release();
    expect((await a).ok).toBe(true);
    expect((await b).ok).toBe(true);
    expect(assets.reads.filter((u) => u === RcsbGraphQl)).toHaveLength(1);
    expect(model(p).row(structure).value).toMatchObject({ fetching: false });
  });

  it('Cancel ends the read at once: each asker leaves alone, the last ends the query, no failure is shown', async () => {
    const assets = gatedAssets(HemoglobinSymmetry);
    const { p, structure } = await setup(assets);
    const ask = (signal: AbortSignal) =>
      p.commands.run('assembly-symmetry.fetch' as never, { structure } as never, { origin: 'person', signal } as never);
    const [one, two] = [new AbortController(), new AbortController()];
    const [a, b] = [ask(one.signal), ask(two.signal)];
    await assets.reached();
    one.abort();
    expect(await a).toMatchObject({ ok: false, code: 'aborted' });
    expect(model(p).row(structure).value.fetching).toBe(true);
    // the gate stays shut: only the read's own end lets the second go
    two.abort();
    expect(await b).toMatchObject({ ok: false, code: 'aborted' });
    await until(() => expect(model(p).row(structure).value.fetching).toBe(false));
    expect(model(p).row(structure).value.error).toBeUndefined();
    // asked again, it is read again
    assets.release();
    expect((await run(p, 'assembly-symmetry.fetch', { structure })).ok).toBe(true);
  });

  it('a result landing after its structure was removed is dropped, and leaves no status for it', async () => {
    const assets = gatedAssets(HemoglobinSymmetry);
    const { p, structure } = await setup(assets);
    const a = run(p, 'assembly-symmetry.fetch', { structure });
    await assets.reached();
    // the removal lands while the query waits (the plugin's settle would wait for the query: not awaited)
    expect((await run(p, 'structure.remove', { structure })).ok).toBe(true);
    expect(engine.state.data.cells.has(structure)).toBe(false);
    assets.release();
    expect(await a).toMatchObject({ ok: false, detail: { code: 'struct.scene.not-found' } });
    expect(model(p).status.value.has(structure)).toBe(false);
  });

  it('a result landing after its structure was replaced (another assembly) is dropped: nothing chosen on it', async () => {
    const assets = gatedAssets(HemoglobinSymmetry);
    const { p, structure } = await setup(assets);
    const a = run(p, 'assembly-symmetry.fetch', { structure });
    await assets.reached();
    expect((await run(p, 'structure.set-assembly', { structure, assembly: 'model' })).ok).toBe(true);
    assets.release();
    await p.settle();
    expect(await a).toMatchObject({ ok: false, detail: { code: 'struct.scene.not-found' } });
    expect(model(p).row(structure).value).toMatchObject({ fetching: false, shown: false });
    expect(model(p).row(structure).value.chosen).toBeUndefined();
  });

  it('nothing reads outside the scoped assets: the property is never auto-attached; undo and redo read nothing', async () => {
    const assets = recordingAssets((url) => (url === RcsbGraphQl ? rcsbAnswer(HemoglobinSymmetry) : undefined));
    const { p, structure } = await setup(assets);
    expect((await run(p, 'assembly-symmetry.show', { structure })).ok).toBe(true);
    await p.settle();
    const props = [...engine.state.data.cells.values()].find(
      (c) => c.transform.transformer.id === 'ms-plugin.custom-structure-properties',
    )!;
    expect((props.transform.params as { autoAttach: string[] }).autoAttach).not.toContain('molstar_struct_symmetry');
    for (const step of ['history.undo', 'history.redo', 'history.undo', 'history.redo']) {
      expect((await p.commands.run(step as never, {} as never)).ok).toBe(true);
      await p.settle();
    }
    expect(model(p).row(structure).value).toMatchObject({ shown: true, chosen: 1 });
    expect(assets.reads).toEqual([RcsbGraphQl]);
  });

  it('a file or a link may not send the query (refused, nothing read); a person may', async () => {
    const assets = recordingAssets((url) => (url === RcsbGraphQl ? rcsbAnswer(HemoglobinSymmetry) : undefined));
    const { p, structure } = await setup(assets);
    for (const origin of ['file', 'link'])
      expect((await run(p, 'assembly-symmetry.fetch', { structure }, origin)).ok).toBe(false);
    expect(assets.reads).toEqual([]);
    expect((await run(p, 'assembly-symmetry.fetch', { structure })).ok).toBe(true);
    expect(assets.reads).toEqual([RcsbGraphQl]);
  });

  it("the colors kept for Color by cluster's off are forgotten with their representations", async () => {
    const assets = recordingAssets((url) => (url === RcsbGraphQl ? rcsbAnswer(HemoglobinSymmetry) : undefined));
    const { p, structure } = await setup(assets);
    expect((await run(p, 'assembly-symmetry.set', { structure, colorByCluster: true })).ok).toBe(true);
    const colors = Engines.get(p.models)!.colors;
    expect(colors.size).toBeGreaterThan(0);
    expect((await run(p, 'structure.remove', { structure })).ok).toBe(true);
    await p.settle();
    expect(colors.size).toBe(0);
  });
});
