/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructExtension, StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { recordingAssets, testStructPlugin } from '@molstar/struct-plugin/testing';
import { afterEach, describe, expect, it } from 'vitest';
import { AssemblySymmetry, type AssemblySymmetryModel } from '../struct-plugin.js';
import { AssemblySymmetryConfig } from '../transforms.js';
import { HemoglobinSymmetry, hemoglobinCif, RcsbGraphQl, rcsbAnswer } from './struct-fixtures.js';

// v5's assembly symmetry options in Struct* (the package's `_spec`, v5's options): each kept one reached through the
// Struct* part, on a recording port (never the network). The select, Off and "No symmetries" are the plugin and viewer
// tests' (`struct-plugin.test.ts`, `struct-viewer.test.tsx`).

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

async function setup(
  serve: (url: string) => string | undefined,
  extensions: StructExtension[] = [],
  cif = hemoglobinCif(),
) {
  const assets = recordingAssets(serve);
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [AssemblySymmetry, ...extensions],
    assets,
    config: { security: { host: 'app' } },
  });
  const r = await plugin.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
  const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
  return { p: plugin, structure, assets };
}

const run = (p: StructPlugin, id: string, args: object) =>
  p.commands.run(id as never, args as never, { origin: 'person' } as never) as Promise<{
    ok: boolean;
    message?: string;
    value?: unknown;
  }>;
const rcsb = (url: string) => (url === RcsbGraphQl ? rcsbAnswer(HemoglobinSymmetry) : undefined);

describe("v5's assembly symmetry options in Struct*", () => {
  it("the service (v5's serverType, serverUrl): the engine's config items, set by a host; the row names PDBe; either form of the id", async () => {
    const url = 'https://pdbe.test/symmetry';
    const host: StructExtension = {
      id: 'host-config',
      title: 'A host setting the service',
      engineHook({ registrar }) {
        registrar.config(AssemblySymmetryConfig.DefaultServerType, 'pdbe');
        registrar.config(AssemblySymmetryConfig.DefaultServerUrl, url);
      },
    };
    const pdbe = JSON.stringify({
      '4hhb': [
        {
          oligomeric_state: 'Hetero 4-mer',
          stoichiometry: 'A2B2',
          symbol: 'C2',
          type: 'Cyclic',
          rotation_axes: [{ order: 2, start: [0, 0, -25], end: [0, 0, 25] }],
        },
      ],
    });
    const extended = hemoglobinCif().replace(/4HHB/g, 'pdb_00004hhb');
    const long = await setup((u) => (u.startsWith(url) ? pdbe : undefined), [host], extended);
    const l = await run(long.p, 'assembly-symmetry.fetch', { structure: long.structure });
    expect(long.assets.reads).toEqual([`${url}/4hhb?assembly_id=1`]);
    expect(l.value).toHaveLength(1);
    await long.p.dispose();

    const { p, structure, assets } = await setup((u) => (u.startsWith(url) ? pdbe : undefined), [host]);
    await p.extensions.load('assembly-symmetry');
    const model = (p.models.ext['assembly-symmetry'] as { symmetry: AssemblySymmetryModel }).symmetry;
    expect(model.row(structure).value.service).toBe('PDBe');
    const r = await run(p, 'assembly-symmetry.fetch', { structure });
    expect(r.ok).toBe(true);
    expect(assets.reads).toEqual([`${url}/4hhb?assembly_id=1`]);
    expect((r.value as { label: string }[]).map((x) => x.label)).toEqual(['C2 · global · A2B2']);
  });

  it("the property's own params (v5's custom properties: serverType, serverUrl, symmetryIndex) in the structure's list", async () => {
    const { p, structure } = await setup(rcsb);
    expect((await run(p, 'assembly-symmetry.show', { structure })).ok).toBe(true);
    const r = await run(p, 'structure.list-properties', { structure });
    const row = (r.value as { id: string; state: string; params: object }[]).find(
      (x) => x.id === 'molstar_struct_symmetry',
    )!;
    expect(row.state).toBe('ready');
    expect(Object.keys(row.params)).toEqual(['serverType', 'serverUrl', 'symmetryIndex']);
  });

  it("the axes' params (v5's representation: visuals, scale, axes and cage colors) on the axes' node", async () => {
    const { p, structure } = await setup(rcsb);
    expect((await run(p, 'assembly-symmetry.show', { structure })).ok).toBe(true);
    await p.settle();
    // under the structure's Other group (its scene kind), edited by `set-axes`
    const axes = p.models.scene.children(structure, 'other').value.find((n) => n.label === 'Global Symmetry')!;
    expect(axes).toMatchObject({ kind: 'ext:assembly-symmetry-axes', update: 'assembly-symmetry.set-axes' });
    const r = await run(p, 'scene.read-node', { node: axes.id });
    const params = (r.value as { params: Record<string, unknown> }).params;
    expect(params).toMatchObject({ visuals: ['axes', 'cage'], scale: 2, axesColor: { name: 'byOrder' } });
    expect(params).toHaveProperty('cageColor');
  });

  it("the cluster theme (v5's `assembly-symmetry-cluster`, its palette) in Color by, once loaded", async () => {
    const { p, structure } = await setup(rcsb);
    expect((await run(p, 'assembly-symmetry.show', { structure })).ok).toBe(true);
    const r = await run(p, 'representation.color-by', {
      target: { structures: [structure], select: { all: true } },
      theme: 'assembly-symmetry-cluster',
    });
    expect(r).toMatchObject({ ok: true });
    await p.settle();
    const model = (p.models.ext['assembly-symmetry'] as { symmetry: AssemblySymmetryModel }).symmetry;
    expect(model.row(structure).value.colorByCluster).toBe(true);
  });
});
