/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { describe, expect, it } from 'vitest';
import { getSignatureKey, type ObjectSignature } from '@molstar/graphics/gl/precompile';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { getTreePrecompileList } from '@molstar/engine/state/precompile';
import { OverpaintStructureRepresentation3DFromScript } from '@molstar/engine/state/transforms/structure/effects/overpaint';
import { TransparencyStructureRepresentation3DFromScript } from '@molstar/engine/state/transforms/structure/effects/transparency';
import { createWebGPUPlugin } from './webgpu-plugin.js';
// contexts of their own (`own`): two at once compared (what one compiles, the other does not)
import { WebGPU } from './webgpu-module.js';

const readExample = (name: string) =>
  readFileSync(new URL(`../../../../../data/examples/${name}`, import.meta.url), 'utf8');

/** The ways `r` drew (opaque, transparent, emissive) that its derived signature `d` doesn't allow */
function getMissingFlags(r: ObjectSignature, d: ObjectSignature) {
  return (['opaque', 'transparent', 'emissive'] as const).filter((f) => r[f] && !d[f]);
}

/** The defines (and other fields) in which `r` differs from the closest of `derived`, to name what a derivation misses */
function describeMiss(r: ObjectSignature, derived: readonly ObjectSignature[]) {
  let best: string[] | undefined;
  for (const d of derived) {
    if (d.type !== r.type) continue;
    const diff = Object.keys({ ...r.defines, ...d.defines })
      .filter((k) => r.defines[k] !== d.defines[k])
      .map((k) => `${k}: ${r.defines[k]} (derived ${d.defines[k]})`);
    if (r.doubleSided !== d.doubleSided) diff.push(`doubleSided: ${r.doubleSided}`);
    if (r.merged !== d.merged) diff.push(`merged: ${r.merged}`);
    if (r.linearTextures.join() !== d.linearTextures.join()) diff.push(`linear: ${r.linearTextures}`);
    if (!best || diff.length < best.length) best = diff;
  }
  return `${r.type}${r.merged ? ' merged' : ''}: ${best ? best.join('; ') : 'no derived signature of the kind'}`;
}

const Pdb = `ATOM      1  N   ALA A   1      -1.458   0.000   0.000  1.00  0.00           N
ATOM      2  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C
ATOM      3  C   ALA A   1       0.551   1.420   0.000  1.00  0.00           C
ATOM      4  O   ALA A   1      -0.200   2.390   0.000  1.00  0.00           O
ATOM      5  CB  ALA A   1       0.540  -0.760  -1.210  1.00  0.00           C
ATOM      6  N   GLY A   2       1.870   1.550   0.000  1.00  0.00           N
ATOM      7  CA  GLY A   2       2.520   2.860   0.000  1.00  0.00           C
ATOM      8  C   GLY A   2       4.030   2.720   0.000  1.00  0.00           C
ATOM      9  O   GLY A   2       4.570   1.610   0.000  1.00  0.00           O
END
`;

const createPlugin = async () => {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 32, height: 32 }, { own: true });
  await plugin.init();
  return plugin;
};

/** Every structure representation type, with props, themes and layers, on a protein with a ligand and on DNA */
async function addScene(plugin: HeadlessPluginContext) {
  const { representation } = plugin.builders.structure;
  const loadStructure = async (name: string) => {
    const data = await plugin.builders.data.rawData({ data: readExample(name), label: name });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
    const model = await plugin.builders.structure.createModel(trajectory);
    return plugin.builders.structure.createStructure(model);
  };

  // every type with its defaults (text needs a canvas module, not available here)
  const protein = await loadStructure('1cbs_updated.cif');
  for (const [type] of plugin.representation.structure.registry.types) {
    if (type === 'label') continue;
    await representation.addRepresentation(protein, { type: type as any });
  }
  // props and layers
  await representation.addRepresentation(protein, { type: 'ball-and-stick', typeParams: { alpha: 0.5 } });
  await representation.addRepresentation(protein, {
    type: 'molecular-surface',
    typeParams: { doubleSided: true, transparentBackfaces: 'on', quality: 'low' },
    color: 'secondary-structure',
  });
  await representation.addRepresentation(protein, {
    type: 'gaussian-surface',
    typeParams: { xrayShaded: true },
    color: 'uniform',
  });
  await representation.addRepresentation(protein, { type: 'cartoon', color: 'sequence-id' });
  // a merged surface's smoothed colors and layer: drawn per vertex (not the per-group visuals' grids)
  const smoothed = await representation.addRepresentation(protein, {
    type: 'molecular-surface',
    typeParams: { smoothColors: { name: 'on', params: { resolutionFactor: 2, sampleStride: 3 } } } as any,
    color: 'chain-id',
  });
  await plugin.build().to(smoothed).apply(TransparencyStructureRepresentation3DFromScript).commit();
  const spacefill = await representation.addRepresentation(protein, { type: 'spacefill', color: 'chain-id' });
  await plugin
    .build()
    .to(spacefill)
    .apply(OverpaintStructureRepresentation3DFromScript)
    .to(spacefill)
    .apply(TransparencyStructureRepresentation3DFromScript)
    .commit();

  // nucleic acids
  const dna = await loadStructure('1bna_confal_pyramids.cif');
  for (const type of ['cartoon', 'ball-and-stick', 'line'] as const) {
    await representation.addRepresentation(dna, { type });
  }

  // merged (a units representation's always); one chain in 40 copies, culled on the GPU
  const loadPdb = async (pdb: string, assembly: boolean) => {
    const data = await plugin.builders.data.rawData({ data: pdb, label: 'pdb' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
    const model = await plugin.builders.structure.createModel(trajectory);
    return plugin.builders.structure.createStructure(
      model,
      assembly ? { name: 'assembly', params: { id: '1' } } : undefined,
    );
  };
  const chains = await loadPdb(chainsPdb(32, 0), false);
  await representation.addRepresentation(chains, { type: 'spacefill' });
  await representation.addRepresentation(chains, { type: 'ball-and-stick' });
  const copies = await loadPdb(copiesPdb(40), true);
  await representation.addRepresentation(copies, { type: 'spacefill', typeParams: { gpuCulling: true } });
  plugin.canvas3d!.commit(true);
}

const f = (v: number) => v.toFixed(3).padStart(8);
/** `count` chains of four alanines' CA atoms, from `copies` assembly operators (none: 0) */
function chainsPdb(count: number, copies: number) {
  const ids = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz';
  const atoms: string[] = [];
  for (let c = 0; c < count; ++c) {
    for (let i = 0; i < 4; ++i) {
      const serial = String(c * 4 + i + 1).padStart(5);
      atoms.push(
        `ATOM  ${serial}  CA  ALA ${ids[c]}${String(i + 1).padStart(4)}    ${f(i * 3.8)}${f(c * 8)}${f(0)}  1.00  0.00           C`,
      );
    }
  }
  const biomt: string[] = [];
  if (copies) {
    biomt.push('REMARK 350 BIOMOLECULE: 1', 'REMARK 350 APPLY THE FOLLOWING TO CHAINS: A');
    for (let k = 0; k < copies; ++k) {
      const n = String(k + 1).padStart(4);
      biomt.push(`REMARK 350   BIOMT1 ${n}  1.000000  0.000000  0.000000 ${f((k % 8) * 20)}`);
      biomt.push(`REMARK 350   BIOMT2 ${n}  0.000000  1.000000  0.000000 ${f(Math.floor(k / 8) * 20)}`);
      biomt.push(`REMARK 350   BIOMT3 ${n}  0.000000  0.000000  1.000000 ${f(0)}`);
    }
  }
  return `${[...biomt, ...atoms].join('\n')}\nEND\n`;
}
const copiesPdb = (copies: number) => chainsPdb(1, copies);

/** The recorded signatures the derived list misses (by key or by the ways they drew) */
function getMisses(recorded: readonly ObjectSignature[], derived: readonly ObjectSignature[]) {
  const byKey = new Map(derived.map((d) => [getSignatureKey(d), d]));
  const missing = recorded.filter((r) => !byKey.has(getSignatureKey(r))).map((r) => describeMiss(r, derived));
  const flags = recorded
    .map((r) => [r.type, getMissingFlags(r, byKey.get(getSignatureKey(r)) ?? r)] as const)
    .filter(([, f]) => f.length);
  return { byKey, missing, flags };
}

// Quick: one transparent ball-and-stick on two residues, in one context; medium: every representation type on a protein,
// DNA and copies, in two contexts compiling their pipelines
describe.skipIf(!WebGPU.module)('precompile lists from params on WebGPU', () => {
  it('cover what a representation draws: ball-and-stick, transparent', async () => {
    const plugin = await createPlugin();
    try {
      const canvas = plugin.canvas3d!;
      // the lists under test only
      canvas.prepareObjects = () => {};
      canvas.resetPrecompileList();
      const data = await plugin.builders.data.rawData({ data: Pdb, label: 'test' });
      const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
      const model = await plugin.builders.structure.createModel(trajectory);
      const structure = await plugin.builders.structure.createStructure(model);
      await plugin.builders.structure.representation.addRepresentation(structure, {
        type: 'ball-and-stick',
        typeParams: { alpha: 0.5 },
      });
      canvas.commit(true);

      const recorded = canvas.getPrecompileList().objects;
      const derived = getTreePrecompileList(plugin, plugin.state.data.tree).objects;
      // spheres and cylinders
      expect(new Set(recorded.map((r) => r.type))).toEqual(new Set(['spheres', 'cylinders']));
      const { missing, flags } = getMisses(recorded, derived);
      expect(missing).toEqual([]);
      expect(flags).toEqual([]);
    } finally {
      plugin.dispose();
    }
  }, 60_000);

  it(
    'cover what the representations draw, and prepare it before the objects exist',
    { tags: ['medium'] },
    async () => {
      const a = await createPlugin();
      const b = await createPlugin();
      try {
        const canvas = a.canvas3d!;
        canvas.resetPrecompileList();
        await addScene(a);

        const recorded = canvas.getPrecompileList().objects;
        const derived = getTreePrecompileList(a, a.state.data.tree).objects;
        const { byKey, missing, flags } = getMisses(recorded, derived);
        expect(recorded.length, `recorded ${recorded.length}, derived ${derived.length}`).toBeGreaterThan(10);
        expect(missing).toEqual([]);
        expect(flags).toEqual([]);
        // merged objects, one of them culled on the GPU: derived as well, the GPU culling's kernels prepared with them
        expect(recorded.some((r) => r.merged)).toBe(true);
        const gpuCulled = recorded.filter((r) => r.gpuCulled);
        expect(gpuCulled.length).toBeGreaterThan(0);
        expect(gpuCulled.filter((r) => !byKey.get(getSignatureKey(r))?.gpuCulled).map((r) => r.type)).toEqual([]);
        // the over-approximation stays small: a few derived per recorded signature
        expect(derived.length, `recorded ${recorded.length}, derived ${derived.length}`).toBeLessThan(
          recorded.length * 4,
        );

        // in a new context, the derived list prepared first: the same scene, its frames and first interaction compile no
        // render pipeline more. Not the builds' own preparing (`prepareObjects`): they pass through states the scene
        // does not end in, which a list derived from it does not hold (the smoothed surface before its transparency,
        // a commit of its own)
        b.canvas3d!.prepareObjects = () => {};
        const pending = b.canvas3d!.graphics.resources.pending;
        await b.canvas3d!.prepare({ interaction: true });
        await b.canvas3d!.precompile({ objects: derived });
        const before = pending.trackedCount;
        await addScene(b);
        await b.canvas3d!.prepare({ interaction: true });
        await pending.whenReady();
        // render pipelines only: the GPU surfaces' compute kernels and readbacks are their own (prepared as they compute)
        expect(pending.trackedSince(before).filter((label) => label.startsWith('pipeline '))).toEqual([]);
      } finally {
        a.dispose();
        b.dispose();
      }
    },
    120_000,
  );
});
