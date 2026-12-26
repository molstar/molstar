/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { deflateSync } from 'node:zlib';
import { encodeMsgPack } from '@molstar/io/common/msgpack/encode';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { afterEach, describe, expect, it } from 'vitest';
import { G3d } from '../struct-plugin.js';
import { G3dLabel } from '../struct/plugin.js';

// G3D's Struct* part (the package's `_spec`): the format listed lazy before the part loads, a `.g3d` file opened through
// the files dispatcher loading it and read as v5 reads it (a component per haplotype), the hover line v5's position.
// The file is made here: a 64 kB msgpack header, then one resolution's block deflated (the format's own layout).

/** A G3D file of two haplotypes, chromosome 1 of `n` beads each (Dip-C's names), at one resolution. */
function g3dFile(n = 6, resolution = 200000): Uint8Array {
  const chain = (dx: number) => ({
    start: Array.from({ length: n }, (_, i) => i * resolution),
    x: Array.from({ length: n }, (_, i) => i + dx),
    y: Array.from({ length: n }, (_, i) => (i % 2) * 0.5),
    z: Array.from({ length: n }, () => dx),
  });
  const block = deflateSync(encodeMsgPack({ paternal: { '1(pat)': chain(0) }, maternal: { '1(mat)': chain(3) } }));
  const HEADER = 64000;
  const header = encodeMsgPack({
    magic: 'G3D',
    version: 5,
    genome: 'hg38',
    name: 'test-genome',
    offsets: { [resolution]: { offset: HEADER, size: block.length } },
    resolutions: [resolution],
  });
  const out = new Uint8Array(HEADER + block.length);
  out.set(header, 0);
  out.set(block, HEADER);
  return out;
}

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

const state = (p: StructPlugin) => p.extensions.list.value.find((e) => e.id === 'g3d')?.state;

describe('G3D (Struct*)', () => {
  it('lists the format lazy before the part loads: no engine code at the start', async () => {
    plugin = await testStructPlugin({ extensions: [G3d] });
    const f = plugin.models.formats.value.find((x) => x.id === 'g3d');
    expect(f).toMatchObject({ label: 'G3D', extensions: ['g3d'], binary: true, owner: 'g3d', state: 'lazy' });
    expect(state(plugin)).toBe('stub');
  });

  it('a .g3d file opened loads the part and reads as v5: a structure, a component per haplotype', async () => {
    plugin = await testStructPlugin({ features: DefaultStructPluginSpec().features, replace: true, extensions: [G3d] });
    const r = await plugin.api.data.loadFiles({ files: [{ name: 'genome.g3d', bytes: g3dFile() }] });
    expect(r.ok, r.ok ? '' : r.message).toBe(true);
    await plugin.settle();
    expect(state(plugin)).toBe('loaded');
    expect(plugin.models.formats.value.find((x) => x.id === 'g3d')?.state).toBe('loaded');
    const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure');
    expect(structure).toBeDefined();
    const data = plugin.models.scene.structureData(structure!.id)!;
    // two haplotypes of six beads
    expect(data.elementCount).toBe(12);
    const scene = plugin.models.scene;
    const labels = [...scene.children(structure!.id).value, ...scene.children(structure!.id, 'components').value].map(
      (n) => n.label,
    );
    expect(labels).toEqual(expect.arrayContaining(['Paternal', 'Maternal']));
    // the hover line: v5's genomic position
    const loci = { kind: 'element-loci', structure: data, elements: [{ unit: data.units[0], indices: [2] }] };
    const line = G3dLabel.line({} as never, { loci: () => loci as never } as never);
    expect(line?.text).toMatch(/Start:<\/b> 400000 .*resolution 200000/);
  });

  it('a session holding a .g3d opens in a fresh plugin: its kinds load the part first', async () => {
    const make = () =>
      testStructPlugin({ features: DefaultStructPluginSpec().features, replace: true, extensions: [G3d] });
    plugin = await make();
    await plugin.api.data.loadFiles({ files: [{ name: 'genome.g3d', bytes: g3dFile() }] });
    const saved = await plugin.api.session.save({ form: 'archive' });
    if (!saved.ok) throw new Error(saved.message);
    await plugin.dispose();
    plugin = await make();
    const opened = await plugin.api.session.open({ file: { name: 'g3d.molsx', bytes: saved.value.bytes } });
    expect(opened).toMatchObject({ ok: true, value: { placeholders: 0, issues: [] } });
    await plugin.settle();
    expect(state(plugin)).toBe('loaded');
    const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure');
    expect(plugin.models.scene.structureData(structure!.id)!.elementCount).toBe(12);
  });
});
