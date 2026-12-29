/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { EveryLoci } from '@molstar/model/model/loci';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { ParticlesRegistry } from '@molstar/engine/particles-registry';
import { CylinderStride } from '@molstar/graphics/geo/geometry/cylinders/cylinders';
import { AutoItemClass } from '@molstar/graphics/gl/compute/cell-cull';
import { PagedShareCounts } from '@molstar/graphics/gl/renderable/merged-paged-culler';
import { MergedCullerCounts } from '@molstar/graphics/gl/renderable/merged-culler';
import { MmcifParticlesProvider } from '@molstar/engine/state/formats/particles/mmcif-assembly';
import { ParticlePackProvider } from '@molstar/engine/state/formats/particles/pack';
import { ParticlesRepresentation3D } from '@molstar/engine/state/transforms/particles/representation';
import { writeParticlePack } from '@molstar/model/formats/particles/pack';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Size = 128;

type SpheresRecord = { lodLevels: { ref: { value: { bare?: boolean | 'whole' } } } };

/**
 * a carbon and an oxygen 1.4 Å apart in x about the origin, two nitrogens and a sulfur in x below them, two carbons
 * 3.8 Å apart (one a residue, no bond) in x above: a particle and a target each
 */
const Cif = `data_bond
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.pdbx_PDB_model_num
HETATM 1 C C LIG A 1 1 -0.7 0 0 1
HETATM 2 O O LIG A 1 1 0.7 0 0 1
HETATM 3 N N1 TRI B 2 1 -1.4 -2.2 0 1
HETATM 4 N N2 TRI B 2 1 0 -2.2 0 1
HETATM 5 S S TRI B 2 1 1.6 -2.2 0 1
ATOM 6 C CA ALA C 3 1 -1.9 5 0 1
ATOM 7 C CA ALA C 3 2 1.9 5 0 1

loop_
_pdbx_struct_assembly_gen.assembly_id
_pdbx_struct_assembly_gen.oper_expression
_pdbx_struct_assembly_gen.asym_id_list
1 (1) A,B,C

loop_
_pdbx_struct_oper_list.id
_pdbx_struct_oper_list.type
_pdbx_struct_oper_list.matrix[1][1]
_pdbx_struct_oper_list.matrix[1][2]
_pdbx_struct_oper_list.matrix[1][3]
_pdbx_struct_oper_list.vector[1]
_pdbx_struct_oper_list.matrix[2][1]
_pdbx_struct_oper_list.matrix[2][2]
_pdbx_struct_oper_list.matrix[2][3]
_pdbx_struct_oper_list.vector[2]
_pdbx_struct_oper_list.matrix[3][1]
_pdbx_struct_oper_list.matrix[3][2]
_pdbx_struct_oper_list.matrix[3][3]
_pdbx_struct_oper_list.vector[3]
1 'identity operation' 1 0 0 0 0 1 0 0 0 0 1 0
`;

/** The Å a pixel covers at `distance` (a field of view of 45°) */
const pixel = (distance: number) => (2 * distance * Math.tan(Math.PI / 8)) / Size;

/** off the page store and on it, each also by class (`AutoItemClass`: a draw a class of targets) */
const Paths = [
  ['off the page store', 'off', AutoItemClass.members],
  ['off the page store by class', 'off', 1],
  ['on the page store', 'on', AutoItemClass.members],
  ['on the page store by class', 'on', 1],
] as const;

describe.runIf(!!WebGPU.module).each(Paths)('ball & stick targets %s (WebGPU)', (_, pageStore, classMembers) => {
  const { members } = AutoItemClass;
  let plugin: Awaited<ReturnType<typeof createWebGPUPlugin>>;
  let ref = '';
  const errors: string[] = [];

  beforeAll(async () => {
    AutoItemClass.members = classMembers;
    const spec = DefaultPluginSpec();
    plugin = await createWebGPUPlugin(
      { ...spec, registry: [...(spec.registry ?? []), ...ParticlesRegistry] },
      { width: Size, height: Size },
    );
    await plugin.init();
    const { device } = plugin.canvas3d!.graphics as unknown as { device?: GPUDevice };
    device?.addEventListener('uncapturederror', (e) => errors.push((e as GPUUncapturedErrorEvent).error.message));
    plugin.canvas3d!.setProps({
      camera: { mode: 'perspective', manualReset: true } as never,
      cameraFog: { name: 'off', params: {} },
      cameraClipping: { ...plugin.canvas3d!.props.cameraClipping, far: false, minNear: 0.1 },
      multiSample: { mode: 'off' } as never,
      postprocessing: { occlusion: { name: 'off', params: {} }, outline: { name: 'off', params: {} } },
    });
    const cif = await plugin.builders.data.rawData({ data: Cif, label: 'cif' });
    const assembly = await MmcifParticlesProvider.parse(plugin, cif, { assemblyId: '1', variant: 'standard' });
    const pack = writeParticlePack(assembly.list.cell!.obj!.data);
    const data = await plugin.builders.data.rawData({ data: pack, label: 'pack' });
    const { list } = await ParticlePackProvider.parse(plugin, data);
    const repr = await plugin
      .build()
      .to(list)
      .apply(ParticlesRepresentation3D, {
        type: {
          name: 'target',
          params: { pageStore, ...(classMembers === 1 && { gpuCulling: true }), structure: { type: 'ball-and-stick' } },
        },
        colorTheme: { name: 'uniform', params: { value: 0x00ff00 } },
      } as never)
      .commit();
    ref = repr.ref;
  });
  afterAll(() => {
    AutoItemClass.members = members;
    plugin?.dispose();
  });

  /** the color at x, y (Å) from `distance`, what the view makes made */
  async function colorsAt(distance: number, points: (readonly [x: number, y: number])[]) {
    const canvas = plugin.canvas3d!;
    canvas.camera.setState({
      target: Vec3(),
      position: Vec3.create(0, 0, distance),
      up: Vec3.create(0, 1, 0),
      fov: Math.PI / 4,
      radius: 3,
      radiusMax: 3,
    });
    let time = performance.now();
    let pixels = new Uint8Array(0) as ArrayLike<number>;
    for (let k = 0; k < 8; ++k) {
      canvas.commit(true);
      canvas.requestDraw();
      canvas.tick((time += 1000) as never, { isSynchronous: true });
      await canvas.graphics.resources.pending.whenReady();
      await new Promise((resolve) => setTimeout(resolve, 60));
      pixels = (await plugin.getImageRaw({ width: Size, height: Size })).data;
    }
    return points.map(([x, y]) => {
      const o = (Math.round(Size / 2 - y / pixel(distance)) * Size + Math.round(Size / 2 + x / pixel(distance))) * 4;
      return [pixels[o], pixels[o + 1], pixels[o + 2]];
    });
  }
  const isGreen = ([r, g, b]: number[]) => g > r + 40 && g > b + 40;
  const isRed = ([r, g]: number[]) => r > g + 40;
  const isBlue = ([r, g, b]: number[]) => b > r + 40 && b > g + 40;
  const isYellow = ([r, g, b]: number[]) => r > b + 40 && g > b + 40;

  const update = (change: (type: any) => void) =>
    plugin
      .build()
      .to(ref)
      .update((old: any) => change(old.type.params))
      .commit();

  it('draws a stick between two balls, each half of its atom', async () => {
    const { culled } = PagedShareCounts;
    PagedShareCounts.classed = 0;
    MergedCullerCounts.classes = 0;
    const colors = await colorsAt(8, [
      [-0.7, 0],
      [-0.25, 0],
      [0.25, 0],
      [0.7, 0],
      [2, 0],
    ]);
    expect(colors.map((c) => (isGreen(c) ? 'carbon' : isRed(c) ? 'oxygen' : 'none'))).toEqual([
      'carbon',
      'carbon',
      'oxygen',
      'oxygen',
      'none',
    ]);
    // the store's cull, or the one off it, by class where asked
    expect(PagedShareCounts.culled > culled).toBe(pageStore === 'on');
    const classed = pageStore === 'on' ? PagedShareCounts.classed : MergedCullerCounts.classes;
    expect(classed > 0).toBe(classMembers === 1);
    expect(errors).toEqual([]);
  });

  it('gives the sticks the sizes and colors by type of the balls, not an entry an atom', () => {
    const values = plugin
      .canvas3d!.getRenderObjects()
      .filter((o) => o.type === 'cylinders' || o.type === 'spheres')
      .map((o) => o.values as unknown as { sizeType: { ref: object }; dSiteColor: { ref: object } });
    expect(values.length).toBeGreaterThan(1);
    for (const { sizeType, dSiteColor } of values) {
      expect(sizeType.ref).toMatchObject({ value: 'siteType' });
      expect(dSiteColor.ref).toMatchObject({ value: 'siteType' });
    }
  });

  it('keeps no cylinders on the CPU: the bonds as the pack has them, unpacked on the GPU', () => {
    const objects = plugin.canvas3d!.getRenderObjects().filter((o) => o.type === 'cylinders');
    expect(objects.length).toBeGreaterThan(0);
    for (const { values } of objects as unknown as { values: Record<string, { ref: { value: any } }> }[]) {
      expect(values.dCylinderSites.ref.value).toBe(true);
      expect(values.tCylinder.ref.value.array.length).toBeLessThan(CylinderStride);
    }
  });

  it.runIf(pageStore === 'on')('keeps no sizes nor sites of a molecule in the records of the others', () => {
    // two targets' and a texel a record: with the first's in each, a pool of thousands holds as many copies
    const [object] = plugin.canvas3d!.getRenderObjects().filter((o) => o.type === 'cylinders');
    const { records } = (
      object as unknown as { merged: { records: Record<string, { ref: { value: { count: number } } }>[] } }
    ).merged;
    for (const layer of ['tSize', 'tSite']) {
      const counts = records.map((r) => r[layer].ref.value.count);
      expect(counts.filter((n) => n > 1).length).toBe(2);
    }
  });

  it("draws each target's sticks in its own atoms' colors", async () => {
    // the sticks' data of a target elsewhere than its balls': of other counts, made later
    const colors = await colorsAt(8, [
      [-1, -2.2],
      [-0.4, -2.2],
      [0.4, -2.2],
      [1.2, -2.2],
    ]);
    expect(colors.map((c) => (isBlue(c) ? 'nitrogen' : isYellow(c) ? 'sulfur' : `${c}`))).toEqual([
      'nitrogen',
      'nitrogen',
      'nitrogen',
      'sulfur',
    ]);
  });

  it('draws the balls at their own size, not the sticks', async () => {
    // a ball's radius 0.255 Å (a carbon's), the stick's 0.152 Å (the oxygen's ball's times 2 / 3)
    const [ball, stick] = await colorsAt(4, [
      [-0.7, 0.2],
      [-0.25, 0.2],
    ]);
    expect(isGreen(ball)).toBe(true);
    expect(isGreen(stick) || isRed(stick)).toBe(false);
  });

  it('draws atoms without a bond as spacefill does, kept as a prop changes', async () => {
    // within a carbon's 1.7 Å, far past its ball, and the gap between the two
    const look = async () =>
      (
        await colorsAt(20, [
          [-1.9, 6.2],
          [1.9, 6.2],
          [0, 5],
        ])
      ).map(isGreen);
    expect(await look()).toEqual([true, true, false]);
    await update((type) => {
      type.structure.lodFade = 0.2;
    });
    if (pageStore === 'on') {
      // at once, not once a cull is read and they are found to have none again
      const bare = plugin
        .canvas3d!.getRenderObjects()
        .filter((o) => o.type === 'spheres')
        .flatMap((o) => (o as unknown as { merged: { records: SpheresRecord[] } }).merged.records)
        .map((r) => r.lodLevels.ref.value.bare);
      expect(bare.filter((b) => b === 'whole').length).toBeGreaterThan(0);
    }
    expect(await look()).toEqual([true, true, false]);
    await update((type) => {
      type.structure.lodFade = 0.1;
    });
  });

  it('draws the sticks as wide as `stickMinPixels` where they are thinner', async () => {
    const setLeast = (pixels: number) =>
      update((type) => {
        type.structure.stickMinPixels = pixels;
      });
    await setLeast(2);
    // a stick 0.3 Å across, 0.8 of a pixel: between the balls the two pixels about its axis whole, not in part
    const pixels = await colorsAt(60, [
      [0, pixel(60)],
      [0, 0],
      [0, 3 * pixel(60)],
    ]);
    expect(pixels.map(([r, g]) => g > 150 && r < 80)).toEqual([true, true, false]);
    await setLeast(1);
    expect(errors).toEqual([]);
  });

  it('draws spacefill past the balls finest level, and the sticks again once back', async () => {
    // 0.7 Å a pixel where they end: past it the one sphere, no stick to the other atom's side
    // culled on the GPU at any count: past their end by the CPU's cull every stick is run through to be dropped
    const objects = plugin.canvas3d!.getRenderObjects().filter((o) => o.type === 'cylinders');
    expect(objects.length).toBe(1);
    const [object] = objects;
    expect((object.values as { gpuCulling?: { ref: { value: boolean } } }).gpuCulling?.ref.value).toBe(true);
    const [center] = await colorsAt(260, [[-0.7, 0]]);
    expect(isGreen(center) || isRed(center)).toBe(true);
    const [, back] = await colorsAt(8, [
      [-0.25, 0],
      [0.25, 0],
    ]);
    expect(isRed(back)).toBe(true);
    expect(errors).toEqual([]);
  });

  it('ends the sticks where `sticksUntil` says, changed as it is drawn', async () => {
    const setUntil = (until: number) =>
      plugin
        .build()
        .to(ref)
        .update((old: any) => {
          old.type.params.structure.sticksUntil = until;
        })
        .commit();
    // 0.39 Å a pixel: 3 pixels above a carbon, within its solid sphere's 1.7 Å and past its ball and the stick
    const solid = async () => isGreen((await colorsAt(60, [[-0.7, 3 * pixel(60)]]))[0]);
    expect(await solid()).toBe(false);
    await setUntil(0.3);
    expect(await solid()).toBe(true);
    await setUntil(0.7);
    expect(await solid()).toBe(false);
    expect(errors).toEqual([]);
  });

  /** the cylinders drawn: 6 indices each */
  const countSticks = () =>
    plugin
      .canvas3d!.getRenderObjects()
      .filter((o) => o.type === 'cylinders')
      .reduce((n, o) => n + (o.values.drawCount.ref.value as number) / 6, 0);

  it('marks the sticks made after a mark', async () => {
    const canvas = plugin.canvas3d!;
    await colorsAt(8, []);
    canvas.mark({ loci: EveryLoci }, MarkerAction.Select);
    // let go and made again
    await canvas.whenLevelsMade({ anew: true });
    const [marked] = await colorsAt(8, [[0.25, 0]]);
    canvas.mark({ loci: EveryLoci }, MarkerAction.Deselect);
    const [stick] = await colorsAt(8, [[0.25, 0]]);
    // the oxygen's red with the selection's green
    expect([marked[1] > 60, stick[1] > 60]).toEqual([true, false]);
  });

  it('makes them all for what reads the finest levels, whatever the view', async () => {
    const canvas = plugin.canvas3d!;
    await colorsAt(2000, []);
    await canvas.whenLevelsMade({ anew: true });
    expect(countSticks()).toBeLessThan(3);
    const release = await canvas.holdFinestLevels();
    // one bond and two
    expect(countSticks()).toBe(3);
    release();
  });

  it('keeps them as a prop changes', async () => {
    await colorsAt(8, []);
    const before = countSticks();
    await update((type) => {
      type.structure.stickSize = 0.9;
    });
    expect([before, countSticks()]).toEqual([3, 3]);
    await update((type) => {
      type.structure.stickSize = 2 / 3;
    });
  });

  it('draws them with balls of meshes', async () => {
    await update((type) => {
      type.structure.tryUseImpostor = false;
    });
    const stick = [
      [-0.25, 0],
      [0.25, 0],
    ] as const;
    const near = await colorsAt(8, stick);
    expect([isGreen(near[0]), isRed(near[1])]).toEqual([true, true]);
    expect(errors).toEqual([]);
  });
});
