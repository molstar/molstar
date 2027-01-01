/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Text } from '@molstar/graphics/geo/geometry/text/text';
import { Grid, Volume } from '@molstar/model/model/volume';
import { Sphere3D } from '@molstar/core/math/geometry';
import { DirectVolumeRepresentationProvider } from '@molstar/graphics/repr/volume/direct-volume';
import { IsosurfaceRepresentationProvider } from '@molstar/graphics/repr/volume/isosurface';
import { DotRepresentationProvider } from '@molstar/graphics/repr/volume/dot';
import { SliceRepresentationProvider } from '@molstar/graphics/repr/volume/slice';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { type CapabilityKey } from '../framework/capabilities.js';
import { DefaultTestSize, type TestView, type VisualTestCase } from '../framework/test-case.js';
import {
  cylinderStar,
  lineCages,
  lineStrips,
  singleLine,
  singlePoint,
  meshPrimitives,
  meshTorus,
  pointSphere,
  rowTransforms,
  shapeRepr,
  sphereGrid,
  sphereSitesGrid,
  splatHaze,
  splatSphere,
  splatSphereSog,
  textLabels,
  textureMeshFromMesh,
} from '../scenes/primitives.js';
import {
  blobVolume,
  DiscVolumeDims,
  discVolume,
  gpuBlobVolume,
  negatedVolume,
  segmentedBlobVolume,
  volumeRepr,
} from '../scenes/volume.js';
import { SegmentRepresentationProvider } from '@molstar/graphics/repr/volume/segment';
import { BallAndStickRepresentationProvider } from '@molstar/graphics/repr/structure/representation/ball-and-stick';
import { exampleStructure, globuleStructure, helixStructure, structureRepr } from '../scenes/structure.js';
import { GaussianSurfaceRepresentationProvider } from '@molstar/graphics/repr/structure/representation/gaussian-surface';
import { BlobSurfaceRepresentationProvider } from '@molstar/graphics/repr/structure/representation/blob-surface';
import { MolecularSurfaceRepresentationProvider } from '@molstar/graphics/repr/structure/representation/molecular-surface';
import { GaussianVolumeRepresentationProvider } from '@molstar/graphics/repr/structure/representation/gaussian-volume';
import { EveryLoci } from '@molstar/model/model/loci';
import { ShapeGroup } from '@molstar/model/model/shape/shape';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { Overpaint } from '@molstar/graphics/theme/overpaint';
import { Transparency } from '@molstar/graphics/theme/transparency';
import { OrderedSet } from '@molstar/core/data/int';
import { ValueCell } from '@molstar/core/util';
import type { SpheresValues } from '@molstar/graphics/gl/renderable/spheres';
import { createDataArray, type DataArray } from '@molstar/graphics/gl/renderable/util';
import { getMergedMembers, isMergedRenderObject } from '@molstar/graphics/gl/render-object';
import { setColorType } from '@molstar/graphics/geo/geometry/color-data';
import { setSizeType } from '@molstar/graphics/geo/geometry/size-data';
import { Material } from '@molstar/core/util/material';
import type { Representation } from '@molstar/graphics/repr/representation';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { StructureElement, type Structure } from '@molstar/model/model/structure';
import type { DrawIndirect } from '@molstar/graphics/gl/compute';
import { FillKernel, FillSchema } from './compute.js';
import { Mat4, Vec2, Vec3 } from '@molstar/core/math/linear-algebra';
import { StructureSymmetry } from '@molstar/model/model/structure/structure/symmetry';
import {
  getTextureMeshSplatInstances,
  probeZeroWeightNormalization,
} from '@molstar/graphics/geo/geometry/texture-mesh/color-smoothing';
import type { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';

/** The geometries of the disc's groups past 2^24: isosurfaces (GPU, CPU) and dots (spheres, points) */
const DiscGroupIdsKinds = {
  gpu: { id: 'geometry/texture-mesh/isosurface-gpu-group-ids', name: 'GPU isosurface' },
  cpu: { id: 'geometry/mesh/isosurface-cpu-group-ids', name: 'CPU isosurface' },
  'dot-sphere': { id: 'geometry/spheres/volume-dot-group-ids', name: 'Dots as spheres' },
  'dot-point': { id: 'geometry/points/volume-dot-group-ids', name: 'Dots as points' },
} as const;

/**
 * A geometry of a grid of more than 2^24 voxels, an isosurface (on the GPU, else the CPU) or dots (spheres, points: a
 * dot per voxel, `tPositionGroup`'s group an integer), its groups past 2^24 picked
 */
function discGroupIdsCase(kind: keyof typeof DiscGroupIdsKinds): VisualTestCase {
  const gpu = kind === 'gpu';
  const dot = kind === 'dot-sphere' || kind === 'dot-point';
  return {
    id: DiscGroupIdsKinds[kind].id,
    description:
      `${DiscGroupIdsKinds[kind].name} of a disc` +
      ' in the last slice of a grid of more than 2^24 voxels (256 × 256 × 258), seen from the ' +
      "empty slices (it faces them): its groups, the voxels' indices, past 2^24. Picked across the canvas: each group a " +
      'voxel of the last two slices within the disc, every one past 2^24, some odd (a float index past 2^24 rounds to ' +
      'even; a 24-bit group reads 16,777,214).',
    requires: gpu
      ? ['floatRenderTarget', 'multipleRenderTargets', 'integerIds']
      : dot
        ? [...Impostor, 'integerIds']
        : ['integerIds'],
    view: { direction: [-0.2, -0.3, 1] },
    // points a voxel apart, about a pixel: their quads' edges round differently on WebGPU and WebGL2, single pixels of
    // the moiré between them (93 of 65,536)
    ...(kind === 'dot-point' && { tolerance: { maxDiffRatio: 0.004 } }),
    scene: async ({ graphics }) => [
      dot
        ? await volumeRepr(graphics, DotRepresentationProvider, discVolume(), {
            isoValue: Volume.IsoValue.absolute(0.5),
            visuals: [kind === 'dot-sphere' ? 'sphere' : 'point'],
          })
        : await volumeRepr(graphics, IsosurfaceRepresentationProvider, discVolume(), {
            isoValue: Volume.IsoValue.absolute(0.5),
            tryUseGpu: gpu,
          }),
    ],
    interact: async (ctx) => {
      const [nx, ny, nz] = DiscVolumeDims;
      const base = 1 << 24;
      const errors: string[] = [];
      let picks = 0;
      let past = 0;
      let odd = 0;
      const { width, height } = DefaultTestSize;
      for (let y = 8; y < height; y += 16) {
        for (let x = 8; x < width; x += 16) {
          const picked = await ctx.canvas3d.asyncIdentify(Vec2.create(x, y))?.wait();
          if (!picked) continue;
          picks++;
          const g = picked.id.groupId;
          const k = Math.floor(g / (nx * ny));
          const j = Math.floor((g % (nx * ny)) / nx);
          const i = g % nx;
          const d = Math.hypot(i - nx / 2, j - ny / 2);
          // the vertices on the edges between the last two slices: their first voxel's (cap) or either (edge)
          if (k < nz - 2 || k > nz - 1 || d > 90) {
            if (errors.length < 3) errors.push(`group ${g} (voxel ${i}, ${j}, ${k}) not at the disc`);
          }
          if (g >= base) {
            past++;
            if (g % 2 === 1) odd++;
          }
        }
      }
      if (picks === 0) errors.push('nothing picked');
      else if (past < picks) errors.push(`${picks - past} of ${picks} picked groups below 2^24`);
      else if (odd === 0) errors.push(`no odd group of ${past} past 2^24 (rounded to even)`);
      return errors;
    },
  };
}

export const ObliqueView: TestView = { direction: [-0.4, -0.5, -1] };

/** The atoms' sphere of the helices grown by a van der Waals radius and the probe: about their surfaces' */
export async function helixSurfaceBounds() {
  const structure = await helixStructure(24);
  return Sphere3D.expand(Sphere3D(), structure.boundary.sphere, 3);
}

/** Sphere and cylinder impostor shaders require frag depth; there is no fallback at the geometry level */
export const Impostor: CapabilityKey[] = ['fragDepth'];

const textProps: Partial<PD.Values<Text.Params>> = {
  fontQuality: 3,
  background: true,
  backgroundOpacity: 0.8,
  backgroundColor: Color(0xdddddd),
  borderWidth: 0.1,
  attachment: 'middle-center',
};

/**
 * The first half of the triangles of the texture mesh primitives: on WebGPU with all vertices as `drawCount` and half
 * of them as the count of indirect draw arguments written by a kernel, elsewhere with half of them as `drawCount`
 */
async function halfTextureMeshPrimitives(graphics: GraphicsContext) {
  const repr = await shapeRepr('texture-mesh', textureMeshFromMesh(graphics, meshPrimitives()));
  const { values } = repr.renderObjects[0];
  const half = Math.floor(values.drawCount.ref.value / 6) * 3;
  const { compute } = graphics;
  if (!compute) {
    ValueCell.update(values.drawCount, half);
    return repr;
  }
  const buffer = compute.createBuffer(16, 'draw arguments');
  const fill = compute.createKernel(FillKernel, FillSchema, {
    uCount: ValueCell.create(1),
    uOffset: ValueCell.create(0),
    uValue: ValueCell.create(half),
    data: ValueCell.create(buffer),
  });
  compute.beginComputePass({ label: 'draw arguments' });
  fill.dispatch(1);
  compute.endComputePass();
  fill.destroy();
  ValueCell.update(values.drawIndirect as ValueCell<DrawIndirect | undefined>, { buffer, byteOffset: 0 });
  return repr;
}

/** The GPU isosurface of blobs at `first`, then updated to `second` */
async function updatedIsosurface(graphics: GraphicsContext, first: number, second: number) {
  const volume = blobVolume(32);
  const repr = await volumeRepr(graphics, IsosurfaceRepresentationProvider, volume, {
    isoValue: Volume.IsoValue.absolute(first),
    tryUseGpu: true,
  });
  await repr.createOrUpdate({ isoValue: Volume.IsoValue.absolute(second) }, volume).run();
  return repr;
}

/** The atoms of the first unit (chain A of the helix structure) */
function firstUnitLoci(structure: Structure) {
  const unit = structure.units[0];
  return StructureElement.Loci(structure, [
    {
      unit,
      indices: OrderedSet.ofBounds(0 as StructureElement.UnitIndex, unit.elements.length as StructureElement.UnitIndex),
    },
  ]);
}

type SmoothedLayer = 'overpaint' | 'transparency' | 'emissive' | 'substance';

/** Per-group state on chain A, each smoothed into its own grid (`groupInstance` types) */
function smoothedLayerState(structure: Structure, layers: SmoothedLayer[]): Partial<Representation.State> {
  const loci = firstUnitLoci(structure);
  const state: Partial<Representation.State> = {};
  for (const layer of layers) {
    if (layer === 'overpaint')
      state.overpaint = { kind: 'element-loci', layers: [{ loci, color: Color(0xff3311), clear: false }] };
    if (layer === 'transparency') state.transparency = { kind: 'element-loci', layers: [{ loci, value: 0.7 }] };
    if (layer === 'emissive') state.emissive = { kind: 'element-loci', layers: [{ loci, value: 0.8 }] };
    if (layer === 'substance') {
      const material = Material({ metalness: 1, roughness: 0.2 });
      state.substance = { kind: 'element-loci', layers: [{ loci, material, clear: false }] };
    }
  }
  return state;
}

/** A Gaussian surface with smoothed colors and smoothed `layers` on chain A */
async function smoothedLayersRepr(graphics: GraphicsContext, layers: SmoothedLayer[], tryUseGpu: boolean) {
  const structure = await helixStructure(24);
  const repr = await structureRepr(graphics, GaussianSurfaceRepresentationProvider, structure, {
    resolution: 0.5,
    tryUseGpu,
    smoothColors: { name: 'on', params: { resolutionFactor: 2, sampleStride: 3 } },
  });
  repr.setState(smoothedLayerState(structure, layers));
  return repr;
}

const SmoothedLayers: SmoothedLayer[] = ['overpaint', 'transparency', 'emissive', 'substance'];

const LayerGrid = {
  overpaint: { prefix: 'Overpaint', channels: 4 },
  transparency: { prefix: 'Transparency', channels: 1 },
  emissive: { prefix: 'Emissive', channels: 1 },
  substance: { prefix: 'Substance', channels: 4 },
} as const;

/**
 * GPU layer smoothing on an instanced gaussian surface (1cbs over three unit cells, 12 instances) with the layer on one
 * chain: the grids read back with the instances left out (`getTextureMeshSplatInstances`) and with every instance drawn
 * (`meta.vertexBox` cleared) must be the same in the channels the shaders read (rgba, or red of single-channel layers).
 * Where sampled per vertex (WebGPU: the surfaces merged, no grid), the members' data per vertex and instance instead,
 * sampled from the grids of each write (the instances left out the same way)
 */
async function checkSmoothingInstances(graphics: GraphicsContext): Promise<string[]> {
  const model = await exampleStructure('1cbs_updated.cif');
  const structure = await StructureSymmetry.buildSymmetryRange(model, Vec3.create(0, 0, 0), Vec3.create(2, 0, 0)).run();
  const repr = await structureRepr(graphics, GaussianSurfaceRepresentationProvider, structure, {
    tryUseGpu: true,
    smoothColors: { name: 'on', params: { resolutionFactor: 2, sampleStride: 3 } },
  });
  // a merged object's members (smoothed per vertex), else the render objects themselves (a grid each)
  const objects = repr.renderObjects.flatMap((o) => (isMergedRenderObject(o) ? getMergedMembers(o) : [o]));
  const metas = objects.map((o) => (o.values as any).meta?.ref.value as TextureMesh['meta'] | undefined);
  // the counts read back and any extractions again settled: layers written before are sampled again after them
  for (const m of metas) await m?.arena?.extracted;
  // the point sprite path leaves out instances only once the probe has passed
  const leavesOut = graphics.compute ? true : await probeZeroWeightNormalization(graphics);

  const errors: string[] = [];
  if (objects.some((o) => o.type !== 'texture-mesh')) errors.push('expected texture meshes');
  const boxes = metas.map((m) => m?.vertexBox);
  if (boxes.some((b) => !b)) errors.push('expected a vertex box on every surface');

  const states = smoothedLayerState(structure, SmoothedLayers);
  const empty: Partial<Representation.State> = {
    overpaint: { kind: 'element-loci', layers: [] },
    transparency: { kind: 'element-loci', layers: [] },
    emissive: { kind: 'element-loci', layers: [] },
    substance: { kind: 'element-loci', layers: [] },
  };

  const readGrids = async (layer: SmoothedLayer) => {
    const { prefix, channels } = LayerGrid[layer];
    const grids: { id: number; drawn?: number; instances: number; read: Uint8Array }[] = [];
    for (let id = 0; id < objects.length; ++id) {
      const v = objects[id].values as any;
      const type = v[`${layer}Type`].ref.value as string;
      if (type === 'vertexInstance') {
        // sampled per vertex: its data read (splatted and sampled for the read), `itemSize` bytes an element
        const read = await (v[`t${prefix}`].ref.value as DataArray<Uint8Array>).gpu!.read();
        grids.push({ id, instances: v.uInstanceCount.ref.value, read: new Uint8Array(read) });
        continue;
      }
      if (!type.startsWith('volume')) continue;
      const data = await graphics.readTextureData(v[`t${prefix}Grid`].ref.value);
      const bytes = new Uint8Array(data.array.buffer, data.array.byteOffset, data.array.byteLength);
      const read = new Uint8Array((bytes.length / 4) * channels);
      for (let t = 0, k = 0; t < bytes.length; t += 4) for (let c = 0; c < channels; ++c) read[k++] = bytes[t + c];
      const transform = v[`u${prefix}GridTransform`].ref.value;
      const { splatCount } = getTextureMeshSplatInstances(
        {
          instanceCount: v.uInstanceCount.ref.value,
          transformBuffer: v.aTransform.ref.value,
          instanceBuffer: v.aInstance.ref.value,
          groupCount: v.uGroupCount.ref.value,
          colorType: 'groupInstance',
          layer: { image: v[`t${prefix}`].ref.value, itemSize: channels },
          vertexBox: v.meta.ref.value.vertexBox,
        } as any,
        v[`u${prefix}GridDim`].ref.value,
        Vec3.create(transform[0], transform[1], transform[2]),
        transform[3],
      );
      grids.push({ id, drawn: splatCount, instances: v.uInstanceCount.ref.value, read });
    }
    return grids;
  };

  for (const layer of SmoothedLayers) {
    const state = { [layer]: states[layer] };
    repr.setState(state);
    const left = await readGrids(layer);
    repr.setState({ [layer]: empty[layer] });
    metas.forEach((m) => {
      if (m) m.vertexBox = undefined;
    });
    repr.setState(state);
    const all = await readGrids(layer);
    repr.setState({ [layer]: empty[layer] });
    metas.forEach((m, i) => {
      if (m) m.vertexBox = boxes[i];
    });

    if (left.length === 0) errors.push(`${layer}: no smoothed grid`);
    // the grids' instances drawn counted (`getTextureMeshSplatInstances`); per vertex, their data not all zero
    const perVertex = left.length > 0 && left.every((g) => g.drawn === undefined);
    if (!perVertex && leavesOut && !left.some((g) => g.drawn !== undefined && g.drawn < g.instances)) {
      errors.push(`${layer}: every instance drawn, the case does not leave any out`);
    }
    if (perVertex && !left.some((g) => g.read.some((b) => b !== 0))) errors.push(`${layer}: no data sampled`);
    for (let i = 0; i < left.length; ++i) {
      const a = left[i].read;
      const b = all[i]?.read;
      let diffs = b && a.length === b.length ? 0 : Infinity;
      for (let k = 0; b && k < a.length; ++k) if (a[k] !== b[k]) diffs += 1;
      if (diffs) errors.push(`${layer}: grid ${left[i].id} differs in ${diffs} values from every instance drawn`);
    }
  }
  repr.destroy();
  return errors;
}

/** The pixels an Å spans at 20 Å from the camera on a canvas of the default height, at 45° */
const AngstromPixels = DefaultTestSize.height / 2 / (20 * Math.tan(Math.PI / 8));

/** The most pixels unlike the background (the top-left corner's) in one column, between rows `y0` and `y1` */
function tallestColumn(image: ImageData, y0: number, y1: number) {
  const { data, width } = image;
  let most = 0;
  for (let x = 0; x < width; ++x) {
    let count = 0;
    for (let y = y0; y < y1; ++y) {
      const i = (y * width + x) * 4;
      let d = 0;
      for (let c = 0; c < 3; ++c) d = Math.max(d, Math.abs(data[i + c] - data[c]));
      if (d > 64) ++count;
    }
    most = Math.max(most, count);
  }
  return most;
}

export const GeometryCases: VisualTestCase[] = [
  {
    id: 'geometry/mesh/primitives',
    tags: ['smoke'],
    view: ObliqueView,
    scene: async () => [await shapeRepr('mesh', meshPrimitives())],
  },
  {
    id: 'geometry/mesh/flat-shaded',
    view: ObliqueView,
    scene: async () => [await shapeRepr('mesh', meshPrimitives(), { props: { flatShaded: true } })],
  },
  {
    id: 'geometry/mesh/instanced',
    view: ObliqueView,
    scene: async () => [await shapeRepr('mesh', meshTorus(1), { transforms: rowTransforms(3, 3) })],
  },
  {
    id: 'geometry/spheres/grid',
    tags: ['smoke'],
    requires: Impostor,
    view: ObliqueView,
    scene: async () => [await shapeRepr('spheres', sphereGrid(3, 3))],
  },
  {
    id: 'geometry/spheres/sites',
    description:
      'As `geometry/spheres/grid` from quantized centers (`Spheres.fromSites`, int16 by an origin and a scale, exact here): the same image.',
    requires: Impostor,
    fallback: {
      requires: ['sphereSites'],
      overrides: { scene: async () => [await shapeRepr('spheres', sphereGrid(3, 3))] },
    },
    view: ObliqueView,
    scene: async (ctx) => [await shapeRepr('spheres', sphereSitesGrid(3, 3, ctx.graphics))],
  },
  {
    id: 'geometry/spheres/instance-ids',
    description:
      'Two instances of ids past 2^24 (16,777,217 and 16,777,219), colored by instance from a layer that long: red and ' +
      'green, their even neighbours (where a float rounds them) blue. Integer ids read their own colors: no blue; picked ' +
      'across the canvas, the ids are those two (32-bit pick ids).',
    requires: [...Impostor, 'integerIds'],
    view: ObliqueView,
    scene: async () => {
      const repr = await shapeRepr('spheres', sphereGrid(1, 1), { transforms: rowTransforms(2, 3) });
      const values = repr.renderObjects[0].values as unknown as SpheresValues;
      const base = 1 << 24;
      ValueCell.update(values.aInstance, Uint32Array.of(base + 1, base + 3));
      const colors = createDataArray(base + 4, 4, Uint8Array);
      const set = (i: number, r: number, g: number, b: number) => colors.array.set([r, g, b, 255], i * 4);
      set(base, 0, 0, 255);
      set(base + 1, 255, 0, 0);
      set(base + 2, 0, 0, 255);
      set(base + 3, 0, 255, 0);
      ValueCell.update(values.tColor, colors);
      setColorType(values, 'instance');
      // the markers by group instance (one group): as long, unmarked; a uniform size (shapes' by group instance)
      ValueCell.update(values.tMarker, createDataArray(base + 4, 1, Uint8Array));
      ValueCell.update(values.uSize, 1);
      setSizeType(values, 'uniform');
      return [repr];
    },
    interact: async (ctx) => {
      // picked on a grid over the canvas: the instances' own ids, past 2^24 (the alpha byte of the instance target)
      const ids = new Set<number>();
      const { width, height } = DefaultTestSize;
      for (let y = 16; y < height; y += 32) {
        for (let x = 16; x < width; x += 32) {
          const picked = await ctx.canvas3d.asyncIdentify(Vec2.create(x, y))?.wait();
          if (picked) ids.add(picked.id.instanceId);
        }
      }
      const base = 1 << 24;
      const found = [...ids].sort((a, b) => a - b);
      return found.length === 2 && found[0] === base + 1 && found[1] === base + 3
        ? []
        : [`picked instance ids ${found.join(', ')}, not ${base + 1} and ${base + 3}`];
    },
    checkImage: (image) => {
      let red = 0;
      let green = 0;
      let blue = 0;
      for (let i = 0; i < image.data.length; i += 4) {
        const [r, g, b] = [image.data[i], image.data[i + 1], image.data[i + 2]];
        if (r > g + 40 && r > b + 40) red++;
        else if (g > r + 40 && g > b + 40) green++;
        else if (b > r + 40 && b > g + 40) blue++;
      }
      const errors: string[] = [];
      if (red === 0) errors.push('no red instance (id 2^24 + 1)');
      if (green === 0) errors.push('no green instance (id 2^24 + 3)');
      if (blue > 0) errors.push(`${blue} blue pixels: an id rounded to its neighbour`);
      return errors;
    },
  },
  {
    id: 'geometry/spheres/instanced',
    requires: Impostor,
    view: ObliqueView,
    scene: async () => [await shapeRepr('spheres', sphereGrid(2, 2.5), { transforms: rowTransforms(3, 6) })],
  },
  {
    id: 'geometry/spheres/instanced-scaled',
    description:
      'Three instances of a sphere grid scaled by their transforms (0.5, 1, 1.5): each a copy of the grid scaled whole, ' +
      "its spheres' radii by the instance's scale as their centers (a coarse node's pose).",
    requires: Impostor,
    view: ObliqueView,
    scene: async () => {
      const transforms = [0.5, 1, 1.5].map((scale, i) => {
        const t = Mat4.fromTranslation(Mat4(), Vec3.create((i - 1) * 7, 0, 0));
        return Mat4.mul(t, t, Mat4.fromScaling(Mat4(), Vec3.create(scale, scale, scale)));
      });
      return [await shapeRepr('spheres', sphereGrid(2, 2.5), { transforms })];
    },
  },
  {
    id: 'geometry/spheres/approximate',
    requires: Impostor,
    view: ObliqueView,
    scene: async () => [await shapeRepr('spheres', sphereGrid(3, 3), { props: { approximate: true } })],
  },
  {
    id: 'geometry/spheres/lod-levels',
    description:
      'Per-level `uLod` is set via multi-draw data; levels by size on screen at a pixel size that puts everything in the second level: every 10th sphere at 2.15x size.',
    requires: Impostor,
    view: ObliqueView,
    scene: async () => [
      await shapeRepr('spheres', sphereGrid(6, 1.5), {
        props: {
          // the smallest sphere drawn, in pixels: above the size of the spheres here, so coarser levels draw
          lodPixelSize: 75,
        },
      }),
    ],
  },
  {
    id: 'geometry/cylinders/star',
    tags: ['smoke'],
    requires: Impostor,
    view: ObliqueView,
    scene: async () => [await shapeRepr('cylinders', cylinderStar(4), { size: 0.4 })],
  },
  {
    id: 'geometry/cylinders/ball-and-stick-levels',
    description:
      '1cbs over three unit cells receding from the camera, ball & stick with levels: balls and sticks near, solid ' +
      'spheres far, no gaps between.',
    requires: Impostor,
    camera: {
      target: Vec3.create(70, 25, 40),
      position: Vec3.create(-45, 40, 75),
      up: Vec3.create(0, 1, 0),
      radius: 100,
      radiusMax: 200,
    },
    scene: async ({ graphics }) => {
      const model = await exampleStructure('1cbs_updated.cif');
      const cells = StructureSymmetry.buildSymmetryRange(model, Vec3.create(0, 0, 0), Vec3.create(2, 0, 0));
      const props = { visuals: ['element-sphere', 'intra-bond'], lodPixelSize: 3, sticksUntil: 0.4 };
      return [await structureRepr(graphics, BallAndStickRepresentationProvider, await cells.run(), props as {})];
    },
  },
  {
    id: 'geometry/points/square',
    view: ObliqueView,
    scene: async () => [
      await shapeRepr('points', pointSphere(400, 4), { props: { pointStyle: 'square', sizeFactor: 4 } }),
    ],
  },
  {
    id: 'geometry/points/lod-levels',
    description:
      'As spheres, levels by size on screen: the points spread over the levels by their depth (fewer, larger points the farther).',
    view: ObliqueView,
    scene: async () => [
      await shapeRepr('points', pointSphere(400, 4), {
        props: {
          pointStyle: 'circle',
          sizeFactor: 4,
          // the smallest sphere drawn, in pixels: above the size of the spheres here, so coarser levels draw
          lodPixelSize: 75,
        },
      }),
    ],
  },
  {
    id: 'geometry/points/circle',
    view: ObliqueView,
    scene: async () => [
      await shapeRepr('points', pointSphere(400, 4), { props: { pointStyle: 'circle', sizeFactor: 6 } }),
    ],
  },
  ...[0.3, 0.6].map((pointRingWidth) => ({
    id: `geometry/points/ring-${pointRingWidth}`,
    description: 'Rings: the point less an inner circle, the ring a fraction of the radius wide.',
    view: ObliqueView,
    scene: async () => [
      await shapeRepr('points', pointSphere(400, 4), {
        props: { pointStyle: 'ring' as const, pointRingWidth, sizeFactor: 10 },
      }),
    ],
  })),
  {
    id: 'geometry/points/depth-offset',
    description:
      'Two point clouds at the same places: the second moved toward the camera in depth only (pointDepthOffset), drawn over the first where they overlap, as large and where it was.',
    view: ObliqueView,
    scene: async () => [
      await shapeRepr('points', pointSphere(400, 4), {
        colors: [Color(0x999999)],
        props: { pointStyle: 'circle' as const, sizeFactor: 10 },
      }),
      await shapeRepr('points', pointSphere(400, 4), {
        colors: [Color(0xe41a1c)],
        props: { pointStyle: 'circle' as const, sizeFactor: 6, pointDepthOffset: 40 },
      }),
    ],
  },
  {
    id: 'geometry/points/fuzzy',
    view: ObliqueView,
    scene: async () => [
      await shapeRepr('points', pointSphere(400, 4), { props: { pointStyle: 'fuzzy', sizeFactor: 8 } }),
    ],
  },
  {
    id: 'geometry/points/attenuation',
    description: 'Point size attenuated by the view distance.',
    view: ObliqueView,
    scene: async () => [
      await shapeRepr('points', pointSphere(400, 4), {
        props: { pointStyle: 'circle', sizeFactor: 4, pointSizeUnit: 'angstrom' },
      }),
    ],
  },
  {
    id: 'geometry/gaussian-splats/sphere',
    tags: ['smoke'],
    description: 'Flat Gaussian splats on a sphere, turned and of several opacities, blended back to front.',
    view: ObliqueView,
    scene: async () => [await shapeRepr('splats', splatSphere(300, 4, 0.07))],
  },
  {
    id: 'geometry/gaussian-splats/instances',
    description: 'Three instances of the splat sphere, each sorted in its own block of the order.',
    view: ObliqueView,
    scene: async () => [await shapeRepr('splats', splatSphere(200, 2, 0.05), { transforms: rowTransforms(3, 5) })],
  },
  {
    id: 'geometry/gaussian-splats/size-kernel',
    description: 'Splats 1.5 times as large, cut at 2 standard deviations (their edges visible).',
    view: ObliqueView,
    scene: async () => [
      await shapeRepr('splats', splatSphere(300, 4, 0.07), { props: { sizeFactor: 1.5, kernelSize: 2 } }),
    ],
  },
  {
    id: 'geometry/gaussian-splats/view-dependent-color',
    description:
      'Splats with view-dependent color of degree 2 (spherical harmonics of a fixed pattern) over their base color.',
    view: ObliqueView,
    scene: async () => [await shapeRepr('splats', splatSphere(300, 4, 0.07, 2))],
  },
  {
    id: 'geometry/gaussian-splats/sog',
    description:
      'The splat sphere as SOG read in place (version 3): positions, scales, rotations, colors and opacities decoded by the shaders, a palette of view-dependent color of degree 2.',
    view: ObliqueView,
    scene: async (ctx) => [await shapeRepr('splats', splatSphereSog(ctx.graphics, 300, 4, 0.07, 2))],
  },
  {
    id: 'geometry/gaussian-splats/light',
    description:
      'Splats that add light, three channels each through its window and color, a sphere in their middle hiding the light behind it.',
    requires: Impostor,
    view: ObliqueView,
    scene: async () => [
      await shapeRepr('splats', splatHaze(900, 4), {
        props: {
          light: {
            name: 'on',
            params: {
              channels: [
                { window: [0, 0.8], color: Color(0x30ff80) },
                { window: [0.1, 1], color: Color(0x6070ff) },
                { window: [0.2, 0.9], color: Color(0xff8020) },
              ],
            },
          },
        },
      }),
      await shapeRepr('sphere', sphereGrid(1, 1), { size: 1.6 }),
    ],
  },
  {
    id: 'geometry/gaussian-splats/highlight-select',
    description: 'Two splat spheres, the left highlighted, the right selected: outlined where at least half opaque.',
    view: ObliqueView,
    scene: async () => {
      const highlighted = await shapeRepr('splats', splatSphere(200, 2, 0.07), {
        transforms: [Mat4.fromTranslation(Mat4(), Vec3.create(-3, 0, 0))],
      });
      highlighted.mark(EveryLoci, MarkerAction.Highlight);
      const selected = await shapeRepr('splats', splatSphere(200, 2, 0.07), {
        transforms: [Mat4.fromTranslation(Mat4(), Vec3.create(3, 0, 0))],
      });
      selected.mark(EveryLoci, MarkerAction.Select);
      return [highlighted, selected];
    },
  },
  {
    id: 'geometry/gaussian-splats/overpaint-transparency',
    description: 'The splats of groups 0 to 2 overpainted red, of groups 3 to 5 70% transparent (groups of 8).',
    view: ObliqueView,
    scene: async () => {
      const repr = await shapeRepr('splats', splatSphere(300, 4, 0.07));
      const { shape } = repr.getAllLoci()[0] as ShapeGroup.Loci;
      const groups = (from: number, to: number) =>
        ShapeGroup.Loci(shape, [{ ids: OrderedSet.ofRange(from, to), instance: 0 }]);
      repr.setState({
        overpaint: Overpaint('group-loci', [{ loci: groups(0, 2), color: Color(0xff0000), clear: false }]),
        transparency: Transparency('group-loci', [{ loci: groups(3, 5), value: 0.7 }]),
      });
      return [repr];
    },
  },
  {
    id: 'geometry/lines/cages',
    tags: ['smoke'],
    view: ObliqueView,
    scene: async () => [await shapeRepr('lines', lineCages(), { props: { sizeFactor: 3 } })],
  },
  {
    id: 'geometry/lines/strips',
    description:
      'Connected strips of wide lines: the joints of their turns (each line starts where the one before ended).',
    // a fixed camera, not fitted to the bounding sphere: the strips drawn as they are
    camera: {
      target: Vec3.create(0, 0, 0),
      position: Vec3.create(-4, 5, 12),
      up: Vec3.create(0, 1, 0),
      radius: 6,
      radiusMax: 6,
    },
    scene: async () => [await shapeRepr('lines', lineStrips(), { props: { sizeFactor: 8 } })],
  },
  ...[1, 2].map(
    (imageScale): VisualTestCase => ({
      id: `geometry/pixel-sizes/image-scale-${imageScale}`,
      description: `Sizes in CSS pixels in an image ${imageScale === 1 ? 'as large as' : 'twice'} the canvas: a square point 12 pixels high (red) and a line 6 pixels wide (blue), ${imageScale === 1 ? 'as on the canvas' : 'twice as many pixels: the share of the image they take on the canvas'}.`,
      imageScale,
      camera: {
        target: Vec3.create(0, 0, 0),
        position: Vec3.create(0, 0, 20),
        up: Vec3.create(0, 1, 0),
        radius: 5,
        radiusMax: 5,
      },
      scene: async () => [
        await shapeRepr('point', singlePoint(0, 2, 0), {
          colors: [Color(0xe41a1c)],
          props: { pointStyle: 'square', sizeFactor: 12 },
        }),
        await shapeRepr('line', singleLine(Vec3.create(-3, -2, 0), Vec3.create(3, -2, 0)), {
          colors: [Color(0x377eb8)],
          props: { sizeFactor: 6 },
        }),
      ],
      checkImage: (image) => {
        const errors: string[] = [];
        const point = tallestColumn(image, 0, image.height >> 1);
        const line = tallestColumn(image, image.height >> 1, image.height);
        if (Math.abs(point - 12 * imageScale) > 1)
          errors.push(`the point ${point} pixels high, not ${12 * imageScale}`);
        if (Math.abs(line - 6 * imageScale) > 1) errors.push(`the line ${line} pixels wide, not ${6 * imageScale}`);
        return errors;
      },
    }),
  ),
  ...(['perspective', 'orthographic'] as const).map(
    (mode): VisualTestCase => ({
      id: `geometry/pixel-sizes/angstrom-${mode}`,
      description: `Sizes in Å (${mode}, an image twice the canvas): a square point 1 Å high (red) and a line 0.5 Å wide (blue) at 20 Å from the camera, as many pixels as an Å spans there (45°: ${(2 * AngstromPixels).toFixed(1)} in the image).`,
      imageScale: 2,
      canvasProps: { camera: { mode } },
      camera: {
        target: Vec3.create(0, 0, 0),
        position: Vec3.create(0, 0, 20),
        up: Vec3.create(0, 1, 0),
        radius: 5,
        radiusMax: 5,
      },
      scene: async () => [
        await shapeRepr('point', singlePoint(0, 2, 0), {
          colors: [Color(0xe41a1c)],
          props: { pointStyle: 'square', sizeFactor: 1, pointSizeUnit: 'angstrom' },
        }),
        await shapeRepr('line', singleLine(Vec3.create(-3, -2, 0), Vec3.create(3, -2, 0)), {
          colors: [Color(0x377eb8)],
          props: { sizeFactor: 0.5, lineSizeUnit: 'angstrom' },
        }),
      ],
      checkImage: (image) => {
        const errors: string[] = [];
        const point = tallestColumn(image, 0, image.height >> 1);
        const line = tallestColumn(image, image.height >> 1, image.height);
        const [p, l] = [2 * AngstromPixels, AngstromPixels];
        if (Math.abs(point - p) > 1.5) errors.push(`the point ${point} pixels high, not ${p.toFixed(1)}`);
        if (Math.abs(line - l) > 1.5) errors.push(`the line ${line} pixels wide, not ${l.toFixed(1)}`);
        return errors;
      },
    }),
  ),
  {
    id: 'geometry/text/labels',
    tags: ['smoke'],
    description: 'Font atlas is rasterized with a 2D canvas; expect browser/OS dependent snapshots.',
    // two software rasterizers (CI: ANGLE and Dawn on Mesa's Vulkan) round glyph and box edges apart: 141 px of the
    // labels' anti-aliasing and a background box's edge row; a label moved or missing is far more
    tolerance: { maxDiffRatio: 0.004 },
    scene: async () => [await shapeRepr('text', textLabels(textProps), { props: textProps })],
  },
  {
    id: 'geometry/text/tether',
    description: 'Labels with a background and a tether to their position (the tether a quad of four points).',
    scene: async () => {
      const props = { ...textProps, tether: true, attachment: 'bottom-left' as const, tetherLength: 1.5 };
      return [await shapeRepr('text', textLabels(props), { props })];
    },
  },
  {
    id: 'geometry/mesh/isosurface-cpu',
    view: ObliqueView,
    scene: async ({ graphics }) => [
      await volumeRepr(graphics, IsosurfaceRepresentationProvider, blobVolume(32), {
        isoValue: Volume.IsoValue.absolute(0.5),
        tryUseGpu: false,
      }),
    ],
  },
  {
    id: 'geometry/texture-mesh/primitives',
    description: 'Texture mesh built on the CPU (vertex data in float textures), as GPU-computed surfaces are.',
    view: ObliqueView,
    scene: async ({ graphics }) => [await shapeRepr('texture-mesh', textureMeshFromMesh(graphics, meshPrimitives()))],
  },
  {
    id: 'geometry/texture-mesh/draw-indirect',
    description:
      'Half of the texture mesh primitives: an indirect draw of a kernel-written vertex count on WebGPU (`drawCount` covers all vertices), `drawCount` elsewhere.',
    view: ObliqueView,
    scene: async ({ graphics }) => [await halfTextureMeshPrimitives(graphics)],
  },
  {
    id: 'geometry/texture-mesh/isosurface-gpu',
    tags: ['smoke'],
    requires: ['floatRenderTarget', 'multipleRenderTargets'],
    view: ObliqueView,
    scene: async ({ graphics }) => [
      await volumeRepr(graphics, IsosurfaceRepresentationProvider, blobVolume(32), {
        isoValue: Volume.IsoValue.absolute(0.5),
        tryUseGpu: true,
      }),
    ],
  },
  {
    id: 'geometry/texture-mesh/isosurface-levels',
    description:
      'Blobs of 96 cells seen small by the surface of a coarser grid (`lodTolerance`), made by kernels on WebGPU and on ' +
      'the CPU on WebGL2: one level drawn, of the same cells.',
    // the edges of triangles told from other tables
    tolerance: { maxDiffRatio: 0.01 },
    view: { ...ObliqueView, zoom: 0.5 },
    scene: async ({ graphics }) => [
      await volumeRepr(graphics, IsosurfaceRepresentationProvider, blobVolume(96), {
        isoValue: Volume.IsoValue.absolute(0.5),
        lodTolerance: 1,
      }),
    ],
  },
  {
    id: 'geometry/texture-mesh/isosurface-gpu-update',
    description:
      'GPU isosurface updated from iso 0.5 to 0.6: on WebGPU into the capacity of the first extraction, drawn indirectly.',
    requires: ['floatRenderTarget', 'multipleRenderTargets'],
    view: ObliqueView,
    scene: async ({ graphics }) => [await updatedIsosurface(graphics, 0.5, 0.6)],
  },
  {
    id: 'geometry/texture-mesh/isosurface-gpu-update-overflow',
    description:
      'GPU isosurface updated from iso 0.9 to 0.5: on WebGPU beyond the capacity of the first extraction, extracted again.',
    requires: ['floatRenderTarget', 'multipleRenderTargets'],
    view: ObliqueView,
    scene: async ({ graphics }) => [await updatedIsosurface(graphics, 0.9, 0.5)],
  },
  discGroupIdsCase('gpu'),
  discGroupIdsCase('cpu'),
  discGroupIdsCase('dot-sphere'),
  discGroupIdsCase('dot-point'),
  {
    id: 'geometry/mesh/segment-cpu',
    description: 'Volume segmentation (three labeled blobs), a CPU surface per segment.',
    view: ObliqueView,
    scene: async ({ graphics }) => [
      await volumeRepr(graphics, SegmentRepresentationProvider, segmentedBlobVolume(32), {
        segments: [1, 2, 3],
        tryUseGpu: false,
      }),
    ],
  },
  {
    id: 'geometry/texture-mesh/segment-gpu',
    description: 'Volume segmentation (three labeled blobs), a GPU surface per segment (compute kernels on WebGPU).',
    requires: ['floatRenderTarget', 'multipleRenderTargets'],
    view: ObliqueView,
    scene: async ({ graphics }) => [
      await volumeRepr(graphics, SegmentRepresentationProvider, segmentedBlobVolume(32), {
        segments: [1, 2, 3],
        tryUseGpu: true,
      }),
    ],
  },
  {
    id: 'geometry/texture-mesh/isosurface-gpu-negative',
    description: 'GPU isosurface at a negative iso value (winding and normals flipped) of negated blobs.',
    requires: ['floatRenderTarget', 'multipleRenderTargets'],
    view: ObliqueView,
    scene: async ({ graphics }) => [
      await volumeRepr(graphics, IsosurfaceRepresentationProvider, negatedVolume(blobVolume(32)), {
        isoValue: Volume.IsoValue.absolute(-0.5),
        tryUseGpu: true,
      }),
    ],
  },
  {
    id: 'geometry/mesh/grid3d-compute',
    description:
      'Volume computed with `createGrid3dComputeRenderable` (loop bound uniform, define on WebGL1; a kernel on WebGPU), CPU isosurface.',
    view: ObliqueView,
    scene: async ({ graphics }) => [
      await volumeRepr(graphics, IsosurfaceRepresentationProvider, await gpuBlobVolume(graphics, 32, false), {
        isoValue: Volume.IsoValue.absolute(0.5),
        tryUseGpu: false,
      }),
    ],
  },
  {
    id: 'geometry/mesh/grid3d-compute-cumulative',
    description: 'As `grid3d-compute`, accumulated per blob (`tCumulativeSum`).',
    view: ObliqueView,
    scene: async ({ graphics }) => [
      await volumeRepr(graphics, IsosurfaceRepresentationProvider, await gpuBlobVolume(graphics, 32, true), {
        isoValue: Volume.IsoValue.absolute(0.5),
        tryUseGpu: false,
      }),
    ],
  },
  {
    id: 'geometry/mesh/gaussian-surface-cpu',
    view: ObliqueView,
    scene: async ({ graphics }) => [
      await structureRepr(graphics, GaussianSurfaceRepresentationProvider, await helixStructure(24), {
        resolution: 0.5,
        tryUseGpu: false,
      }),
    ],
  },
  ...SmoothedLayers.map(
    (layer): VisualTestCase => ({
      id: `geometry/texture-mesh/gaussian-surface-gpu-smooth-${layer}`,
      description: `GPU gaussian surface with ${layer} on chain A, smoothed on the GPU (compute kernels on WebGPU).`,
      requires: ['gaussianSurfaceGpu'],
      view: ObliqueView,
      // one merged object on WebGPU, two on WebGL (as `gaussian-surface-gpu`)
      bounds: helixSurfaceBounds,
      scene: async ({ graphics }) => [await smoothedLayersRepr(graphics, [layer], true)],
    }),
  ),
  {
    id: 'geometry/texture-mesh/gaussian-surface-gpu-smooth-instances',
    description:
      'GPU layer smoothing on an instanced gaussian surface, a layer on one chain: the grids with the instances the layer does not reach left out are those of every instance drawn.',
    requires: ['gaussianSurfaceGpu'],
    scene: async () => [],
    check: checkSmoothingInstances,
  },
  {
    id: 'geometry/mesh/gaussian-surface-cpu-smooth-layers',
    description:
      'CPU gaussian surface with overpaint, transparency, emissive and substance on chain A, smoothed on the CPU.',
    view: ObliqueView,
    scene: async ({ graphics }) => [await smoothedLayersRepr(graphics, SmoothedLayers, false)],
  },
  {
    id: 'geometry/mesh/gaussian-surface-cpu-smooth-colors',
    description: 'CPU gaussian surface with CPU color smoothing, read from a 2d atlas of the color grid.',
    view: ObliqueView,
    scene: async ({ graphics }) => [
      await structureRepr(
        graphics,
        GaussianSurfaceRepresentationProvider,
        await helixStructure(24),
        {
          resolution: 0.5,
          tryUseGpu: false,
          smoothColors: { name: 'on', params: { resolutionFactor: 2, sampleStride: 3 } },
        },
        { name: 'element-index' },
      ),
    ],
  },
  {
    id: 'geometry/direct-volume/gaussian-volume',
    description:
      'Gaussian density computed on the GPU into a 3d texture (2d atlas without 3d textures), drawn as a direct volume.',
    // with 8-bit density targets the volume is blank
    requires: ['halfFloatRenderTarget'],
    view: ObliqueView,
    scene: async ({ graphics }) => [
      await structureRepr(graphics, GaussianVolumeRepresentationProvider, await helixStructure(24), {
        resolution: 0.5,
      }),
    ],
  },
  {
    id: 'geometry/texture-mesh/gaussian-surface-gpu',
    description:
      'Gaussian density computed on the GPU (`tMinDistanceTex`, 2d or 3d by `dGridTexType`), its isosurface too (compute kernels on WebGPU).',
    requires: ['gaussianSurfaceGpu'],
    view: ObliqueView,
    // the helices' surfaces one merged object on WebGPU (its sphere of the members' spheres), two on WebGL
    bounds: helixSurfaceBounds,
    scene: async ({ graphics }) => [
      await structureRepr(graphics, GaussianSurfaceRepresentationProvider, await helixStructure(24), {
        resolution: 0.5,
        tryUseGpu: true,
      }),
    ],
  },
  ...[2, 3].map(
    (resolution): VisualTestCase => ({
      id: `geometry/texture-mesh/gaussian-surface-gpu-res${resolution}`,
      description: `A Gaussian surface at a coarse resolution (${resolution} Å) of a ball of 6k atoms: on the GPU with compute kernels (WebGPU), on the CPU with WebGL (resolutions above 1): the GPU surface against the CPU's.`,
      requires: ['gaussianSurfaceGpu'],
      view: ObliqueView,
      scene: async ({ graphics }) => [
        await structureRepr(graphics, GaussianSurfaceRepresentationProvider, await globuleStructure(6000), {
          // the resolution as given ('auto' quality chooses one by the structure's size)
          quality: 'custom',
          resolution,
          tryUseGpu: true,
        }),
      ],
    }),
  ),
  ...[false, true].map(
    (whole): VisualTestCase => ({
      id: `geometry/texture-mesh/blob-surface-gpu${whole ? '-structure' : ''}`,
      description: `A blob surface (ellipsoids, blobSize 8) of a ball of ${whole ? '6k atoms, the structure visual' : '12k atoms, a unit (6k atoms) each'}: on the GPU with compute kernels (WebGPU), on the CPU with WebGL: the GPU surface against the CPU's.`,
      view: ObliqueView,
      // the GPU surface's sphere its grid box's, the CPU mesh's its vertices': both framed by the atoms' grown by the
      // blobs' reach beyond them
      bounds: async () =>
        Sphere3D.expand(Sphere3D(), (await globuleStructure(whole ? 6000 : 12000)).boundary.sphere, 6),
      scene: async ({ graphics }) => [
        await structureRepr(graphics, BlobSurfaceRepresentationProvider, await globuleStructure(whole ? 6000 : 12000), {
          blobSize: 8,
          tryUseGpu: true,
          ...(whole ? { visuals: ['structure-blob-surface-mesh'] } : {}),
        }),
      ],
    }),
  ),
  {
    id: 'geometry/texture-mesh/blob-surface-gpu-sh6',
    description:
      'A blob surface (spherical harmonics of degree 6, blobSize 8) of a ball of 6k atoms, the structure visual: on the GPU with compute kernels (WebGPU), on the CPU with WebGL: the GPU surface (the radius from the coefficients) against the one on the CPU (a table of them).',
    view: ObliqueView,
    // as `blob-surface-gpu-structure`, the blobs' reach a quarter more (their largest radius the samples' by 1.25)
    bounds: async () => Sphere3D.expand(Sphere3D(), (await globuleStructure(6000)).boundary.sphere, 8),
    scene: async ({ graphics }) => [
      await structureRepr(graphics, BlobSurfaceRepresentationProvider, await globuleStructure(6000), {
        blobSize: 8,
        tryUseGpu: true,
        visuals: ['structure-blob-surface-mesh'],
        blobShape: { name: 'sphericalHarmonics', params: { degree: 6, regularization: 0.05 } },
      }),
    ],
  },
  {
    id: 'geometry/texture-mesh/gaussian-surface-gpu-smooth-colors',
    description:
      'GPU gaussian surface with GPU color smoothing (`color-accumulate`, `color-normalize`; compute kernels on WebGPU).',
    requires: ['gaussianSurfaceGpu'],
    view: ObliqueView,
    // one merged object on WebGPU, two on WebGL (as `gaussian-surface-gpu`)
    bounds: helixSurfaceBounds,
    scene: async ({ graphics }) => [
      await structureRepr(
        graphics,
        GaussianSurfaceRepresentationProvider,
        await helixStructure(24),
        {
          resolution: 0.5,
          tryUseGpu: true,
          smoothColors: { name: 'on', params: { resolutionFactor: 2, sampleStride: 3 } },
        },
        { name: 'element-index' },
      ),
    ],
  },
  {
    id: 'geometry/mesh/molecular-surface-cpu',
    description: 'The exact molecular surface field (SES) and its marching cubes on the CPU.',
    view: ObliqueView,
    scene: async ({ graphics }) => [
      await structureRepr(graphics, MolecularSurfaceRepresentationProvider, await helixStructure(24), {
        quality: 'custom',
        resolution: 0.5,
        tryUseGpu: false,
      }),
    ],
  },
  {
    id: 'geometry/texture-mesh/molecular-surface-gpu',
    description:
      'The exact molecular surface field with compute kernels (`ses-*`) and its isosurface by the compute marching cubes on WebGPU; on the CPU with WebGL: the GPU surface against the CPU one.',
    view: ObliqueView,
    // the GPU surface's bounding sphere is the atoms' grown by the largest radius, the CPU mesh's the tight one of its
    // vertices: the camera fitted to each frames them a third of a pixel apart (the fields and triangles are the same,
    // checked on Dawn: webgpu-molecular-surface*.test.ts)
    tolerance: { maxDiffRatio: 0.01 },
    scene: async ({ graphics }) => [
      await structureRepr(graphics, MolecularSurfaceRepresentationProvider, await helixStructure(24), {
        quality: 'custom',
        resolution: 0.5,
        tryUseGpu: true,
      }),
    ],
  },
  {
    id: 'geometry/texture-mesh/molecular-surface-gpu-smooth-colors',
    description: 'As `molecular-surface-gpu`, the colors smoothed (on the GPU with WebGPU).',
    view: ObliqueView,
    // as `molecular-surface-gpu`
    tolerance: { maxDiffRatio: 0.01 },
    scene: async ({ graphics }) => [
      await structureRepr(
        graphics,
        MolecularSurfaceRepresentationProvider,
        await helixStructure(24),
        {
          quality: 'custom',
          resolution: 0.5,
          tryUseGpu: true,
          smoothColors: { name: 'on', params: { resolutionFactor: 2, sampleStride: 3 } },
        },
        { name: 'element-index' },
      ),
    ],
  },
  {
    id: 'geometry/lines/molecular-surface-wireframe-gpu',
    description:
      'The molecular surface wireframe: the lines of the compute marching cubes on the GPU field (WebGPU, drawn from the vertex arena); the CPU lines with WebGL.',
    view: ObliqueView,
    // the GPU lines' sphere the atoms' grown, the CPU lines' that of their vertices: one sphere fitted for both (the
    // lines the same, checked on Dawn: webgpu-molecular-surface-path.test.ts)
    bounds: helixSurfaceBounds,
    scene: async ({ graphics }) => [
      await structureRepr(graphics, MolecularSurfaceRepresentationProvider, await helixStructure(24), {
        quality: 'custom',
        resolution: 0.5,
        tryUseGpu: true,
        visuals: ['molecular-surface-wireframe'],
      }),
    ],
  },
  {
    id: 'geometry/lines/gaussian-surface-wireframe-gpu',
    description:
      'The Gaussian surface wireframe: the lines of the compute marching cubes on the GPU density (WebGPU, drawn from the vertex arena); the CPU lines with WebGL.',
    view: ObliqueView,
    // as `molecular-surface-wireframe-gpu`; the GPU density in fp16: the lines' ends a fraction of a pixel apart (the
    // same lines, checked on Dawn: webgpu-gaussian-surface-path.test.ts)
    bounds: helixSurfaceBounds,
    tolerance: { maxDiffRatio: 0.005 },
    scene: async ({ graphics }) => [
      await structureRepr(graphics, GaussianSurfaceRepresentationProvider, await helixStructure(24), {
        resolution: 0.5,
        tryUseGpu: true,
        visuals: ['gaussian-surface-wireframe'],
      }),
    ],
  },
  {
    id: 'geometry/lines/isosurface-wireframe-gpu',
    description:
      'A volume isosurface wireframe: the lines of the compute marching cubes on the volume values (WebGPU, drawn from the vertex arena); the CPU lines with WebGL.',
    view: ObliqueView,
    // the GPU lines' sphere the grid's, the CPU lines' that of their vertices: the grid's fitted for both
    bounds: () => Grid.getBoundingSphere(blobVolume(32).grid),
    scene: async ({ graphics }) => [
      await volumeRepr(graphics, IsosurfaceRepresentationProvider, blobVolume(32), {
        isoValue: Volume.IsoValue.absolute(0.5),
        tryUseGpu: true,
        visuals: ['wireframe'],
      }),
    ],
  },
  {
    id: 'geometry/direct-volume/blobs',
    tags: ['smoke'],
    view: ObliqueView,
    scene: async ({ graphics }) => [await volumeRepr(graphics, DirectVolumeRepresentationProvider, blobVolume(32), {})],
  },
  {
    id: 'geometry/direct-volume/blobs-full-resolution',
    description:
      'As blobs at the full resolution (`volumeResolutionScale` 1): the volume drawn by the scene passes, not upsampled.',
    view: ObliqueView,
    canvasProps: { volumeResolutionScale: 1 },
    scene: async ({ graphics }) => [await volumeRepr(graphics, DirectVolumeRepresentationProvider, blobVolume(32), {})],
  },
  {
    id: 'geometry/direct-volume/opaque-edges',
    description:
      'Blobs with an opaque isosurface inside: the rays stop at its depth, and the half-resolution volume is upsampled ' +
      'by the depth at its edges.',
    view: ObliqueView,
    scene: async ({ graphics }) => {
      const volume = blobVolume(32);
      return [
        await volumeRepr(graphics, IsosurfaceRepresentationProvider, volume, {
          isoValue: Volume.IsoValue.absolute(1.15),
        }),
        await volumeRepr(graphics, DirectVolumeRepresentationProvider, volume, {}),
      ];
    },
  },
  {
    id: 'geometry/direct-volume/opaque-transfer',
    description:
      'A transfer function reaching 1: rays opaque after one sample, in the default WBOIT mode (which draws direct ' +
      'volumes also where they are opaque: they have no opaque pass).',
    contextProps: { transparency: 'wboit' },
    requires: ['wboit'],
    view: ObliqueView,
    scene: async ({ graphics }) => [
      await volumeRepr(graphics, DirectVolumeRepresentationProvider, blobVolume(48), {
        controlPoints: [Vec2.create(0.3, 0), Vec2.create(0.35, 1), Vec2.create(1, 1)],
      }),
    ],
  },
  {
    id: 'geometry/direct-volume/narrow-peak',
    description:
      'A narrow transfer peak (as the sharp-surface presets) at one step per cell: pre-integration (on by default) ' +
      'draws the shell where rays cross the peak, not only where a sample lands on it.',
    view: ObliqueView,
    scene: async ({ graphics }) => [
      await volumeRepr(graphics, DirectVolumeRepresentationProvider, blobVolume(48), {
        stepsPerCell: 1,
        controlPoints: [Vec2.create(0.494, 0), Vec2.create(0.5, 0.6), Vec2.create(0.506, 0)],
      }),
    ],
  },
  {
    id: 'geometry/direct-volume/bricks',
    description: 'A narrow transfer function at high values: the rays skip most bricks (`createVolumeBrickRange`).',
    view: ObliqueView,
    scene: async ({ graphics }) => [
      await volumeRepr(graphics, DirectVolumeRepresentationProvider, blobVolume(48), {
        controlPoints: [Vec2.create(0.7, 0), Vec2.create(0.75, 0.3), Vec2.create(0.85, 0.3), Vec2.create(0.9, 0)],
      }),
    ],
  },
  {
    id: 'geometry/direct-volume/levels',
    description:
      'Blobs of 160 cells seen small: several cells a pixel, drawn by the coarser levels made on the GPU ' +
      '(`direct-volume-levels.ts`), by their distance.',
    view: { ...ObliqueView, zoom: 0.3 },
    scene: async ({ graphics }) => [
      await volumeRepr(graphics, DirectVolumeRepresentationProvider, blobVolume(160), {}),
    ],
  },
  {
    id: 'geometry/image/slice',
    scene: async ({ graphics }) => [
      await volumeRepr(graphics, SliceRepresentationProvider, blobVolume(32), {
        dimension: { name: 'relativeZ', params: 0.5 },
      }),
    ],
  },
];
