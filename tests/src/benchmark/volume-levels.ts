/**
 * Copyright (c) 2026-2027 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import {
  countGridArea,
  createCoarserGrid,
  type GridAreaRange,
  getGridLevels,
} from '@molstar/core/math/geometry/grid-levels';
import { measureGridRegion } from '@molstar/core/math/geometry/grid-region';
import { Box3D } from '@molstar/core/math/geometry';
import { Mat3, Mat4, Quat, Vec3 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util/value-cell';
import { ColorNames } from '@molstar/core/util/color/names';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { DirectVolume } from '@molstar/graphics/geo/geometry/direct-volume/direct-volume';
import { createDirectVolumeLevels } from '@molstar/graphics/gl/renderable/direct-volume-levels';
import { computeGridLevels, isGridLevelsComputeSupported } from '@molstar/graphics/gl/compute/grid-levels';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { ParticleTargetRepresentationParams } from '@molstar/graphics/repr/particles/representation/target/common';
import { ParticleTargetRepresentationProvider } from '@molstar/graphics/repr/particles/representation/target/representation';
import type { Representation } from '@molstar/graphics/repr/representation';
import { DirectVolumeRepresentationProvider } from '@molstar/graphics/repr/volume/direct-volume';
import { DotRepresentationProvider } from '@molstar/graphics/repr/volume/dot';
import { IsosurfaceRepresentationProvider } from '@molstar/graphics/repr/volume/isosurface';
import { Theme } from '@molstar/graphics/theme/theme';
import { parse as parseCcp4 } from '@molstar/io/reader/ccp4/parser';
import { volumeFromCcp4 } from '@molstar/model/formats/volume/ccp4';
import { Particle, type ParticleList, type ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { Structure, StructureSymmetry } from '@molstar/model/model/structure';
import { Grid, Volume } from '@molstar/model/model/volume';
import { volumeRepr } from '../visual/scenes/volume.js';
import { type BenchmarkCase, type PathRun, StageTimer, withGpuPasses } from './framework.js';
import { fetchBenchmarkFile, getBenchmarkEntry, LargeSize, type RenderInput, renderCase } from './render.js';
import { getThemeRegistries } from './structures.js';

const maps = new Map<string, Promise<Volume>>();
/** A CCP4 map of `.benchmark/` */
const getBenchmarkMap = (file: string) => {
  let map = maps.get(file);
  if (!map) {
    map = (async () => {
      const parsed = await parseCcp4(await fetchBenchmarkFile(file), file).run();
      if (parsed.isError) throw new Error(parsed.message);
      return volumeFromCcp4(parsed.result, { label: file }).run();
    })();
    maps.set(file, map);
  }
  return map;
};

/** the contour its authors give for the ribosome's map (EMD-13412), 4.45 sigma */
const RibosomeIso = Volume.IsoValue.absolute(0.7);
const RibosomeMap = 'emd_13412.map';
const LargeMap = '4v5a.ccp4';

/** The center of a map's box, what a copy of it turns about */
function getMapCenter(volume: Volume) {
  const [x, y, z] = volume.grid.cells.space.dimensions;
  const t = Grid.getGridToCartesianTransform(volume.grid);
  return Vec3.transformMat4(Vec3(), Vec3.create((x - 1) / 2, (y - 1) / 2, (z - 1) / 2), t);
}

/** the target's instances put at the particles by its center (a map's box starts at the origin) */
function createList(target: ParticleTarget, coordinates: Float32Array, rotations: Float32Array): ParticleList {
  return Particle.create({ coordinates, rotations, targetMapping: new Map([[0, target]]) });
}

/** Å a voxel of the tomogram, what the ribosomes' places are in */
const PlaceScale = 6.802;

/** The 353 places of ribosomes in the tomogram TS_01 of CryoET Data Portal's dataset 10003 (Å) */
async function getRibosomePlaces() {
  const text = new TextDecoder().decode(await fetchBenchmarkFile('ts01-ribosomes.ndjson'));
  const points = text
    .split('\n')
    .filter((line) => line.trim())
    .map(
      (line) => JSON.parse(line) as { location: { x: number; y: number; z: number }; xyz_rotation_matrix: number[][] },
    );
  const coordinates = new Float32Array(points.length * 3);
  const rotations = new Float32Array(points.length * 4);
  points.forEach(({ location: l, xyz_rotation_matrix: m }, i) => {
    coordinates.set([l.x * PlaceScale, l.y * PlaceScale, l.z * PlaceScale], i * 3);
    const [a, b, c] = m;
    const r = Mat3.create(a[0], b[0], c[0], a[1], b[1], c[1], a[2], b[2], c[2]);
    Quat.toArray(Quat.normalize(Quat(), Quat.fromMat3(Quat(), r)), rotations, i * 4);
  });
  return { coordinates, rotations };
}

/** `n`³ places, 320 Å apart, each turned otherwise */
function getGridPlaces(n: number) {
  const coordinates = new Float32Array(n * n * n * 3);
  const rotations = new Float32Array(n * n * n * 4);
  const q = Quat();
  for (let i = 0; i < n * n * n; ++i) {
    coordinates.set([(i % n) * 320, (Math.floor(i / n) % n) * 320, Math.floor(i / (n * n)) * 320], i * 3);
    // golden-ratio steps about and along the axes: spread evenly, the same in every run
    const u = (i * 0.618034) % 1;
    const v = (i * 0.754878) % 1;
    const w = (i * 0.56984) % 1;
    const s = Math.sqrt(1 - u);
    const t = Math.sqrt(u);
    Quat.set(
      q,
      s * Math.sin(2 * Math.PI * v),
      s * Math.cos(2 * Math.PI * v),
      t * Math.sin(2 * Math.PI * w),
      t * Math.cos(2 * Math.PI * w),
    );
    Quat.toArray(q, rotations, i * 4);
  }
  return { coordinates, rotations };
}

async function targetsRepr(graphics: GraphicsContext, list: ParticleList, props: { [k: string]: unknown }) {
  const registries = getThemeRegistries();
  const provider = ParticleTargetRepresentationProvider;
  const repr = provider.factory({ graphics, ...registries }, provider.getParams);
  repr.setTheme(
    Theme.create(
      registries,
      { particles: list },
      { colorTheme: { name: 'uniform', params: {} }, sizeTheme: { name: 'uniform', params: {} } },
    ),
  );
  const defaults = PD.getDefaultValues(ParticleTargetRepresentationParams) as { [k: string]: any };
  const merged: { [k: string]: unknown } = { ...defaults, gpuCulling: true };
  for (const [k, v] of Object.entries(props)) {
    merged[k] = v !== null && typeof v === 'object' ? { ...defaults[k], ...v } : v;
  }
  await repr.createOrUpdate(merged as never, list).run();
  return repr as unknown as Representation.Any;
}

/** the views of one map: `zoom` as a fraction of the distance at which all of it is seen */
const MapViews = [
  ['near', 0.3],
  ['whole', 1],
  ['far', 6],
] as const;

const IsosurfaceMapCases: BenchmarkCase<RenderInput>[] = MapViews.flatMap(([view, zoom]) =>
  // the default, no levels, and coarser grids a pixel off at most
  [0, 1].map((lodTolerance) =>
    renderCase(
      `volume-levels/isosurface-4v5a-${view}${lodTolerance === 0 ? '' : `-tolerance-${lodTolerance}`}`,
      `4v5a's map (13.2 M points) as an isosurface at 2 sigma, ${lodTolerance === 0 ? 'no levels' : `levels ${lodTolerance} pixel off at most`}, ${view} (${zoom} of the distance), rotating, 2560x1440`,
      async () => {
        const v = await getBenchmarkMap(LargeMap);
        return {
          size: LargeSize,
          zoom,
          rotate: true,
          byteNotes: true,
          scene: async (g) => [
            await volumeRepr(g, IsosurfaceRepresentationProvider, v, {
              isoValue: Volume.IsoValue.relative(2),
              lodTolerance,
            }),
          ],
        };
      },
    ),
  ),
);

const DotMapCases: BenchmarkCase<RenderInput>[] = MapViews.flatMap(([view, zoom]) =>
  // all dots, and levels by their size
  [0, 3].map((lodPixelSize) =>
    renderCase(
      `volume-levels/dots-4v5a-${view}${lodPixelSize === 0 ? '' : `-pixels-${lodPixelSize}`}`,
      `4v5a's map (13.2 M points) as dots at 2 sigma, ${lodPixelSize === 0 ? 'no levels' : `levels of ${lodPixelSize} pixels`}, ${view} (${zoom} of the distance), rotating, 2560x1440`,
      async () => {
        const v = await getBenchmarkMap(LargeMap);
        return {
          size: LargeSize,
          zoom,
          rotate: true,
          byteNotes: true,
          scene: async (g) => [
            await volumeRepr(g, DotRepresentationProvider, v, {
              isoValue: Volume.IsoValue.relative(2),
              visuals: ['sphere'],
              lodPixelSize,
            }),
          ],
        };
      },
    ),
  ),
);

/** with one where the grid blends into its first level, both read: what levels cost most */
const DirectVolumeViews = [...MapViews, ['between', 4]] as const;

const DirectVolumeMapCases: BenchmarkCase<RenderInput>[] = (
  [
    ['ribosome', RibosomeMap, "the ribosome's map (256³ points)"],
    ['4v5a', LargeMap, "4v5a's map (13.2 M points)"],
  ] as const
).flatMap(([name, file, description]) =>
  DirectVolumeViews.flatMap(([view, zoom]) =>
    // the default tolerance, no levels, what coarser ones save
    [1, 0, 3].map((lodTolerance) =>
      renderCase(
        `volume-levels/direct-volume-${name}-${view}${lodTolerance === 1 ? '' : `-tolerance-${lodTolerance}`}`,
        `${description} as a direct volume, the default ramp, cells of at most ${lodTolerance} pixels, ${view} (${zoom} of the distance), rotating, 2560x1440`,
        async () => {
          const v = await getBenchmarkMap(file);
          return {
            size: LargeSize,
            zoom,
            rotate: true,
            byteNotes: true,
            scene: async (g) => {
              const { controlPoints } = PD.getDefaultValues(
                DirectVolumeRepresentationProvider.getParams(getThemeRegistries(), v),
              );
              return [await volumeRepr(g, DirectVolumeRepresentationProvider, v, { controlPoints, lodTolerance })];
            },
          };
        },
      ),
    ),
  ),
);

/**
 * many copies: the map's isosurface, and as many of a ribosome's structure (4v5a's assembly 1) as a surface. Never the
 * grid without levels (`lodTolerance` 0): a full mesh a copy, over a hundred billion triangles a frame, can hang the GPU
 */
const CopyCases: BenchmarkCase<RenderInput>[] = (
  [
    ['places', '353 places in the tomogram', getRibosomePlaces, {}],
    ['grid-47', '103823 places on a grid', async () => getGridPlaces(47), {}],
    ['grid-47-store', '103823 places on a grid, on the page store', async () => getGridPlaces(47), { pageStore: 'on' }],
  ] as const
).flatMap(([places, where, getPlaces, props]) =>
  ([1, 0.3] as const).flatMap((zoom) => {
    const suffix = zoom === 1 ? '' : '-zoom';
    const view = `${zoom === 1 ? 'whole' : 'from 0.3 of the distance'}, rotating, 2560x1440`;
    // so many that the GPU is at its full clock: a run of a few light frames is timed at a lower one, times apart
    const frames = places === 'places' ? 100 : 30;
    const input = { size: LargeSize, zoom, rotate: true, frames, byteNotes: true, objectNotes: true };
    return [
      ...(['isosurface', 'dot'] as const).map((type) =>
        renderCase(
          `volume-levels/copies-${places}-${type === 'dot' ? 'volume-dots' : 'volume'}${suffix}`,
          `the ribosome's map as ${type === 'dot' ? 'dots' : 'an isosurface'} at its ${where}, ${view}`,
          async () => {
            const volume = await getBenchmarkMap(RibosomeMap);
            const { coordinates, rotations } = await getPlaces();
            const list = createList({ kind: 'volume', volume: centered(volume) }, coordinates, rotations);
            return {
              ...input,
              scene: async (g) => [await targetsRepr(g, list, { volume: { type, isoValue: RibosomeIso }, ...props })],
            };
          },
        ),
      ),
      renderCase(
        `volume-levels/copies-${places}-structure${suffix}`,
        `a ribosome's structure as a Gaussian surface at its ${where}, ${view}`,
        async () => {
          const structure = await getRibosome();
          const { coordinates, rotations } = await getPlaces();
          const list = createList({ kind: 'structure', structure }, coordinates, rotations);
          return {
            ...input,
            scene: async (g) => [await targetsRepr(g, list, { structure: { type: 'gaussian-surface' }, ...props })],
          };
        },
      ),
      // the page store is WebGPU's
    ].map((c) => ('pageStore' in props ? { ...c, paths: { webgpu: c.paths.webgpu } } : c));
  }),
);

type LevelsInput = { readonly data: Float32Array; readonly dim: Vec3; readonly strides: Vec3; range: GridAreaRange };

/** a grid of `n`³ values, waves of a mean 0 */
function createWaves(n: number): LevelsInput {
  const data = new Float32Array(n * n * n);
  const wave = Float32Array.from({ length: n }, (_, i) => Math.sin(i * 0.21));
  let o = 0;
  for (let z = 0; z < n; ++z) {
    for (let y = 0; y < n; ++y) for (let x = 0; x < n; ++x) data[o++] = wave[x] + wave[y] * wave[z];
  }
  return {
    data,
    dim: Vec3.create(n, n, n),
    strides: Vec3.create(1, n, n * n),
    range: { mean: 0, sigma: 0.87, below: false },
  };
}

/** What a volume's first copies wait for: the region of its octahedron, then its levels with their counts */
const LevelCases: BenchmarkCase<LevelsInput>[] = [128, 256, 512].map((n) => ({
  id: `volume-levels/make-${n}`,
  description: `the coarser grids of ${n}³ values, each with its counts by value, and the region a value encloses (CPU)`,
  setup: () => createWaves(n),
  paths: {
    cpu: async (_, { data, dim, strides, range }) => {
      const timer = new StageTimer();
      measureGridRegion(data, dim, strides, 1, false, Mat4.identity());
      timer.cpuStage('region');
      let from = { data, dim: dim as ArrayLike<number>, strides: strides as ArrayLike<number> };
      const levels = getGridLevels(dim, false);
      for (let i = 0; i < levels.length; ++i) {
        countGridArea(from.data, from.dim, from.strides, false, range);
        if (i === levels.length - 1) break;
        const next = levels[i + 1].dim;
        const coarser = createCoarserGrid(from.data, from.dim, from.strides, next, false);
        from = { data: coarser, dim: next, strides: [1, next[0], next[0] * next[1]] };
      }
      timer.cpuStage('levels');
      return { stages: timer.stages, triangles: 0 };
    },
    webgpu: async (graphics, { data, dim, strides, range }) => {
      if (!isGridLevelsComputeSupported(graphics)) return 'no compute kernels';
      const { compute } = graphics;
      const timer = new StageTimer(graphics);
      const buffer = compute.createBuffer(data.byteLength, 'values');
      buffer.write(data);
      await timer.stage('upload');
      const { result, gpuPasses } = await withGpuPasses(graphics, () =>
        computeGridLevels(compute, { buffer, dim, strides }, getGridLevels(dim, false), false, range),
      );
      await timer.stage('levels');
      const bytes = result.byteCount;
      result.destroy();
      buffer.destroy();
      return { stages: timer.stages, triangles: 0, bytes, gpuPasses };
    },
  },
}));

/** `createWaves` as the bytes of a grid's texture */
function createWaveBytes(n: number) {
  const wave = Float32Array.from({ length: n }, (_, i) => 64 * Math.sin(i * 0.21));
  const array = new Uint8Array(n * n * n);
  let o = 0;
  for (let z = 0; z < n; ++z) {
    for (let y = 0; y < n; ++y) {
      const v = 128 + (wave[y] * wave[z]) / 64;
      for (let x = 0; x < n; ++x) array[o++] = wave[x] + v;
    }
  }
  return { array, dim: Vec3.create(n, n, n) };
}
type WaveBytes = ReturnType<typeof createWaveBytes> & { readonly byValue: boolean };

/** the levels of a direct volume, made for a view, of its colors too where it is colored `byValue` (as by default) */
async function makeDirectVolumeLevels(
  graphics: GraphicsContext,
  { array, dim, byValue }: WaveBytes,
): Promise<PathRun | string> {
  if (!graphics.capabilities.texture3d) return 'no 3d textures';
  const texture = graphics.resources.texture('volume-uint8', 'r', 'ubyte', 'linear');
  texture.load({ array, width: dim[0], height: dim[1], depth: dim[2] });
  const stats = { min: 0, max: 1, mean: 0.5, sigma: 0.2 };
  const box = Box3D.create(Vec3(), dim);
  const [one, axes] = [Vec3.create(1, 1, 1), Vec3.create(2, 1, 0)];
  const toCartesian = Mat4.fromScaling(Mat4(), dim);
  const grid = Mat4.identity();
  const volume = DirectVolume.create(box, dim, grid, toCartesian, one, texture, stats, false, axes, 'byte');
  const values = DirectVolume.Utils.createValuesSimple(volume, {}, ColorNames.white, 1);
  if (byValue) {
    ValueCell.update(values.dColorType, 'direct');
    ValueCell.update(values.dUsePalette, true);
  }
  const levels = createDirectVolumeLevels(graphics, values, ValueCell.create(false as boolean));
  try {
    // far enough to want them
    const camera = new Camera({ position: Vec3.create(0, 0, 20 * dim[2]), radius: dim[0], radiusMax: 40 * dim[0] });
    camera.update();
    const make = () => levels.prepare(camera, Mat4.identity(), 1, true).isMade;
    // (made already where their program is there from a run before)
    make();
    await graphics.resources.pending.whenReady();
    values.tTransferTex.ref.value.array[200] ^= 1;
    const timer = new StageTimer(graphics);
    await timer.stage('start');
    const { result, gpuPasses } = await withGpuPasses(graphics, async () => {
      const isMade = make();
      timer.cpuStage('levels, CPU');
      await timer.stage('levels');
      return isMade;
    });
    if (!result) return 'not made';
    return { stages: timer.stages.slice(1), triangles: 0, bytes: levels.getByteCount(), gpuPasses };
  } finally {
    levels.destroy();
    texture.destroy();
  }
}

const DirectVolumeLevelCases: BenchmarkCase<WaveBytes>[] = [128, 256, 512].flatMap((n) =>
  [false, true].map((byValue) => ({
    id: `volume-levels/direct-volume-make-${n}${byValue ? '-by-value' : ''}`,
    description:
      `the levels of a direct volume of ${n}³ cells, as made for a view and again for a new transfer function` +
      (byValue ? ', with their colors' : ''),
    setup: () => ({ ...createWaveBytes(n), byValue }),
    paths: { webgl: makeDirectVolumeLevels, webgpu: makeDirectVolumeLevels },
  })),
);

let ribosome: Promise<Structure> | undefined;
/** one of 4v5a's two ribosomes (its assembly 1) about the origin */
const getRibosome = () =>
  (ribosome ??= (async () => {
    const entry = await getBenchmarkEntry('4v5a.bcif');
    const assembly = await StructureSymmetry.buildAssembly(entry, '1').run();
    const center = Vec3.negate(Vec3(), assembly.boundary.sphere.center);
    return Structure.transform(assembly, Mat4.fromTranslation(Mat4(), center));
  })());

/** `volume` about the origin: a particle's place its center */
function centered(volume: Volume): Volume {
  const center = Vec3.negate(Vec3(), getMapCenter(volume));
  const matrix = Mat4.mul(Mat4(), Mat4.fromTranslation(Mat4(), center), Grid.getGridToCartesianTransform(volume.grid));
  return { ...volume, grid: { ...volume.grid, transform: { kind: 'matrix', matrix } } };
}

/**
 * Volumes by distance, and many copies of one as a particle list's target beside as many of a structure's surface (on
 * demand: `--filter 'volume-levels/*'`). In `.benchmark/`: `4v5a.ccp4` (its 2Fo-Fc map) and `4v5a.bcif`,
 * `emd_13412.map` (EMD-13412, unpacked) and `ts01-ribosomes.ndjson` (the oriented points of the ribosomes in TS_01 of
 * CryoET Data Portal's dataset 10003)
 */
export const VolumeLevelsCases: BenchmarkCase<any>[] = [
  ...IsosurfaceMapCases,
  ...DotMapCases,
  ...DirectVolumeMapCases,
  ...CopyCases,
  ...LevelCases,
  ...DirectVolumeLevelCases,
];
