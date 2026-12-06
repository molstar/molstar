/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import {
  computeMarchingCubesLines,
  computeMarchingCubesMesh,
} from '@molstar/graphics/geo/util/marching-cubes/algorithm';
import {
  getIsosurfaceKernels,
  getPrimitiveVertices,
  type IsosurfacePrimitive,
  isComputeIsosurfaceSupported,
} from '@molstar/graphics/gl/compute/marching-cubes/compute';
import {
  extractArenaIsosurface,
  destroyArenaAllocation,
  getPageByteCount,
} from '@molstar/graphics/gl/compute/marching-cubes/arena';
import {
  computeMolecularSurfaceField,
  isComputeMolecularSurfaceSupported,
  MolecularSurfaceKernels,
} from '@molstar/graphics/gl/compute/molecular-surface';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { getMergedMembers, isMergedRenderObject } from '@molstar/graphics/gl/render-object';
import { ArenaSurface } from '@molstar/graphics/geo/geometry/arena-surface';
import { MolecularSurfaceMeshParams } from '@molstar/graphics/repr/structure/visual/molecular-surface-mesh';
import {
  computeStructureMolecularSurface,
  getStructureMolecularSurfaceComputeInput,
} from '@molstar/graphics/repr/structure/visual/util/molecular-surface';
import type { SizeTheme } from '@molstar/graphics/theme/size';
import type { Structure } from '@molstar/model/model/structure';
import { Coordinates, type Frame, Time } from '@molstar/model/model/structure/coordinates';
import { Model } from '@molstar/model/model/structure/model';
import type { Representation } from '@molstar/graphics/repr/representation';
import { MolecularSurfaceRepresentationProvider } from '@molstar/graphics/repr/structure/representation/molecular-surface';
import { GaussianSurfaceRepresentationProvider } from '@molstar/graphics/repr/structure/representation/gaussian-surface';
import { Theme } from '@molstar/graphics/theme/theme';
import { getBenchmarkEntry } from './render.js';
import {
  type BenchmarkCase,
  extractIsosurfaceSized,
  keepUntilCaseEnd,
  type PathRun,
  StageTimer,
  withGpuPasses,
} from './framework.js';
import {
  chainGrid,
  exampleStructure,
  getPhysicalSizeTheme,
  getThemeRegistries,
  globuleStructure,
} from './structures.js';

type MolecularSurfaceInput = {
  structure: Structure;
  sizeTheme: SizeTheme<any>;
  props: PD.Values<typeof MolecularSurfaceMeshParams>;
};

/**
 * The structure molecular surface mesh visual: the exact field on the CPU, then CPU marching cubes; of the wireframe
 * (`primitive` `'lines'`) the lines (counted as `triangles`)
 */
function cpuPath(primitive: IsosurfacePrimitive) {
  return async (_: GraphicsContext, { structure, sizeTheme, props }: MolecularSurfaceInput): Promise<PathRun> => {
    const timer = new StageTimer();
    // banded, as the visual's (`bricks`)
    const { field, idField, bricks } = await computeStructureMolecularSurface(structure, sizeTheme, props, {
      bricks: true,
    }).run();
    await timer.stage('field');
    const params = { isoLevel: props.probeRadius, scalarField: field, idField, bricks };
    if (primitive === 'lines') {
      const lines = await computeMarchingCubesLines(params).run();
      await timer.stage('marching cubes');
      return { stages: timer.stages, triangles: lines.lineCount, bytes: lines.lineData.ref.value.array.byteLength };
    }
    const mesh = await computeMarchingCubesMesh(params).run();
    await timer.stage('marching cubes');
    const bytes =
      mesh.vertexBuffer.ref.value.byteLength +
      mesh.indexBuffer.ref.value.byteLength +
      mesh.normalBuffer.ref.value.byteLength +
      mesh.groupBuffer.ref.value.byteLength;
    return { stages: timer.stages, triangles: mesh.triangleCount, bytes };
  };
}

const benchmarkKeys = new WeakMap<Structure, Map<number, object>>();
function getBenchmarkKey(structure: Structure, resolution: number) {
  let keys = benchmarkKeys.get(structure);
  if (!keys) benchmarkKeys.set(structure, (keys = new Map()));
  let key = keys.get(resolution);
  if (!key) keys.set(resolution, (key = {}));
  return key;
}

/**
 * As the representation: the field with compute kernels in the band's bricks, then marching cubes on them into the
 * vertex arena (sized by the last run's counts, `extractIsosurfaceSized`), until the count is read; a field short of
 * brick slots (the first of a structure) computed again. Of the wireframe (`primitive` `'lines'`) the lines (counted
 * as `triangles`)
 */
const webgpuPath =
  (primitive: IsosurfacePrimitive) =>
  async (graphics: GraphicsContext, caseInput: MolecularSurfaceInput): Promise<PathRun | string> => {
    const { structure, sizeTheme, props } = caseInput;
    const { compute } = graphics;
    if (!isComputeIsosurfaceSupported(graphics) || !isComputeMolecularSurfaceSupported(compute)) {
      return 'needs compute shaders';
    }
    await compute.prepareKernels([...MolecularSurfaceKernels, ...getIsosurfaceKernels({ kind: 'bricks' }, primitive)]);
    const timer = new StageTimer(graphics);
    const input = getStructureMolecularSurfaceComputeInput(structure, sizeTheme, props);
    timer.cpuStage('atoms cpu');
    // as a visual's: kept across the runs of a case (its structure and resolution)
    const key = getBenchmarkKey(structure, props.resolution);
    const extract = async () => {
      const fieldRun = await withGpuPasses(graphics, async () =>
        computeMolecularSurfaceField(compute, input.atoms, input.grid, props.probeRadius, undefined, {
          key,
          bricks: true,
        }),
      );
      if (!fieldRun.result.ok) return fieldRun.result.reason;
      const b = fieldRun.result.bricks!;
      const mcRun = await withGpuPasses(graphics, () =>
        extractIsosurfaceSized(compute, caseInput, primitive, (estimate, reservation) =>
          extractArenaIsosurface(
            compute,
            { kind: 'bricks', ...b } as const,
            input.grid.dim,
            0,
            input.transform,
            false,
            undefined,
            estimate,
            undefined,
            reservation,
            primitive,
          ),
        ),
      );
      const surface = mcRun.result;
      if (typeof surface === 'string') return surface;
      return { fieldRun, mcRun: { ...mcRun, result: surface }, complete: (await fieldRun.result.check).complete };
    };
    let run = await extract();
    if (typeof run === 'string') return run;
    if (!run.complete) {
      destroyArenaAllocation(compute, run.mcRun.result.surface);
      run = await extract();
      if (typeof run === 'string') return run;
    }
    const { fieldRun, mcRun } = run;
    const { count, pages } = mcRun.result;
    await timer.stage('field and marching cubes');
    const bytes = getPageByteCount(pages);
    destroyArenaAllocation(compute, mcRun.result.surface);
    const gpuPasses = fieldRun.gpuPasses && {
      ...Object.fromEntries(Object.entries(fieldRun.gpuPasses).map(([k, v]) => [`field: ${k}`, v])),
      ...Object.fromEntries(Object.entries(mcRun.gpuPasses ?? {}).map(([k, v]) => [`marching cubes: ${k}`, v])),
    };
    return { stages: timer.stages, triangles: count / getPrimitiveVertices(primitive), bytes, gpuPasses };
  };

function molecularSurfaceCase(
  name: string,
  description: string,
  structure: () => Promise<Structure>,
  resolution: number,
  group = 'mc/molecular-surface',
  primitive: IsosurfacePrimitive = 'triangles',
): BenchmarkCase<MolecularSurfaceInput> {
  const what =
    primitive === 'lines' ? 'Molecular surface wireframe (its lines counted as triangles)' : 'Molecular surface';
  return {
    id: `${group}/${name}-res${resolution}`,
    description: `${what} (SES, probe 1.4 Å) of ${description} at a resolution of ${resolution} Å.`,
    setup: async () => {
      const s = await structure();
      const props = { ...PD.getDefaultValues(MolecularSurfaceMeshParams), resolution };
      return { structure: s, sizeTheme: getPhysicalSizeTheme(s), props };
    },
    paths: { cpu: cpuPath(primitive), webgpu: webgpuPath(primitive) },
  };
}

function globuleCase(atoms: number, resolution: number, group?: string, primitive?: IsosurfacePrimitive) {
  const label = atoms >= 1000 ? `${atoms / 1000}k` : `${atoms}`;
  const description = `a protein-like ball of ${atoms} atoms`;
  return molecularSurfaceCase(
    `globule-${label}`,
    description,
    () => globuleStructure(atoms),
    resolution,
    group,
    primitive,
  );
}

function entryCase(
  entry: string,
  file: string,
  description: string,
  resolution: number,
  group?: string,
  primitive?: IsosurfacePrimitive,
) {
  return molecularSurfaceCase(
    entry,
    `PDB entry ${entry} (${description}), all units`,
    () => exampleStructure(file),
    resolution,
    group,
    primitive,
  );
}

export const MolecularSurfaceCases: BenchmarkCase<any>[] = [
  ...[1000, 10000].flatMap((atoms) => [globuleCase(atoms, 1), globuleCase(atoms, 0.5)]),
  ...[1, 0.5].flatMap((resolution) => [
    entryCase('1cbs', '1cbs_updated.cif', 'about 1.2 k atoms, a protein with ligand and waters', resolution),
    entryCase('7qpd', '7qpd.fw2.cif', 'about 11.5 k atoms in 7 chains', resolution),
  ]),
];

/**
 * The wireframe's lines, as the surface's cases (`--filter 'mc/molecular-surface-wireframe/*'`): not in the default
 * runs
 */
export const MolecularSurfaceWireframeCases: BenchmarkCase<any>[] = [
  ...[1000, 10000].flatMap((atoms) =>
    [1, 0.5].map((resolution) => globuleCase(atoms, resolution, 'mc/molecular-surface-wireframe', 'lines')),
  ),
  ...[1, 0.5].map((resolution) =>
    entryCase(
      '7qpd',
      '7qpd.fw2.cif',
      'about 11.5 k atoms in 7 chains',
      resolution,
      'mc/molecular-surface-wireframe',
      'lines',
    ),
  ),
];

/**
 * Where the CPU and the GPU paths cross (`SmallSurfaceAtoms` in the visual): small structures, not in the default runs
 * (`--filter 'mc/molecular-surface-cutoff/*'`)
 */
export const MolecularSurfaceCutoffCases: BenchmarkCase<any>[] = [10, 30, 100, 300, 1000, 3000].flatMap((atoms) =>
  // the qualities' resolutions: high, medium-ish, low, lower and lowest
  [0.5, 1, 1.3, 3, 8].map((resolution) => globuleCase(atoms, resolution, 'mc/molecular-surface-cutoff')),
);

//

/** `gaussian`: the frames' Gaussian surfaces (`wireframe` not), else their molecular surfaces */
type FramesInput = { frames: Structure[]; resolution: number; wireframe?: boolean; gaussian?: boolean };

/**
 * The frames of a trajectory of `structure`: every atom moved by up to `amplitude` Å per axis from its place, `count`
 * frames; their structures remapped from the first (as a trajectory's frames are played)
 */
async function trajectoryFrames(structure: Structure, count: number, amplitude: number) {
  const model = structure.model;
  const { x, y, z } = model.atomicConformation;
  const n = x.length;
  let seed = 7;
  const random = () => {
    seed = (seed * 1664525 + 1013904223) >>> 0;
    return seed / 4294967296 - 0.5;
  };
  const frames: Frame[] = [];
  for (let f = 0; f < count; ++f) {
    const fx = new Float32Array(n),
      fy = new Float32Array(n),
      fz = new Float32Array(n);
    for (let i = 0; i < n; ++i) {
      fx[i] = x[i] + 2 * amplitude * random();
      fy[i] = y[i] + 2 * amplitude * random();
      fz[i] = z[i] + 2 * amplitude * random();
    }
    frames.push({
      elementCount: n,
      time: Time(f, 'step'),
      x: fx,
      y: fy,
      z: fz,
      xyzOrdering: { isIdentity: true, frozen: false },
    });
  }
  const trajectory = Model.trajectoryFromModelAndCoordinates(
    model,
    Coordinates.create(frames, Time(1, 'step'), Time(0, 'step')),
  );
  const structures: Structure[] = [];
  for (let f = 0; f < count; ++f) {
    const frame = trajectory.getFrameAtIndex(f);
    const m = 'run' in frame ? await frame.run() : frame;
    structures.push(structure.remapModel(m));
  }
  return structures;
}

/** The representation played by runs of a path, created on the first frame by its first run (not timed) */
const playedReprs = new WeakMap<FramesInput, Map<string, { repr: Representation.Any; next: number }>>();

/**
 * The molecular surface representation updated to the next frame of a trajectory (its geometry recomputed for the new
 * coordinates), until the GPU work completed, then until pending work settled (the isosurface's count read back)
 */
function framePath(tryUseGpu: boolean) {
  const path = tryUseGpu ? 'gpu' : 'cpu';
  return async (graphics: GraphicsContext, input: FramesInput): Promise<PathRun> => {
    const registries = getThemeRegistries();
    let perPath = playedReprs.get(input);
    if (!perPath) {
      perPath = new Map();
      playedReprs.set(input, perPath);
    }
    let state = perPath.get(path);
    const props = {
      quality: 'custom',
      resolution: input.resolution,
      tryUseGpu,
      visuals: [
        input.gaussian
          ? 'gaussian-surface-mesh'
          : input.wireframe
            ? 'molecular-surface-wireframe'
            : 'molecular-surface-mesh',
      ],
    };
    if (!state) {
      const provider = (
        input.gaussian ? GaussianSurfaceRepresentationProvider : MolecularSurfaceRepresentationProvider
      ) as typeof MolecularSurfaceRepresentationProvider;
      const repr: Representation.Any = provider.factory({ graphics, ...registries }, provider.getParams);
      const structure = input.frames[0];
      repr.setTheme(
        Theme.create(registries, { structure }, { colorTheme: { name: 'uniform' }, sizeTheme: { name: 'physical' } }),
      );
      const params = PD.getDefaultValues(provider.getParams(registries as never, structure as never));
      await repr.createOrUpdate({ ...params, ...props }, structure).run();
      await graphics.resources.pending.whenReady();
      state = { repr, next: 1 };
      perPath.set(path, state);
      keepUntilCaseEnd(() => repr.destroy());
    }
    const structure = input.frames[state.next];
    state.next = (state.next + 1) % input.frames.length;
    const timer = new StageTimer(graphics);
    const { gpuPasses } = await withGpuPasses(graphics, async () => {
      await state.repr.createOrUpdate(props, structure).run();
      await timer.stage('frame');
      await graphics.resources.pending.whenReady();
      await timer.stage('settled');
    });
    // three indices a triangle, or three vertices of a texture mesh (the count read back); of the wireframe six
    // vertices a line (counted as triangles); a merged object's by its members
    let triangles = 0;
    for (const o of state.repr.renderObjects) {
      for (const { values } of isMergedRenderObject(o) ? getMergedMembers(o) : [o]) {
        const arena = 'meta' in values ? ArenaSurface.fromValues(values) : undefined;
        triangles += (arena?.readCount ?? (values.drawCount.ref.value as number)) / (input.wireframe ? 6 : 3);
      }
    }
    return { stages: timer.stages, triangles, gpuPasses };
  };
}

/**
 * Trajectory playback of many units: a frame of chains' molecular surfaces, by their count (10, 100, 1000 of 200 atoms)
 * and by their size (1000 of 5, 15, 50, 200, 800 atoms: the GPU's cost per unit fixed or per atom; the small ones on the
 * CPU unbatched, `isBatchedSurfaceScale`); not in the default runs
 * (`--filter 'frames/molecular-surface/chains-*'`)
 */
export const MolecularSurfaceChainFrameCases: BenchmarkCase<any>[] = [
  [10, 200],
  [100, 200],
  [1000, 200],
  [1000, 50],
  [1000, 800],
  [1000, 5],
  [1000, 15],
]
  .map(
    ([chains, atoms]): BenchmarkCase<FramesInput> => ({
      id: `frames/molecular-surface/chains-${chains}x${atoms}-res1`,
      description: `A frame of a trajectory of ${chains} chains of ${atoms} atoms: their molecular surfaces recomputed.`,
      setup: async () => ({ frames: await trajectoryFrames(await chainGrid(chains, atoms), 4, 0.3), resolution: 1 }),
      paths: { webgpu: framePath(true) },
    }),
  )
  .concat([
    {
      id: 'frames/molecular-surface/3j3q-res8',
      description:
        'A frame of a trajectory of 3j3q (the HIV-1 capsid, 1356 chains; `3j3q.bcif` in `.benchmark/`): its molecular surfaces at the lowest quality’s resolution (8 Å, its auto quality) recomputed.',
      setup: async () => ({
        frames: await trajectoryFrames(await getBenchmarkEntry('3j3q.bcif'), 3, 0.3),
        resolution: 8,
      }),
      paths: { webgpu: framePath(true) },
    } satisfies BenchmarkCase<FramesInput>,
  ])
  .concat(
    // 3j3q at the low quality's resolution (1.3 Å), its molecular and its Gaussian surfaces; chains of 50 atoms' Gaussian
    // surfaces (the GPU's cost per unit)
    (
      [
        ['molecular-surface', '3j3q', 1.3],
        ['gaussian-surface', '3j3q', 1.3],
        ['gaussian-surface', 'chains-1000x50', 1],
        ['gaussian-surface', 'chains-1000x5', 1],
      ] as const
    ).map(
      ([kind, what, resolution]): BenchmarkCase<FramesInput> => ({
        id: `frames/${kind}/${what}-res${resolution}`,
        description: `A frame of a trajectory of ${what === '3j3q' ? '3j3q (1356 chains)' : `1000 chains of ${what === 'chains-1000x5' ? 5 : 50} atoms`}: its ${kind === 'gaussian-surface' ? 'Gaussian' : 'molecular'} surfaces at a resolution of ${resolution} Å recomputed.`,
        setup: async () => ({
          frames: await trajectoryFrames(
            what === '3j3q'
              ? await getBenchmarkEntry('3j3q.bcif')
              : await chainGrid(1000, what === 'chains-1000x5' ? 5 : 50),
            3,
            0.3,
          ),
          resolution,
          gaussian: kind === 'gaussian-surface',
        }),
        paths: { webgpu: framePath(true) },
      }),
    ),
  );

/**
 * Trajectory playback: a frame's molecular surface, or its wireframe, not in the default runs (`--filter
 * 'frames/molecular-surface/*'`, `'frames/molecular-surface-wireframe/*'`)
 */
export const MolecularSurfaceFrameCases: BenchmarkCase<any>[] = [false, true].flatMap((wireframe) =>
  [1000, 10000].flatMap((atoms) =>
    [1, 0.5].map(
      (resolution): BenchmarkCase<FramesInput> => ({
        id: `frames/molecular-surface${wireframe ? '-wireframe' : ''}/globule-${atoms / 1000}k-res${resolution}`,
        description: `A frame of a trajectory of a protein-like ball of ${atoms} atoms (moving up to 0.3 Å a frame): its molecular surface${wireframe ? ' wireframe' : ''} at a resolution of ${resolution} Å recomputed.`,
        setup: async () => ({
          frames: await trajectoryFrames(await globuleStructure(atoms), 8, 0.3),
          resolution,
          wireframe,
        }),
        paths: { cpu: framePath(false), webgpu: framePath(true) },
      }),
    ),
  ),
);
