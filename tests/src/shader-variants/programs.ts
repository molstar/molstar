/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The programs the sweep (`matrix.ts`) compiles, by name: a new one is added here with what draws it in a source of the
// sweep, checked against the registered ones by every test run, and that each is compiled by the coverage on demand

/** Of render objects, in the scenes' signatures */
const Geometries = [
  'cylinders',
  'direct-volume',
  'gaussian-splats',
  'image',
  'lines',
  'mesh',
  'points',
  'spheres',
  'text',
];

/** Of the canvas's passes, by its props */
const Passes = [
  'Bloom Down',
  'Bloom Luminosity',
  'Bloom Up',
  'Glow Light Down',
  'Glow Light Gather',
  'Glow Light Reduce',
  'background',
  'blend-back-dpoit',
  'cas',
  'clip-ghost',
  'copy',
  'dim',
  'dof',
  'evaluate-dpoit',
  'evaluate-wboit',
  'fxaa',
  'hi-z',
  'hi-z-occluder',
  'illumination-compose',
  'illumination-denoise',
  'illumination-multi-sample-compose',
  'marking-depth',
  'multi-sample-compose',
  'outlines',
  'overlay',
  'postprocessing',
  'shadows',
  'smaa-blend',
  'smaa-edges',
  'smaa-weights',
  'splat-light',
  'ssao',
  'ssao_blur',
  'tone-mapping',
  'trace',
  'trace-ranges',
  'volume-composite',
];

/** What an object drawn makes for a view, in passes of its own */
const Objects = ['volume-levels'];

/** What WebGPU does with kernels: GPU surfaces and their smoothed colors */
const WebGLCompute = [
  'active-voxels',
  'color-smoothing-accumulate',
  'gaussian-density',
  'isosurface',
  'normalize',
  'reduction',
  'sum',
];

export const WebGPUPrograms: readonly string[] = [...Geometries, 'tubes', ...Passes, ...Objects, 'hi-z-back'];
export const WebGLPrograms: readonly string[] = [...Geometries, ...Passes, ...Objects, ...WebGLCompute];
