/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// Presets inspired by biology. Their layers are spheres around the camera's target, of radii in camera distances
// (`cameraTarget`, `cameraDistance`): orbiting moves the near ones against the far ones (parallax), zooming keeps their size. The
// pointer's ray is built as the wrapper builds `ray`; the hashes are of integer cells without `sin`, so that the
// backends agree

import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
// the presets' code, per backend (a build of one backend stubs the other's module: its presets without that code)
import './biology-presets.glsl-programs.js';
import './biology-presets.wgsl-programs.js';
import { getPresetCode } from './preset-code.js';
import type { ShaderBackgroundPreset } from './presets.js';

function colorParam(r: number, g: number, b: number, label?: string) {
  return PD.Color(Color.fromNormalizedRgb(r, g, b), label ? { label } : undefined);
}

/**
 * Inside a cell: the cytoplasm around the scene, membrane folds and lamellae far away, mitochondria in the middle,
 * vesicles near and drifting, those by the pointer a little brighter (more while a button is held)
 */
export const CellPreset: ShaderBackgroundPreset = {
  id: 'cell',
  label: 'Inside a Cell',
  description: 'The cytoplasm around the scene: membranes, mitochondria and drifting vesicles, brighter by the pointer',
  params: {
    cytoplasm: colorParam(0.16, 0.22, 0.3),
    membrane: colorParam(0.55, 0.7, 0.8),
    organelle: colorParam(0.75, 0.45, 0.4, 'Mitochondria'),
    vesicle: colorParam(0.85, 0.9, 0.7),
    density: PD.Numeric(0.08, { min: 0, max: 0.5, step: 0.01 }, { description: 'How many vesicles' }),
    drift: PD.Numeric(1, { min: 0, max: 5, step: 0.1 }, { description: 'How fast the vesicles drift' }),
    scale: PD.Numeric(1, { min: 0.25, max: 4, step: 0.05 }, { description: 'The size of what is in the cell' }),
  },
  luminance: 0.05,
  glsl: getPresetCode('cell', 'glsl'),
  wgsl: getPresetCode('cell', 'wgsl'),
};

/**
 * A tissue of cells (an epithelium, as stained for a slide): Voronoi cells on a sphere around the scene, a nucleus in
 * each (round on the screen), their membranes between them, each cell swelling a little in its own rhythm; the cell
 * under the pointer lit a little (more while a button is held)
 */
export const TissuePreset: ShaderBackgroundPreset = {
  id: 'tissue',
  label: 'Tissue',
  description: 'A tissue of cells around the scene, the cell under the pointer lit a little',
  params: {
    cell: colorParam(0.86, 0.72, 0.78),
    membrane: colorParam(0.62, 0.36, 0.5),
    nucleus: colorParam(0.36, 0.3, 0.6),
    breathing: PD.Numeric(0.5, { min: 0, max: 1, step: 0.05 }, { description: 'How much the cells swell' }),
    scale: PD.Numeric(1, { min: 0.25, max: 4, step: 0.05 }, { description: 'The size of the cells' }),
  },
  luminance: 0.5,
  glsl: getPresetCode('tissue', 'glsl'),
  wgsl: getPresetCode('tissue', 'wgsl'),
};

/**
 * A blood stream: red cells (tilted discs, paler in their middle) and a few white ones drifting past in layers, the
 * flow along a world axis; those by the pointer a little lighter (more while a button is held)
 */
export const BloodPreset: ShaderBackgroundPreset = {
  id: 'blood',
  label: 'Blood Stream',
  description: 'Red and white blood cells drifting past, lighter by the pointer',
  params: {
    plasma: colorParam(0.16, 0.03, 0.04),
    redCell: colorParam(0.9, 0.2, 0.18, 'Red Cells'),
    whiteCell: colorParam(0.92, 0.88, 0.84, 'White Cells'),
    platelet: colorParam(0.86, 0.78, 0.55, 'Platelets'),
    density: PD.Numeric(0.3, { min: 0, max: 1, step: 0.05 }, { description: 'How many cells' }),
    flow: PD.Numeric(1, { min: 0, max: 5, step: 0.1 }, { description: 'How fast the cells drift' }),
    tumble: PD.Numeric(0.3, { min: 0, max: 2, step: 0.05 }, { description: 'How fast the cells tumble' }),
    scale: PD.Numeric(1, { min: 0.25, max: 4, step: 0.05 }, { description: 'The size of the cells' }),
  },
  luminance: 0.05,
  glsl: getPresetCode('blood', 'glsl'),
  wgsl: getPresetCode('blood', 'wgsl'),
};

/** The biology presets, after the others in the default list */
export const BiologyShaderBackgroundPresets: readonly ShaderBackgroundPreset[] = [
  CellPreset,
  TissuePreset,
  BloodPreset,
];
