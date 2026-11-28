/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { background_frag } from './shader/background.frag.js';
import { background_vert } from './shader/background.vert.js';
import { accumulate_frag as colorSmoothingAccumulate_frag } from './shader/compute/color-smoothing/accumulate.frag.js';
import { accumulate_vert as colorSmoothingAccumulate_vert } from './shader/compute/color-smoothing/accumulate.vert.js';
import { normalize_frag as colorSmoothingNormalize_frag } from './shader/compute/color-smoothing/normalize.frag.js';
import { copy_frag } from './shader/copy.frag.js';
import { cylinders_frag } from './shader/cylinders.frag.js';
import { cylinders_vert } from './shader/cylinders.vert.js';
import { directVolume_frag } from './shader/direct-volume.frag.js';
import { directVolume_vert } from './shader/direct-volume.vert.js';
import { gaussianDensity_frag } from './shader/gaussian-density.frag.js';
import { gaussianDensity_vert } from './shader/gaussian-density.vert.js';
import { hiZ_frag } from './shader/hi-z.frag.js';
import { reduction_frag } from './shader/histogram-pyramid/reduction.frag.js';
import { sum_frag } from './shader/histogram-pyramid/sum.frag.js';
import { image_frag } from './shader/image.frag.js';
import { image_vert } from './shader/image.vert.js';
import { lines_frag } from './shader/lines.frag.js';
import { lines_vert } from './shader/lines.vert.js';
import { activeVoxels_frag } from './shader/marching-cubes/active-voxels.frag.js';
import { isosurface_frag } from './shader/marching-cubes/isosurface.frag.js';
import { dim_frag } from './shader/marking/dim.frag.js';
import { markingDepth_frag } from './shader/marking/depth.frag.js';
import { overlay_frag } from './shader/marking/overlay.frag.js';
import { mesh_frag } from './shader/mesh.frag.js';
import { mesh_vert } from './shader/mesh.vert.js';
import { points_frag } from './shader/points.frag.js';
import { points_vert } from './shader/points.vert.js';
import { postprocessing_frag } from './shader/postprocessing.frag.js';
import { quad_vert } from './shader/quad.vert.js';
import { spheres_frag } from './shader/spheres.frag.js';
import { spheres_vert } from './shader/spheres.vert.js';
import { text_frag } from './shader/text.frag.js';
import { text_vert } from './shader/text.vert.js';
import { gaussianSplats_frag } from './shader/gaussian-splats.frag.js';
import { gaussianSplats_vert } from './shader/gaussian-splats.vert.js';
import { registerGlslProgram } from './program-registry.js';

export {
  type FragOutTypes,
  type GlslProgram,
  getGlslProgram,
  getGlslProgramNames,
  hasGlslProgram,
  registerGlslProgram,
} from './program-registry.js';

// geometry
registerGlslProgram('points', points_vert, points_frag);
registerGlslProgram('spheres', spheres_vert, spheres_frag);
registerGlslProgram('cylinders', cylinders_vert, cylinders_frag);
registerGlslProgram('text', text_vert, text_frag);
registerGlslProgram('lines', lines_vert, lines_frag);
registerGlslProgram('mesh', mesh_vert, mesh_frag);
registerGlslProgram('direct-volume', directVolume_vert, directVolume_frag);
registerGlslProgram('image', image_vert, image_frag);
registerGlslProgram('gaussian-splats', gaussianSplats_vert, gaussianSplats_frag);

// passes
registerGlslProgram('background', background_vert, background_frag);
registerGlslProgram('dim', quad_vert, dim_frag);
registerGlslProgram('marking-depth', quad_vert, markingDepth_frag);
registerGlslProgram('overlay', quad_vert, overlay_frag);
registerGlslProgram('postprocessing', quad_vert, postprocessing_frag);
registerGlslProgram('copy', quad_vert, copy_frag);
registerGlslProgram('hi-z', quad_vert, hiZ_frag);
// the first level primed from an occluder grid on WebGPU alone (`HiZPass.setOccluder`): the plain level here
registerGlslProgram('hi-z-occluder', quad_vert, hiZ_frag);

// compute
registerGlslProgram('gaussian-density', gaussianDensity_vert, gaussianDensity_frag);
registerGlslProgram('color-smoothing-accumulate', colorSmoothingAccumulate_vert, colorSmoothingAccumulate_frag);
registerGlslProgram('normalize', quad_vert, colorSmoothingNormalize_frag);
registerGlslProgram('reduction', quad_vert, reduction_frag, { 0: 'ivec4' });
registerGlslProgram('sum', quad_vert, sum_frag, { 0: 'ivec4' });
registerGlslProgram('active-voxels', quad_vert, activeVoxels_frag);
registerGlslProgram('isosurface', quad_vert, isosurface_frag);
