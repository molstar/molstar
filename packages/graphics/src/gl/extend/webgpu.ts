/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// What an extension uses of the WebGPU backend: its programs' WGSL (beside their GLSL, `gl/extend/webgl`) and its
// compute kernels registered, and the chunks of a full-screen pass (`QuadSchema`): the quad's vertex stage and
// `fragmentUv`, the texture reads (within the view's rectangle: `uBounds`). The backend folder (`gl/webgpu/`) is
// internal to the package (its exports source-only)

export { hasWgslProgram, registerWgslProgram, type WgslProgram } from '../webgpu/shader/program-registry.js';
export { registerWgslKernel } from '../webgpu/shader/kernel-registry.js';
export {
  quad_vert_wgsl,
  texture_read_bounded_wgsl,
  texture_read_wgsl,
  texture_sample_wgsl,
} from '../webgpu/shader/chunks/quad.wgsl.js';
