/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// What an extension uses of the WebGL backend: its programs' GLSL registered (beside their WGSL, `gl/extend/webgpu`),
// and the chunks of a full-screen pass (`QuadSchema`): the quad's vertex shader, the read within the view's rectangle,
// the scene depth.
// The backend folder (`gl/webgl/`) is internal to the package (its exports source-only): its other GLSL sources and
// chunks, the assembly and its WebGL resources stay internal, an extension brings its own GLSL

export { type FragOutTypes, type GlslProgram, hasGlslProgram, registerGlslProgram } from '../webgl/program-registry.js';
export { quad_vert } from '../webgl/shader/quad.vert.js';
export { bounded_uv_glsl } from '../webgl/shader/chunks/bounded-uv.glsl.js';
export { scene_depth_glsl } from '../webgl/shader/chunks/scene-depth.glsl.js';
