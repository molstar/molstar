/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Bundles with a subset of the graphics backends contain no code of the others: builds small entries and the Viewer
// (full, and its variants with one backend, see `esbuild/backend-sets.mjs`) with esbuild (the resolution of the app
// builds) and checks the modules in the output by their metafile, `gl/webgl/` (including the GLSL
// sources) and `gl/webgpu/` (including the WGSL sources). Likewise a bundle listing one antialiasing mode contains no
// code of the other (FXAA's or SMAA's pass and programs), and a bundle of one backend no program module of the other
// (`*.glsl-programs.ts`, `*.wgsl-programs.ts`: the passes', the GPU surfaces', the extensions', the shader backgrounds'
// presets). Prints the bundle sizes; fails listing the modules of an excluded part and the imports that pulled them in.
//
// usage: node scripts/check-backend-bundles.mjs [--list]
//
//   --list   lists the modules of each part of each bundle with their size in the output

import path from 'node:path';
import { createRequire } from 'node:module';
import { fileURLToPath } from 'node:url';
import { getBackendSetAlias, getBackendSetPlugin } from './esbuild/backend-sets.mjs';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
// an app's directory, so that the workspace packages resolve as in the app builds
const appDir = path.join(root, 'apps/viewer');
const esbuild = createRequire(path.join(root, 'package.json'))('esbuild');
const list = process.argv.includes('--list');

/** The parts a case may exclude, by their modules */
const Parts = {
  webgl: (file) => /[\\/]gl[\\/]webgl[\\/]/.test(file),
  webgpu: (file) => /[\\/]gl[\\/]webgpu[\\/]/.test(file),
  // the antialiasing modes' passes and programs (`effects/fxaa-mode.ts`, `effects/smaa-mode.ts`)
  fxaa: (file) => /[\\/]canvas3d[\\/](passes[\\/](programs[\\/])?fxaa|effects[\\/]fxaa-mode)/.test(file),
  smaa: (file) => /[\\/]canvas3d[\\/](passes[\\/](programs[\\/])?smaa|effects[\\/]smaa-mode)/.test(file),
  // the program modules of each backend, wherever they are (stubbed in a build of the other: `getBackendSetPlugin`)
  'glsl-programs': (file) => /\.glsl-programs\.ts$/.test(file),
  'wgsl-programs': (file) => /\.wgsl-programs\.ts$/.test(file),
};

const Cases = [
  {
    name: 'Canvas3D with the WebGPU backend',
    contents: `
      import { Canvas3D, Canvas3DContext } from '@molstar/graphics/canvas3d/canvas3d';
      import { WebGPUBackend } from '@molstar/graphics/gl/webgpu/backend';
      console.log(Canvas3D, Canvas3DContext, WebGPUBackend);`,
    // the program modules of the other backend stubbed, as in an app build of one (the built-in passes' programs)
    set: 'webgpu',
    excludes: ['webgl', 'glsl-programs'],
  },
  {
    name: 'Canvas3D with the WebGL backends',
    contents: `
      import { Canvas3D } from '@molstar/graphics/canvas3d/canvas3d';
      import { createWebGLCanvas3DContext } from '@molstar/graphics/canvas3d/webgl';
      import { WebGL2Backend, WebGLBackend } from '@molstar/graphics/gl/webgl/backend';
      console.log(Canvas3D, createWebGLCanvas3DContext, WebGL2Backend, WebGLBackend);`,
    set: 'webgl',
    excludes: ['webgpu', 'wgsl-programs'],
  },
  {
    name: 'Canvas3D with the WebGPU backend and FXAA only',
    contents: `
      import { Canvas3D } from '@molstar/graphics/canvas3d/canvas3d';
      import { createAntialiasingEffect } from '@molstar/graphics/canvas3d/effects/antialiasing-effect';
      import { FxaaMode } from '@molstar/graphics/canvas3d/effects/fxaa-mode';
      import { WebGPUBackend } from '@molstar/graphics/gl/webgpu/backend';
      console.log(Canvas3D, createAntialiasingEffect([FxaaMode]), WebGPUBackend);`,
    // the program modules of the other backend stubbed, as in an app build of one
    set: 'webgpu',
    excludes: ['webgl', 'smaa'],
  },
  {
    name: 'Canvas3D with the WebGL backends and SMAA only',
    contents: `
      import { Canvas3D } from '@molstar/graphics/canvas3d/canvas3d';
      import { createAntialiasingEffect } from '@molstar/graphics/canvas3d/effects/antialiasing-effect';
      import { SmaaMode } from '@molstar/graphics/canvas3d/effects/smaa-mode';
      import { createWebGLCanvas3DContext } from '@molstar/graphics/canvas3d/webgl';
      console.log(Canvas3D, createAntialiasingEffect([SmaaMode]), createWebGLCanvas3DContext);`,
    set: 'webgl',
    excludes: ['webgpu', 'fxaa'],
  },
  {
    name: 'shader backgrounds with WebGL only',
    contents: `
      import { ShaderBackground } from '@molstar/shader-backgrounds-extension';
      console.log(ShaderBackground);`,
    alias: getBackendSetAlias('webgl'),
    set: 'webgl',
    excludes: ['webgpu', 'wgsl-programs'],
  },
  {
    name: 'shader backgrounds with WebGPU only',
    contents: `
      import { ShaderBackground } from '@molstar/shader-backgrounds-extension';
      console.log(ShaderBackground);`,
    alias: getBackendSetAlias('webgpu'),
    set: 'webgpu',
    excludes: ['webgl', 'glsl-programs'],
  },
  {
    name: 'plugin with the default backends (all)',
    contents: `
      import { PluginContext } from '@molstar/engine/context';
      console.log(PluginContext);`,
    excludes: [],
  },
  {
    name: 'plugin with the default backends aliased to WebGL',
    contents: `
      import { PluginContext } from '@molstar/engine/context';
      console.log(PluginContext);`,
    alias: getBackendSetAlias('webgl'),
    set: 'webgl',
    excludes: ['webgpu'],
  },
  {
    name: 'plugin with the default backends aliased to WebGPU',
    contents: `
      import { PluginContext } from '@molstar/engine/context';
      console.log(PluginContext);`,
    alias: getBackendSetAlias('webgpu'),
    set: 'webgpu',
    excludes: ['webgl'],
  },
  {
    name: 'Viewer',
    entry: 'apps/viewer/src/index.ts',
    excludes: [],
  },
  {
    name: 'Viewer with WebGL only (variant webgl)',
    entry: 'apps/viewer/src/index.ts',
    alias: getBackendSetAlias('webgl'),
    set: 'webgl',
    excludes: ['webgpu', 'wgsl-programs'],
  },
  {
    name: 'Viewer with WebGPU only (variant webgpu)',
    entry: 'apps/viewer/src/index.ts',
    alias: getBackendSetAlias('webgpu'),
    set: 'webgpu',
    excludes: ['webgl', 'glsl-programs'],
  },
];

const kib = (bytes) => `${(bytes / 1024).toFixed(0)} KiB`;
let failed = false;

for (const c of Cases) {
  const result = await esbuild.build({
    absWorkingDir: appDir,
    ...(c.entry
      ? { entryPoints: [path.join(root, c.entry)] }
      : { stdin: { contents: c.contents, resolveDir: appDir, loader: 'ts' } }),
    bundle: true,
    platform: 'browser',
    format: 'esm',
    write: false,
    outfile: 'bundle.js',
    minify: true,
    metafile: true,
    conditions: ['molstar-src', 'import', 'default'],
    external: ['crypto', 'fs', 'path', 'stream'],
    loader: {
      '.png': 'empty',
      '.jpg': 'empty',
      '.svg': 'empty',
      '.ico': 'empty',
      '.html': 'empty',
      '.css': 'empty',
      '.scss': 'empty',
    },
    alias: c.alias,
    plugins: c.set ? [getBackendSetPlugin(c.set)] : [],
    logLevel: 'error',
  });
  const output = Object.values(result.metafile.outputs)[0];
  // modules with code in the output (imported modules whose code was all dropped don't count)
  const included = Object.entries(output.inputs).filter(([, input]) => input.bytesInOutput > 0);
  const parts = Object.entries(Parts).map(([part, test]) => {
    const modules = included.filter(([file]) => test(file));
    return { part, modules, bytes: modules.reduce((sum, [, input]) => sum + input.bytesInOutput, 0) };
  });
  const leaks = parts.filter((p) => c.excludes.includes(p.part) && p.modules.length > 0);
  failed ||= leaks.length > 0;
  console.log(
    `${leaks.length ? 'FAIL' : 'ok  '} ${c.name}: ${kib(output.bytes)} (${parts
      .map((p) => `${p.part} ${kib(p.bytes)}`)
      .join(', ')})`,
  );
  for (const p of list ? parts : leaks) {
    for (const [file, input] of p.modules.sort((a, b) => b[1].bytesInOutput - a[1].bytesInOutput)) {
      console.log(`       ${p.part}: ${kib(input.bytesInOutput).padStart(7)} ${file}`);
    }
  }
  for (const leak of leaks) {
    // the imports from outside the part that pulled it in
    const test = Parts[leak.part];
    for (const [file, input] of Object.entries(result.metafile.inputs)) {
      if (test(file)) continue;
      for (const i of input.imports) if (test(i.path)) console.log(`       imported by ${file} -> ${i.path}`);
    }
  }
}
process.exit(failed ? 1 : 0);
