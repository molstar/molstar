/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// Builds with a subset of the graphics backends: the backend set modules (`@molstar/graphics/gl/backends/*`, each
// exporting `getDefaultGraphicsBackends`) other than the kept one are aliased to it, so that code choosing among the
// backends (the plugin default, the Viewer's `graphics-backend` option) bundles only the kept backend.

const BackendSetModules = ['default', 'webgl', 'webgpu', 'all'];

/**
 * esbuild `alias` keeping only the backend set `set` (`webgl` or `webgpu`). esbuild resolves alias targets from the
 * working directory: `target` maps the kept module to a path that resolves there (by default its package path)
 */
export function getBackendSetAlias(set, target = (module) => `@molstar/graphics/gl/backends/${module}`) {
  if (!['webgl', 'webgpu'].includes(set)) throw new Error(`unknown backend set '${set}', expected webgl or webgpu`);
  const alias = {};
  for (const module of BackendSetModules) {
    if (module !== set) alias[`@molstar/graphics/gl/backends/${module}`] = target(set);
  }
  return alias;
}

/**
 * The program modules by backend (`*.glsl-programs.ts`, `*.wgsl-programs.ts`), imported by what draws or computes with
 * them (the passes, the GPU surfaces, the extensions), by path or by package (no file extension)
 */
const ProgramModules = { webgl: /\.glsl-programs(\.(js|ts))?$/, webgpu: /\.wgsl-programs(\.(js|ts))?$/ };

/**
 * esbuild plugin keeping only the programs of the backend set `set`: the program modules of the other backend resolve to
 * an empty module, so that a pass imported (an effect, an optional pass) or a GPU surface bundles its shaders for the
 * kept backend only. With `getBackendSetAlias`
 */
export function getBackendSetPlugin(set) {
  if (!['webgl', 'webgpu'].includes(set)) throw new Error(`unknown backend set '${set}', expected webgl or webgpu`);
  const other = ProgramModules[set === 'webgl' ? 'webgpu' : 'webgl'];
  return {
    name: 'molstar-backend-set-programs',
    setup(build) {
      build.onResolve({ filter: other }, (args) => ({ path: args.path, namespace: 'molstar-backend-set-stub' }));
      build.onLoad({ filter: /.*/, namespace: 'molstar-backend-set-stub' }, () => ({ contents: '', loader: 'js' }));
    },
  };
}
