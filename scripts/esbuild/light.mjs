/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The light plain scripts (`molstar-view.light.global.js`, `mvs-story.light.global.js`): the same names as the full ones,
// without the code of what few pages use. One file has its lazy parts in it, so what is never asked for is downloaded
// too; here the lazy parts of these are left out, and asking for one says which file has it.

import path from 'node:path';
import { getBackendSetAlias, getBackendSetPlugin } from './backend-sets.mjs';

/** The light file's name beside the full one. */
export const lightName = (name) => name.replace(/\.global\.js$/, '.light.global.js');

/** Lazy parts by the file that is imported. */
const LeftOut = [
  {
    what: 'the sequence viewer',
    file: /\/packages\/(?:seq\/(?:core|viewer)\/src|struct\/viewer\/src\/views\/sequence|struct\/plugin\/src\/features\/sequence)\//,
  },
  {
    what: 'particles',
    file: /\/packages\/(?:(?:graphics\/src\/repr|model\/src\/(?:formats|model)|struct\/plugin\/src\/features|struct\/viewer\/src\/views)\/particles|engine\/core\/src\/(?:registry|state\/(?:transforms|formats|manager))\/particles)\//,
  },
];

const Stub = 'molstar-light';
/** A path as the patterns here say it, on Windows too. */
const slashed = (file) => file.split(path.sep).join('/');
const only = ({ kind, importer, namespace, resolveDir }) => ({ kind, importer, namespace, resolveDir });

function leaveOut(full) {
  return {
    name: 'molstar-light',
    setup(build) {
      // the canvas's own lists of backends (`@molstar/graphics`' is aliased): WebGL alone, so WebGPU is not tried first
      build.onResolve({ filter: /\/canvas\/backends\/(?:all|lazy)$|\/backends\/(?:all|lazy)\.js$/ }, async (args) => {
        if (args.pluginData === Stub) return undefined;
        const { path: at } = await build.resolve(args.path, { ...only(args), pluginData: Stub });
        return /\/features\/canvas\/backends\//.test(slashed(at))
          ? { path: at, namespace: `${Stub}-backends` }
          : undefined;
      });
      build.onLoad({ filter: /.*/, namespace: `${Stub}-backends` }, ({ path: at }) => ({
        contents: /all\.ts$/.test(at)
          ? `import { WebGL } from './webgl.js'; export const AllBackends = [WebGL];`
          : `import { LazyWebGL } from ${JSON.stringify(at)};
export { LazyWebGL, LazyWebGL as LazyWebGPU }; export const AllLazyBackends = [LazyWebGL];`,
        loader: 'js',
        resolveDir: path.dirname(at),
      }));
      // (named by the real `lazy.ts`, which nothing asks for it any more)
      build.onResolve({ filter: /^\.\/webgpu\.js$/ }, ({ path: at, importer }) =>
        /\/features\/canvas\/backends\//.test(slashed(importer))
          ? { path: at, namespace: Stub, pluginData: 'WebGPU' }
          : undefined,
      );
      build.onResolve({ filter: /.*/ }, async (args) => {
        if (args.kind !== 'dynamic-import' || args.pluginData === Stub) return undefined;
        const found = await build.resolve(args.path, { ...only(args), pluginData: Stub });
        const left = LeftOut.find((l) => l.file.test(slashed(found.path)));
        return left ? { path: found.path, namespace: Stub, pluginData: left.what } : found;
      });
      build.onLoad({ filter: /.*/, namespace: Stub }, ({ pluginData: what }) => ({
        contents: `throw new Error(${JSON.stringify(`This is the light file of Mol*, without ${what}: use ${full} in its place`)});`,
        loader: 'js',
      }));
    },
  };
}

/** What makes a build of a plain script the light one; `full`: the name of the file with everything. */
export function lightOptions(root, full) {
  const backends = path.join(root, 'packages/graphics/src/gl/backends');
  return {
    alias: getBackendSetAlias('webgl', (module) => path.join(backends, `${module}.ts`)),
    plugins: [getBackendSetPlugin('webgl'), leaveOut(full)],
  };
}
