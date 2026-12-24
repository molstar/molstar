/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createRequire } from 'node:module';
import { pathToFileURL } from 'node:url';
import { keepWebGPUInstances } from '@molstar/test-harness/webgpu';
import type { ExternalModules } from '../screenshot.js';

export type WebGPUModule = NonNullable<ExternalModules['webgpu']>;

/**
 * Dawn's Node.js bindings, the optional `webgpu` peer: installed with the workspace, or by
 * `pnpm native:install -- --webgpu` and found through `NODE_PATH` (`pnpm test:native`, `pnpm native:run`), which
 * `import` ignores, so it is resolved with `require.resolve`
 */
async function importWebGPU(): Promise<WebGPUModule> {
  try {
    return (await import('webgpu' as string)) as WebGPUModule;
  } catch {
    const path = createRequire(import.meta.url).resolve('webgpu');
    return (await import(pathToFileURL(path).href)) as WebGPUModule;
  }
}

/**
 * The `webgpu` module with a usable adapter, or why there is none: tests skip with the reason
 * (`describe.skipIf(!WebGPU.module)`), so that they show as skipped instead of passing. Its `create` gives the process'
 * one instance: a collected one crashes the process (`keepWebGPUInstances`)
 */
export const WebGPU: { module?: WebGPUModule; skipReason?: string } = await (async () => {
  let module: WebGPUModule;
  try {
    module = keepWebGPUInstances(await importWebGPU());
  } catch {
    return { skipReason: 'the optional package "webgpu" is not installed (pnpm native:install -- --webgpu)' };
  }
  const adapter = await module.create([]).requestAdapter();
  if (!adapter) return { skipReason: 'no WebGPU adapter' };
  return { module };
})();

// CI's WebGPU job requires them (`MOLSTAR_REQUIRE_WEBGPU`): skipped, the job would pass having run none
if (WebGPU.skipReason && process.env.MOLSTAR_REQUIRE_WEBGPU) {
  throw new Error(`WebGPU tests required (MOLSTAR_REQUIRE_WEBGPU) but cannot run: ${WebGPU.skipReason}.`);
}
if (WebGPU.skipReason) console.warn(`Skipping WebGPU tests: ${WebGPU.skipReason}.`);
