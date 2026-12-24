/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The image path on the WebGPU backend, Dawn's Node bindings (`pnpm native:run -- pnpm test:unit
// packages/struct/plugin/src/features/export`; the 4V6X cases with `test:heavy`): skipped without `webgpu` or an
// adapter, as the graphics WebGPU tests are. The cases are `image-cases.ts`'s, the native GL file's.

import { createRequire } from 'node:module';
import { pathToFileURL } from 'node:url';
import type { ExternalModules } from '@molstar/engine-headless/screenshot';
import { keepWebGPUInstances } from '@molstar/test-harness/webgpu';
import { afterAll } from 'vitest';
import { imageCases, peaks, seams, timings } from './image-cases.js';

type WebGPUModule = NonNullable<ExternalModules['webgpu']>;

// as `@molstar/engine-headless`'s `_test/webgpu-module.ts` (tests are not exported): `NODE_PATH` from `native:run`
// is ignored by `import`, so the fallback resolves it with `require.resolve`
const WebGPU: { module?: WebGPUModule; skipReason?: string } = await (async () => {
  let module: WebGPUModule;
  try {
    try {
      module = (await import('webgpu' as string)) as WebGPUModule;
    } catch {
      module = (await import(pathToFileURL(createRequire(import.meta.url).resolve('webgpu')).href)) as WebGPUModule;
    }
  } catch {
    return { skipReason: 'the optional package "webgpu" is not installed (pnpm native:install -- --webgpu)' };
  }
  module = keepWebGPUInstances(module);
  if (!(await module.create([]).requestAdapter())) return { skipReason: 'no WebGPU adapter' };
  return { module };
})();
if (WebGPU.skipReason && process.env.MOLSTAR_REQUIRE_WEBGPU) {
  throw new Error(`WebGPU tests required (MOLSTAR_REQUIRE_WEBGPU) but cannot run: ${WebGPU.skipReason}.`);
}

imageCases('WebGPU', 'webgpu', WebGPU.module ? { webgpu: WebGPU.module } : undefined);

afterAll(() => {
  // the timings, differences and peak by `STRUCT_IMAGE_REPORT=1` (a passing file's console is not shown)
  if (timings.length && process.env.STRUCT_IMAGE_REPORT)
    process.stderr.write(`image path (WebGPU) ${JSON.stringify({ timings, seams, peaks })}\n`);
});
