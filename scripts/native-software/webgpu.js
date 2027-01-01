/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The `webgpu` package on Windows' software renderer: `native.mjs test webgpu --software` puts this folder before the
// installed package in `NODE_PATH`, where the tests look for it. Only the adapter differs

import { create as createDawn } from '../../.cache/native/node_modules/webgpu/index.js';

export * from '../../.cache/native/node_modules/webgpu/index.js';

// by name: Dawn's bindings give no adapter for `forceFallbackAdapter`
const Software = ['backend=d3d12', 'adapter=Microsoft Basic Render Driver'];

// the sphere raster's 64-bit kernel takes some 100 s to compile there; without the feature its tests return early
const Hidden = new Set(['atomic-vec2u-min-max']);

export function create(options = []) {
  const gpu = createDawn([...options, ...Software]);
  const request = gpu.requestAdapter.bind(gpu);
  const requestAdapter = async (requestOptions) => {
    const adapter = await request(requestOptions);
    if (adapter) {
      const features = new Set([...adapter.features].filter((f) => !Hidden.has(f)));
      Object.defineProperty(adapter, 'features', { value: features });
    }
    return adapter;
  };
  // configurable: the tests' helper wraps it again (`keepWebGPUInstances`)
  Object.defineProperty(gpu, 'requestAdapter', { value: requestAdapter, configurable: true });
  return gpu;
}
