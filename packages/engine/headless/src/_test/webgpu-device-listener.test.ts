/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { createWebGPUContext, requestWebGPUDevice } from '@molstar/graphics/gl/contexts/webgpu';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

// A destroyed WebGPU context leaves nothing of itself on its device: Dawn's Node.js bindings keep the device by a
// handle of their own, also destroyed, and the error listener's scope was the whole context (every context of a test
// run held to its end: a software adapter's memory, in RAM, ran out)
describe.skipIf(!WebGPU.module)('a destroyed WebGPU context', () => {
  it('removes its error listener from its device', async () => {
    // the module's globals (usage flags) set up as for the plugin
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    try {
      const gpu = WebGPU.module!.create([]);
      const device = (await requestWebGPUDevice('default', gpu))!;
      const added = vi.spyOn(device, 'addEventListener');
      const removed = vi.spyOn(device, 'removeEventListener');
      // `gpu` kept alive with the context: collected while its device is in use (the probes' reads pending), Dawn's
      // Node.js bindings crash (an access violation)
      const ctx = createWebGPUContext(device, {
        width: 16,
        height: 16,
        ownsDevice: true,
        requestDevice: () => requestWebGPUDevice('default', gpu),
      });
      const listeners = added.mock.calls.filter(([type]) => type === 'uncapturederror').map(([, l]) => l);
      expect(listeners).toHaveLength(1);
      // the device probes (render bundles, viewports) read back first: a device destroyed under their pending maps
      // aborted the worker on CI's Linux runner (SIGABRT, Dawn)
      await ctx.resources.pending.whenReady();
      ctx.destroy();
      expect(removed.mock.calls.filter(([type]) => type === 'uncapturederror').map(([, l]) => l)).toEqual(listeners);
    } finally {
      plugin.dispose();
    }
  });
});
