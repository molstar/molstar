/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { waitForGpuCommandsComplete } from '../context.js';

// A wait on the GPU's commands settles after a context loss: a fence made before the loss is never signalled, and its
// poll ran forever.

class FakeWebGL2 {
  SYNC_GPU_COMMANDS_COMPLETE = 1;
  SYNC_STATUS = 2;
  SIGNALED = 3;
  UNSIGNALED = 4;
  lost = false;
  polls = 0;
  fenceSync() {
    return {};
  }
  getSyncParameter() {
    this.polls += 1;
    return this.UNSIGNALED;
  }
  deleteSync() {}
  isContextLost() {
    return this.lost;
  }
}

describe('waiting for the GPU commands on WebGL2', () => {
  it('settles once the context is lost under a fence that never signals', async () => {
    vi.stubGlobal('WebGL2RenderingContext', FakeWebGL2);
    const gl = new FakeWebGL2();
    let settled = false;
    const wait = waitForGpuCommandsComplete(gl as any).then(() => {
      settled = true;
    });
    await vi.waitFor(() => expect(gl.polls).toBeGreaterThan(2));
    expect(settled).toBe(false);
    gl.lost = true;
    await vi.waitFor(() => expect(settled).toBe(true), { timeout: 500 });
    await wait;
  });
});
