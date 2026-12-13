/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The headless renderer as a canvas host: its kind and size before any view, nothing native loaded until `create`.

import { describe, expect, it } from 'vitest';
import { headlessCanvasHost } from '../headless-canvas-host.js';

describe('headlessCanvasHost', () => {
  it('is a headless host of 640 × 480 unless sized', () => {
    const host = headlessCanvasHost();
    expect(host.kind).toBe('headless');
    expect(host.size.value).toEqual([640, 480]);
    expect(headlessCanvasHost({ width: 64, height: 48 }).size.value).toEqual([64, 48]);
  });

  it('rejects at create, not when made, without a working native module', async () => {
    // a `gl` that is no module: the renderer fails at create, not when the host is made
    const host = headlessCanvasHost({ modules: { gl: undefined as never } });
    await expect(host.create()).rejects.toThrow();
  });
});
