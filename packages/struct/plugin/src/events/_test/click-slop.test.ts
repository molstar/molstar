/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { DefaultClickSlop } from '@molstar/core/util/input/input-observer';
import { standInCanvasHost } from '../../features/canvas/_test/stand-in.js';
import { testStructPlugin } from '../../testing.js';

// One click slop for the canvas and the forwarded gestures (plugin › Events › Pointer): the bridge gives the attached
// canvas's input `config.interaction.clickSlopPx`; XR keeps the engine's.

describe('config.interaction.clickSlopPx reaches the canvas', () => {
  it('the defaults: 4 px, 10 on touch; XR the engine’s', async () => {
    const p = await testStructPlugin();
    try {
      const standIn = standInCanvasHost();
      await p.attachCanvas(standIn.host);
      expect(standIn.input.clickSlop).toEqual({ pointer: 4, touch: 10, xr: DefaultClickSlop.xr });
    } finally {
      await p.dispose();
    }
  });

  it('a configured slop: the canvas and a forwarded press agree on a 5 px move', async () => {
    const p = await testStructPlugin({ config: { interaction: { clickSlopPx: { pointer: 6, touch: 12 } } } });
    try {
      const standIn = standInCanvasHost();
      await p.attachCanvas(standIn.host);
      expect(standIn.input.clickSlop).toEqual({ pointer: 6, touch: 12, xr: DefaultClickSlop.xr });
      const forwarded = p.input.gesture({
        surface: 'scene',
        gesture: 'click',
        target: { structures: [] },
        down: [100, 100],
        page: [105, 100],
        pointer: 'mouse',
      });
      expect(forwarded.click).toBe(true);
    } finally {
      await p.dispose();
    }
  });
});
