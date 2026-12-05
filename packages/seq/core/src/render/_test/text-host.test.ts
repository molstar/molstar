/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A text under its host's options (`FrameInput.fillHeight`, `textDensity`): with no `height` it fills the room the
// host gives (its lines scrolling inside past it), a text shorter than the room keeps its content's height, a `height`
// of its own wins; `compact` makes its lines shorter.

import { describe, expect, it } from 'vitest';
import type { TextPlacement } from '../index.js';
import { p53TextSpec } from './fixtures.js';
import { settle } from './helpers.js';

const Size = { width: 720, height: 2000 };
const placementOf = (f: Awaited<ReturnType<Awaited<ReturnType<typeof settle>>['frame']>>) =>
  f.layout.sections[0].placement as TextPlacement;

describe('a text under its host', () => {
  it('fills the room it is given, its lines scrolling inside past it; `section.maxPx` caps it otherwise', async () => {
    const s = await settle(p53TextSpec());
    const capped = placementOf(await s.frame({ size: Size }));
    const content = capped.contentHeight;
    expect(capped.box.height).toBe(Math.min(content, 600));
    expect(content).toBeGreaterThan(200);
    const filled = placementOf(await s.frame({ size: Size, fillHeight: 160 }));
    const top = filled.box.y;
    expect(filled.box.height).toBeCloseTo(160 - top - 8, 6);
    expect(filled.contentHeight).toBe(content);
    // more room than its content: its content's height, never more
    const roomy = placementOf(await s.frame({ size: Size, fillHeight: content + 500 }));
    expect(roomy.box.height).toBe(content);
  });

  it('`compact`: shorter lines, the same breaking', async () => {
    const s = await settle(p53TextSpec());
    // read each frame's numbers before the next (a placement is reused)
    const read = (p: TextPlacement) => ({
      per: p.geometry!.unitsPerLine,
      pitch: p.geometry!.lineHeight + p.geometry!.lineGap,
    });
    const regular = read(placementOf(await s.frame({ size: Size })));
    const compact = read(placementOf(await s.frame({ size: Size, textDensity: 'compact' })));
    expect(compact.per).toBe(regular.per);
    expect(compact.pitch).toBeLessThan(regular.pitch * 0.8);
  });
});
