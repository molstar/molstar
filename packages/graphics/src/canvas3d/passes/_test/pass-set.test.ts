/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { DpoitPass } from '../dpoit.js';
import { PassRegistry, type PassSet } from '../pass-set.js';
import { WboitPass } from '../wboit.js';

describe('PassRegistry', () => {
  it('adds the passes of a set, counted, removed with the last removal, with an event on each change', () => {
    const registry = new PassRegistry({ dpoit: DpoitPass });
    let changes = 0;
    registry.changed.subscribe(() => changes++);
    expect(registry.has('dpoit')).toBe(true);
    expect(registry.has('wboit')).toBe(false);

    registry.add({ wboit: WboitPass });
    registry.add({ wboit: WboitPass, dpoit: DpoitPass });
    expect(registry.get('wboit')).toBe(WboitPass);
    expect(changes).toBe(1);

    registry.remove({ wboit: WboitPass });
    expect(registry.has('wboit')).toBe(true);
    registry.remove({ wboit: WboitPass, dpoit: DpoitPass });
    expect(registry.has('wboit')).toBe(false);
    // given at creation and added once: removed with the second removal
    expect(registry.has('dpoit')).toBe(true);
    registry.remove({ dpoit: DpoitPass });
    expect(registry.has('dpoit')).toBe(false);
    expect(changes).toBe(3);
  });

  it('rejects another class of a kind present, adding nothing', () => {
    const registry = new PassRegistry({ wboit: WboitPass });
    const Other = class extends WboitPass {} as unknown as NonNullable<PassSet['wboit']>;
    expect(registry.findConflict({ wboit: Other })).toBe(
      "Canvas pass 'wboit' is already present as a different class.",
    );
    expect(() => registry.add({ dpoit: DpoitPass, wboit: Other })).toThrow();
    expect(registry.has('dpoit')).toBe(false);
    // another class of a kind is not removed by a removal of the class present
    registry.remove({ wboit: Other });
    expect(registry.get('wboit')).toBe(WboitPass);
  });
});
