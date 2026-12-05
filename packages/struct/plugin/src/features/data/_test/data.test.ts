/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { Mmcif } from '@molstar/plugin/state/formats/trajectory/mmcif';
import { composeEngineSpec } from '../../../engine/spec.js';
import { sceneFeatures, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { Data } from '../index.js';

describe('the data feature', () => {
  it("brings mmCIF (BinaryCIF too) into the engine's registry", async () => {
    expect(composeEngineSpec([Data]).spec.registry).toEqual([Mmcif]);
    const p = await sceneTestPlugin();
    try {
      expect(p.engine.dataFormats.get('mmcif')).toBeDefined();
    } finally {
      p.dispose();
    }
  });

  it('`with` narrows its formats; the scene features compose without it', async () => {
    expect(Data.with({ formats: [] }).engine?.registry).toEqual([]);
    const p = await sceneTestPlugin({
      features: sceneFeatures().filter((f) => f.id !== 'data' && f.id !== 'data-loads'),
    });
    try {
      expect(() => p.engine.dataFormats.get('mmcif')).toThrow(/not registered/);
      expect(p.models.scene.roots.value).toEqual([]);
    } finally {
      p.dispose();
    }
  });
});
