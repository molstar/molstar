/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { Focus } from '../../features/focus/index.js';
import { Selection } from '../../features/selection/index.js';
import { load1cbs, type SceneTestPlugin, sceneFeatures } from '../../models/_test/scene-fixture.js';
import { sessionFeatures, sessionTestPlugin } from '../../session/_test/fixture.js';
import { QueryLanguages } from '../languages.js';

// The recent foci (plugin › Focus): forgotten when the session is cleared, kept when a structure is only removed (its undo reads them again).

let p: SceneTestPlugin;
beforeAll(async () => {
  p = await sessionTestPlugin({ features: sessionFeatures([...sceneFeatures(), QueryLanguages, Selection, Focus]) });
});
afterAll(() => p.dispose());

describe('focus history', () => {
  it('an cleared session forgets the recent foci: the next session’s structures do not show them', async () => {
    await load1cbs(p.engine, '1cbs-a');
    await p.settle();
    await p.run('focus.set', { target: 'ligand' });
    expect(p.models.focus.history.value).toHaveLength(1);
    await p.run('session.clear', { confirm: true });
    await p.settle();
    expect(p.models.focus.history.value).toEqual([]);
    expect(p.models.focus.state).toBeUndefined();
  });
});
