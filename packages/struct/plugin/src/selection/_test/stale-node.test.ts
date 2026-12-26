/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { Focus } from '../../features/focus/index.js';
import { Selection } from '../../features/selection/index.js';
import { load1cbs, type SceneTestPlugin, sceneFeatures, sceneTestPlugin } from '../../models/_test/scene-fixture.js';
import { QueryLanguages } from '../languages.js';
import type { StructTargetReader } from '../reader.js';

// A node's target kept past its node (plugin › Targets, snapshot): what the focus stores of `@<component>` is the
// component's own target, so the component rebuilt (removed, made again with another ref) leaves no stale ref behind:
// "No structure or component '<ref>'" from whatever reads the focus afterwards.
let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), QueryLanguages, Selection, Focus] });
  one = await load1cbs(p.engine);
  await p.settle();
});
afterAll(() => p.dispose());

describe('a combine of nodes', () => {
  it('stores each node’s target and keeps their structures', async () => {
    await p.run('focus.set', {
      // the structure's node (the polymer's is removed by the test below, in either order)
      target: { select: { combine: 'intersect', of: [{ node: one.structure }, { address: 'A:10' }] } },
    });
    const stored = p.models.focus.state!.target;
    expect(stored.select).toEqual({ combine: 'intersect', of: [{ all: true }, { address: 'A:10' }] });
    expect(stored.structures).toEqual([one.structure]);
    await p.run('focus.clear');
  });
});

describe('a focus on a component that goes', () => {
  it('stores the component’s target; reading the focus and focusing again after it went never errs', async () => {
    await p.run('focus.set', { target: `@${one.polymer}` });
    const stored = p.models.focus.state!.target;
    expect(JSON.stringify(stored)).not.toContain(one.polymer);
    expect(stored.structures).toEqual([one.structure]);
    // the scene rebuilt: the component removed (a preset's rebuild makes it again under another ref)
    await p.run('component.remove', { ref: one.polymer });
    await p.run('selection.set', { target: 'focus' });
    expect(p.models.selection.summary.value.count.residues).toBeGreaterThan(100);
    await p.run('focus.clear');
    await p.run('focus.again');
    expect(p.models.focus.state).toBeDefined();
  });
});

describe('a target whose structure is gone', () => {
  it('says so where its atoms are read', () => {
    const target = { structures: ['gone'], select: { address: 'A:10' } };
    expect(() => (p.plugin.targets as unknown as StructTargetReader).resolveLoci(target as never)).toThrow(
      'The structure it is in is no longer there',
    );
  });
});
