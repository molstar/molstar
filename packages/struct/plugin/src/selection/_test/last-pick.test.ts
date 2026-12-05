/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Shift+click's anchor (plugin › Selection, Extend): every pick sets it, the band's and Scene's `selection.set` too; a
// selection made by no pick (a restore, a replace, a structure's new version) leaves none.

import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { Selection } from '../../features/selection/index.js';
import {
  clearScene,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../models/_test/scene-fixture.js';
import { QueryLanguages } from '../languages.js';
import { bundleTarget } from '../pick.js';

let p: SceneTestPlugin;
let structure: string;
let polymer: string;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), QueryLanguages, Selection] });
});
afterAll(() => p.dispose());
afterEach(async () => {
  await p.run('selection.clear').catch(() => undefined);
  await clearScene(p.engine);
});

async function load() {
  const one = await load1cbs(p.engine);
  await p.settle();
  structure = one.structure;
  polymer = one.polymer;
}

const at = (address: string) => ({ structures: [structure], select: { address } });
const residues = () => p.models.selection.summary.value.count.residues;
const last = () => p.models.selection.lastPicked.value;

describe('Shift+click’s anchor', () => {
  it('a restore leaves no anchor: Shift+click after Previous takes its target alone, not a span from the pick before', async () => {
    await load();
    await p.run('selection.set', { target: at('A:10') });
    await p.run('selection.set', { target: at('A:20') });
    expect(last()).toBeDefined();
    await p.run('selection.previous');
    expect(residues()).toBe(1);
    expect(last()).toBeUndefined();
    await p.run('selection.extend', { target: at('A:30') });
    // A 10 and A 30 only: no span from A 20
    expect(residues()).toBe(2);
  });

  it('a replace (invert, expand, around) leaves no anchor', async () => {
    await load();
    await p.run('selection.set', { target: at('A:20') });
    await p.run('selection.expand', { by: 'chain' });
    expect(last()).toBeUndefined();
  });

  it('the band’s pick (a bundle) and Scene’s Select (a node) set it', async () => {
    await load();
    // the band sends the residues' atoms as a bundle (plugin › Sequence, Link)
    await p.run('selection.set', { target: at('A:40') });
    const l = p.models.selection.lociOf(structure)!;
    await p.run('selection.clear');
    expect(last()).toBeUndefined();
    await p.run('selection.set', { target: bundleTarget(structure, l) });
    expect(last()).toBeDefined();
    await p.run('selection.clear');
    expect(last()).toBeUndefined();
    await p.run('selection.set', { target: { select: { node: polymer } } });
    expect(last()).toBeDefined();
  });
});
