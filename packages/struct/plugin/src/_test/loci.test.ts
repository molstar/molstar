/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { load1cbs, type SceneTestPlugin, sceneTestPlugin } from '../models/_test/scene-fixture.js';
import { toLoci } from '../loci.js';

// `@molstar/struct-plugin/loci` (plugin › The plugin, Names): a resolved target as the engine's loci, by structure.
let p: SceneTestPlugin;
let structure: string;
beforeAll(async () => {
  p = await sceneTestPlugin();
  structure = (await load1cbs(p.engine)).structure;
  await p.settle();
});
afterAll(() => p.dispose());

describe('toLoci', () => {
  it('gives each structure the resolved atoms as a loci', () => {
    const resolved = p.plugin.targets.resolve('ligand');
    const loci = toLoci(p.plugin, resolved);
    expect([...loci.keys()]).toEqual([structure]);
    expect(StructureElement.Loci.size(loci.get(structure)!)).toBe(resolved.count.atoms);
    expect(resolved.count.atoms).toBe(22);
  });

  it('leaves out a structure the scene no longer has', () => {
    const resolved = p.plugin.targets.resolve('ligand');
    const gone = { ...resolved, byStructure: new Map([['gone', [...resolved.byStructure.values()][0]!]]) };
    expect(toLoci(p.plugin, gone).size).toBe(0);
  });
});
