/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { DefaultStructureRepresentations } from '@molstar/plugin/default-registry';
import { clearScene, load1cbs, type SceneTestPlugin, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { LazyRepresentations } from '../lazy.js';

// The look's representation types are v5's registry (plugin › Presets › Wrapped): the representation feature's three
// and the lazy ones, each its v5 entry; each added and drawn.

let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  p = await sceneTestPlugin();
});
afterAll(() => p.dispose());
beforeEach(async () => {
  one = await load1cbs(p.engine);
});
afterEach(() => clearScene(p.engine));

type Repr = { repr?: { renderObjects: readonly unknown[] } };
const reprCells = (type: string) =>
  [...p.engine.state.data.cells.values()].filter(
    (c) => (c.transform.params as { type?: { name?: string } } | undefined)?.type?.name === type,
  );

describe("v5's representation registry", () => {
  it("the representation feature's three and the lazy ones are v5's `DefaultStructureRepresentations`", async () => {
    const v5 = DefaultStructureRepresentations.structure!.representations!;
    const own = ['cartoon', 'ball-and-stick', 'spacefill'];
    expect([...own, ...Object.keys(LazyRepresentations)].sort()).toEqual(v5.map((r) => r.name).sort());
    // each lazy one is v5's own entry: its provider, its label
    for (const [name, r] of Object.entries(LazyRepresentations)) {
      const entry = await r.load();
      const provider = entry.structure!.representations!.find((x) => x.name === name);
      expect(provider, name).toBe(v5.find((x) => x.name === name));
      expect(r.label, name).toBe(provider!.label);
    }
  });

  it.each([
    ['blob-surface', 'polymer'],
    ['polyhedron', 'polymer'],
  ])('%s is added to a component on first use and drawn', async (type) => {
    const r = await p.run('representation.set', { target: `@${one.polymer}`, type });
    expect(r.changed, r.message).toBe(true);
    const [cell] = reprCells(type);
    expect(cell?.status, type).toBe('ok');
    const repr = (cell.obj?.data as Repr).repr!;
    expect(repr).toBeDefined();
    // a blob surface of the protein draws; 1CBS has no coordinated metal, so its polyhedra are none but drawn as such
    if (type === 'blob-surface') expect(repr.renderObjects.length).toBeGreaterThan(0);
  });
});
