/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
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

  it('blob-surface is added to a component on first use and drawn', async () => {
    const r = await p.run('representation.set', { target: `@${one.polymer}`, type: 'blob-surface' });
    expect(r.changed, r.message).toBe(true);
    const [cell] = reprCells('blob-surface');
    expect(cell?.status).toBe('ok');
    expect((cell.obj?.data as Repr).repr!.renderObjects.length).toBeGreaterThan(0);
  });

  it("polyhedron is added on first use and drawn: 1TUP's zinc sites, coordinated by cysteines and a histidine", async () => {
    await clearScene(p.engine);
    const engine = p.engine;
    const bytes = new Uint8Array(
      readFileSync(new URL('../../../../../../../data/examples/1tup.bcif', import.meta.url)),
    );
    const data = await engine.builders.data.rawData({ data: bytes, label: '1tup' });
    const trajectory = await engine.builders.structure.parseTrajectory(data, 'mmcif');
    const model = await engine.builders.structure.createModel(trajectory);
    const structure = await engine.builders.structure.createStructure(model);
    await p.settle();
    const r = await p.run('representation.set', {
      target: { structures: [structure.ref], select: { all: true } },
      type: 'polyhedron',
    });
    expect(r.changed, r.message).toBe(true);
    const [cell] = reprCells('polyhedron');
    expect(cell?.status).toBe('ok');
    const repr = (cell.obj?.data as Repr).repr!;
    // the polyhedra's triangles (a protein without a coordinated metal, 1CBS, draws none)
    expect(repr.renderObjects.length).toBeGreaterThan(0);
    const drawn = repr.renderObjects as unknown as { values: { drawCount: { ref: { value: number } } } }[];
    expect(drawn[0].values.drawCount.ref.value).toBeGreaterThan(0);
  });
});
