/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ModifiersKeys } from '@molstar/core/util/input/input-observer';
import { MarkerAction } from '@molstar/core/util/marker-action';
import type { Representation } from '@molstar/graphics/repr/representation';
import { Loci } from '@molstar/model/model/loci';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { engineGranularity } from '../../../selection/pick.js';
import type { Granularity } from '../../../selection/types.js';
import { load1cbs, sceneFeatures, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { standInCanvasHost } from '../../canvas/_test/stand-in.js';
import { Hover } from '../index.js';
import { atomLoci, click, hover, Leave, type PointerTestPlugin, pointerTestPlugin } from './pointer-fixture.js';

// The picking level is one (plugin › Interaction › Granularity): the level chosen on the toolbar
// (`selection.set-granularity`) is the hover's highlight and the click's selection, at every level of the menu, through
// the canvas host, for a pick of a component's atoms.
let p: PointerTestPlugin;
let component: Structure;
const marks: [Representation.Loci, MarkerAction][] = [];
beforeAll(async () => {
  p = await pointerTestPlugin();
  const standIn = standInCanvasHost();
  (standIn.canvas3d as { mark: unknown }).mark = (l: Representation.Loci, a: MarkerAction) => marks.push([l, a]);
  await p.plugin.attachCanvas(standIn.host);
  const cells = p.engine.state.data.cells;
  const ref = [...cells.keys()].find((r) => {
    const data = cells.get(r)!.obj?.data as Structure | undefined;
    return data !== p.structure && data?.root === p.structure;
  })!;
  component = cells.get(ref)!.obj!.data as Structure;
});
afterAll(() => p.dispose());

const Levels: Granularity[] = ['element', 'residue', 'chain', 'entity', 'model', 'operator', 'structure'];
const at = (loci: StructureElement.Loci, g: Granularity) =>
  Loci.normalize(loci, engineGranularity(g)) as StructureElement.Loci;
const same = (a: Loci | undefined, b: StructureElement.Loci) =>
  !!a && StructureElement.Loci.is(a) && StructureElement.Loci.areEqual(a, b);

describe('the chosen picking level', () => {
  for (const [i, level] of Levels.entries()) {
    it(`${level}: the hover lights it and a click selects it`, async () => {
      await p.run('selection.set-granularity', { level });
      await p.run('selection.clear').catch(() => undefined);
      const pick = atomLoci(component, 40 + 30 * i);
      marks.length = 0;
      hover(p.engine, { current: { loci: pick }, buttons: 0, button: 0, modifiers: ModifiersKeys.None });
      await p.settle();
      const lit = marks.filter(([, a]) => a === MarkerAction.Highlight).at(-1)?.[0].loci;
      expect(same(lit, at(pick, level))).toBe(true);
      hover(p.engine, Leave);
      p.plugin.input.forget();
      click(p.engine, pick);
      await p.settle();
      expect(same(p.models.selection.parts.value.get(p.structureRef), at(pick, level))).toBe(true);
    });
  }
});

describe('without a Selection feature', () => {
  it("the hover takes `config.interaction.granularity.hover` (the picking level is the selection's only when composed)", async () => {
    const q = await sceneTestPlugin({
      features: [...sceneFeatures(), Hover],
      config: { interaction: { granularity: { hover: 'chain' } } },
    });
    try {
      await load1cbs(q.engine);
      await q.settle();
      const structure = [...q.engine.state.data.cells.values()].find((c) => c.obj?.type.name === 'Structure')!.obj!
        .data as Structure;
      hover(q.engine, {
        current: { loci: atomLoci(structure, 10) },
        buttons: 0,
        button: 0,
        modifiers: ModifiersKeys.None,
      });
      const t = q.models.hover.current.value!.target!;
      expect(q.plugin.targets.resolve(t).count.chains).toBe(1);
      expect(q.plugin.targets.resolve(t).count.residues).toBeGreaterThan(100);
      expect('selection' in q.models).toBe(false);
    } finally {
      await q.dispose();
    }
  });
});
