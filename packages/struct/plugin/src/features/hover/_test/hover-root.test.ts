/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ModifiersKeys } from '@molstar/core/util/input/input-observer';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import type { HoverModel } from '../../../models/hover.js';
import { countsOf } from '../../../selection/reader.js';
import { atomLoci, hover, Leave, type PointerTestPlugin, pointerTestPlugin } from './pointer-fixture.js';

// A component's pick read on the scene's structure (plugin › Interaction › Granularity): the hover's atoms and its
// label are the structure's at the hover level, never the component's.
let p: PointerTestPlugin;
let component: Structure;
beforeAll(async () => {
  p = await pointerTestPlugin({
    config: { interaction: { granularity: { hover: 'structure', select: 'structure' } } },
  });
  const cells = p.engine.state.data.cells;
  const ref = [...cells.keys()].find((r) => {
    const data = cells.get(r)!.obj?.data as Structure | undefined;
    return data !== p.structure && data?.root === p.structure;
  })!;
  component = cells.get(ref)!.obj!.data as Structure;
});
afterAll(() => p.dispose());

describe('a component’s pick at the structure level', () => {
  it('lights and labels the whole structure', async () => {
    // the polymer component holds fewer atoms than the structure (1CBS's ligand and water)
    expect(component.elementCount).toBeLessThan(p.structure.elementCount);
    hover(p.engine, {
      current: { loci: atomLoci(component, 3) },
      buttons: 0,
      button: 0,
      modifiers: ModifiersKeys.None,
    });
    const loci = (p.models.hover as HoverModel).loci()!;
    expect(loci.structure).toBe(p.structure);
    expect(StructureElement.Loci.size(loci)).toBe(p.structure.elementCount);
    const residues = countsOf(StructureElement.Loci.all(p.structure)).residues;
    expect(p.models.hover.current.value!.label).toContain(`${residues} residues`);
    hover(p.engine, Leave);
  });
});
