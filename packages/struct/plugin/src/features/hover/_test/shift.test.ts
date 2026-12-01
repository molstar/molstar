/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The one Shift gesture (plugin › Selection › Extend): with Shift held, every surface's hover lights what a Shift+click
// would add (the span from the last pick to the hovered atoms, the selection's `extendSpan`); the click extends to it.
// The canvas tells Shift by its pointer, a surface without one (the band, a row) or the viewer's keys by `hover.shift`.

import { ModifiersKeys } from '@molstar/core/util/input/input-observer';
import { Interval } from '@molstar/core/data/int/interval';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { applyGranularity } from '../../../selection/pick.js';
import type { StructTargetReader } from '../../../selection/reader.js';
import { spanBetween } from '../../../selection/sel.js';
import { click, hover, Leave, type PointerTestPlugin, pointerTestPlugin } from './pointer-fixture.js';

let p: PointerTestPlugin;
beforeAll(async () => {
  p = await pointerTestPlugin();
});
afterAll(() => p.dispose());
afterEach(async () => {
  hover(p.engine, Leave);
  await p.run('hover.shift', { on: false });
  await p.run('hover.clear');
  await p.run('selection.clear').catch(() => undefined);
  await p.settle();
});

const reader = () => p.plugin.targets as StructTargetReader;
const residues = (loci: StructureElement.Loci) =>
  StructureElement.Loci.size(StructureElement.Loci.extendToWholeResidues(loci));
/** The residue of `address`'s atoms on the structure, as a target's loci. */
const at = (address: string) => reader().resolveLoci(address).loci.get(p.structureRef)!;
const shiftHover = (loci: StructureElement.Loci, shift: boolean) =>
  hover(p.engine, {
    current: { loci },
    buttons: 0,
    button: 0,
    modifiers: { ...ModifiersKeys.None, shift },
  });

describe('the Shift gesture (plugin › Selection › Extend)', () => {
  it('canvas: with Shift held the hover lights the span a Shift+click adds; the click extends to exactly it', async () => {
    await p.run('selection.set', { target: 'A:10' });
    const h = p.engine.managers.interactivity.lociHighlights;
    const write = vi.spyOn(h, 'highlight');
    const to = StructureElement.Loci.firstResidue(at('A:20'));
    // no Shift: the hovered residue alone
    shiftHover(to, false);
    await p.settle();
    expect(p.models.hover.shift.value).toBe(false);
    const plain = write.mock.calls.at(-1)![0].loci as StructureElement.Loci;
    // Shift pressed over the same atom: the span from the last pick (A:10) to A:20, written again
    shiftHover(to, true);
    await p.settle();
    expect(p.models.hover.shift.value).toBe(true);
    const preview = write.mock.calls.at(-1)![0].loci as StructureElement.Loci;
    expect(residues(preview)).toBeGreaterThan(residues(plain));
    // the click extends to what was lit: the selection is A:10 and the span
    click(p.engine, to, { shift: true });
    await p.settle();
    const selected = p.models.selection.parts.value.get(p.structureRef)!;
    expect(StructureElement.Loci.isSubset(selected, preview)).toBe(true);
    expect(StructureElement.Loci.size(selected)).toBe(StructureElement.Loci.size(preview));
    write.mockRestore();
  });

  it('a surface without a pointer (the band, a row): `hover.shift` lights the span over its hover; transient', async () => {
    await p.run('selection.set', { target: 'A:10' });
    const steps = p.models.history.steps.value.length;
    const h = p.engine.managers.interactivity.lociHighlights;
    const write = vi.spyOn(h, 'highlight');
    await p.run('hover.set', { target: 'A:30', surface: 'sequence' });
    await p.settle();
    const plain = write.mock.calls.at(-1)![0].loci as StructureElement.Loci;
    expect(residues(plain)).toBe(StructureElement.Loci.size(StructureElement.Loci.extendToWholeResidues(at('A:30'))));
    await p.run('hover.shift', { on: true });
    await p.settle();
    const preview = write.mock.calls.at(-1)![0].loci as StructureElement.Loci;
    // A:10 to A:30: more than the one residue
    expect(residues(preview)).toBeGreaterThan(residues(plain));
    expect(StructureElement.Loci.isSubset(preview, at('A:20'))).toBe(true);
    // let go: the hovered residue again
    await p.run('hover.shift', { on: false });
    await p.settle();
    expect(StructureElement.Loci.areEqual(write.mock.calls.at(-1)![0].loci as StructureElement.Loci, plain)).toBe(true);
    expect(p.models.history.steps.value.length).toBe(steps);
    write.mockRestore();
  });

  it('nothing picked yet: the preview is the hovered atoms (a Shift+click adds them alone)', async () => {
    const h = p.engine.managers.interactivity.lociHighlights;
    const write = vi.spyOn(h, 'highlight');
    await p.run('hover.set', { target: 'A:30', surface: 'sequence' });
    await p.run('hover.shift', { on: true });
    await p.settle();
    const preview = write.mock.calls.at(-1)![0].loci as StructureElement.Loci;
    expect(StructureElement.Loci.areEqual(preview, StructureElement.Loci.extendToWholeResidues(at('A:30')))).toBe(true);
    write.mockRestore();
  });

  it('Shift held, a move within the hovered residue: no span made, nothing written again', async () => {
    await p.run('selection.set', { target: 'A:10' });
    const residue = at('A:20');
    const atoms = StructureElement.Loci.toStructure(residue).elementCount;
    shiftHover(StructureElement.Loci.firstElement(residue), true);
    await p.settle();
    const span = vi.spyOn(p.models.selection, 'extendSpan');
    const write = vi.spyOn(p.engine.managers.interactivity.lociHighlights, 'highlight');
    const unit = residue.elements[0];
    for (let i = 0; i < Math.min(atoms, 4); i++) {
      const one = OrderedSet.getAt(unit.indices, i);
      shiftHover(
        StructureElement.Loci(residue.structure, [{ unit: unit.unit, indices: OrderedSet.ofSingleton(one) }]),
        true,
      );
      await p.settle();
    }
    expect(span).not.toHaveBeenCalled();
    expect(write).not.toHaveBeenCalled();
    span.mockRestore();
    write.mockRestore();
  });

  it('the span’s ends on whole residues: a range as it is (no copy), the same atoms as the level makes', async () => {
    const from = at('A:10');
    const to = at('A:40');
    const span = spanBetween(from, to, 'residue');
    expect(span.elements[0].indices).toSatisfy((x: unknown) => Interval.is(x as never));
    expect(StructureElement.Loci.areEqual(span, applyGranularity(span, 'residue'))).toBe(true);
  });
});
