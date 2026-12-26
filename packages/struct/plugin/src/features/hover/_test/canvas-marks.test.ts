/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { MarkerAction } from '@molstar/core/util/marker-action';
import type { Representation } from '@molstar/graphics/repr/representation';
import { Loci } from '@molstar/model/model/loci';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Unit } from '@molstar/model/model/structure/structure/unit';
import { Bond } from '@molstar/model/model/structure/structure/unit/bonds';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { ModifiersKeys } from '@molstar/core/util/input/input-observer';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import type { ClickEvent } from '../../../events/types.js';
import type { StructView } from '../../../plugin.js';
import type { StructTargetReader } from '../../../selection/reader.js';
import { standInCanvasHost } from '../../canvas/_test/stand-in.js';
import { atomLoci, click, hover, Leave, type PointerTestPlugin, pointerTestPlugin } from './pointer-fixture.js';

// The marks on the canvas (plugin › Engine bridge; plugin › Interaction › Granularity): the
// canvas picks a representation's atoms, a component's substructure; the hover is lit, the selection marked, a click
// runs its command with a target on the scene's structure.
let p: PointerTestPlugin;
let polymer: string;
/** The polymer component's structure: what the cartoon draws and the canvas picks. */
let component: Structure;
const marks: [Representation.Loci, MarkerAction][] = [];
let standIn: ReturnType<typeof standInCanvasHost>;
let view: StructView;
const clicks: ClickEvent[] = [];
beforeAll(async () => {
  p = await pointerTestPlugin();
  standIn = standInCanvasHost();
  (standIn.canvas3d as { mark: unknown }).mark = (l: Representation.Loci, a: MarkerAction) => marks.push([l, a]);
  view = await p.plugin.attachCanvas(standIn.host);
  p.plugin.on('click', (e) => clicks.push(e));
  const cells = p.engine.state.data.cells;
  polymer = [...cells.keys()].find((ref) => {
    const data = cells.get(ref)!.obj?.data;
    return data !== p.structure && (data as Structure | undefined)?.root === p.structure;
  })!;
  component = cells.get(polymer)!.obj!.data as Structure;
});
afterAll(() => p.dispose());
afterEach(async () => {
  hover(p.engine, Leave);
  await p.run('selection.clear').catch(() => undefined);
  await p.run('focus.clear').catch(() => undefined);
  await p.settle();
  marks.length = 0;
  clicks.length = 0;
});

const last = (action: MarkerAction) => marks.filter(([, a]) => a === action).at(-1)?.[0];
/** The engine's atoms of a pick at a level: on the scene's structure. */
const residueOf = (loci: StructureElement.Loci) => Loci.normalize(loci, 'residue') as StructureElement.Loci;
const same = (a: Loci | undefined, b: StructureElement.Loci) =>
  !!a && StructureElement.Loci.is(a) && StructureElement.Loci.areEqual(a, b);

describe('the canvas marks', () => {
  it("a hover of a component's atom lights its residue on the canvas", async () => {
    expect(component).not.toBe(p.structure);
    const pick = atomLoci(component, 30);
    hover(p.engine, { current: { loci: pick }, buttons: 0, button: 0, modifiers: ModifiersKeys.None });
    await p.settle();
    expect(same(last(MarkerAction.Highlight)?.loci, residueOf(pick))).toBe(true);
    expect(p.models.hover.current.value?.target?.structures).toEqual([p.structureRef]);
    hover(p.engine, Leave);
    await p.settle();
    expect(marks.at(-1)?.[1]).toBe(MarkerAction.RemoveHighlight);
  });

  it('a hovered bond lights and labels its atoms at the hover level, as v5 converts it; a click takes them too', async () => {
    const unit = component.units[0] as Unit.Atomic;
    // a peptide bond: its two atoms in two residues
    const { a, b } = unit.bonds;
    let k = 0;
    while (unit.residueIndex[unit.elements[a[k]]] === unit.residueIndex[unit.elements[b[k]]]) k++;
    const ai = a[k] as StructureElement.UnitIndex;
    const bi = b[k] as StructureElement.UnitIndex;
    const bond = Bond.Loci(component, [
      Bond.Location(component, unit, ai, component, unit, bi),
      Bond.Location(component, unit, bi, component, unit, ai),
    ]);
    const atoms = Bond.toStructureElementLoci(bond);
    hover(p.engine, { current: { loci: bond }, buttons: 0, button: 0, modifiers: ModifiersKeys.None });
    await p.settle();
    expect(same(last(MarkerAction.Highlight)?.loci, residueOf(atoms))).toBe(true);
    const h = p.models.hover.current.value!;
    expect(h.target?.structures).toEqual([p.structureRef]);
    expect(p.plugin.targets.resolve(h.target!).count.residues).toBe(2);
    // where, then how many: the selection's words (plugin › Selection, Words)
    expect(h.label).toMatch(/(^|\n)A \d+–\d+ · 2 residues(\n|$)/);
    // its first atom alone is another hover (one residue)
    hover(p.engine, {
      current: { loci: atomLoci(component, ai) },
      buttons: 0,
      button: 0,
      modifiers: ModifiersKeys.None,
    });
    expect(p.plugin.targets.resolve(p.models.hover.current.value!.target!).count.residues).toBe(1);
    click(p.engine, bond as never);
    await p.settle();
    expect(clicks.at(-1)?.target?.structures).toEqual([p.structureRef]);
  });

  it('the selection is marked, and on a representation made after it', async () => {
    await p.run('selection.set', { target: 'A:5-12' });
    await p.settle();
    const selected = (p.plugin.targets as StructTargetReader).resolveLoci('A:5-12').loci.get(p.structureRef)!;
    expect(same(last(MarkerAction.Select)?.loci, selected)).toBe(true);
    marks.length = 0;
    const added = await p.engine.builders.structure.representation.addRepresentation(polymer, {
      type: 'ball-and-stick',
    });
    await p.settle();
    // written again from the plugin's selection: the structure's marks cleared, then its selection
    expect(marks[0][1]).toBe(MarkerAction.Deselect);
    expect(marks.at(-1)![1]).toBe(MarkerAction.Select);
    expect(same(last(MarkerAction.Select)?.loci, selected)).toBe(true);
    await p.engine.build().delete(added.ref).commit();
  });

  it('a view attached again: the highlight from before cleared, the selection changed while detached marked', async () => {
    hover(p.engine, {
      current: { loci: atomLoci(component, 30) },
      buttons: 0,
      button: 0,
      modifiers: ModifiersKeys.None,
    });
    await p.settle();
    expect(last(MarkerAction.Highlight)).toBeDefined();
    view.dispose();
    await p.run('selection.set', { target: 'A:20-24' });
    hover(p.engine, Leave);
    await p.settle();
    marks.length = 0;
    view = await p.plugin.attachCanvas(standIn.host);
    await p.settle();
    // every highlight and select mark on the reused representations cleared, then the model's drawn
    expect(marks.some(([l, a]) => a === MarkerAction.RemoveHighlight && l.loci.kind === 'every-loci')).toBe(true);
    expect(marks.some(([l, a]) => a === MarkerAction.Deselect && l.loci.kind === 'every-loci')).toBe(true);
    expect(last(MarkerAction.Highlight)).toBeUndefined();
    const selected = (p.plugin.targets as StructTargetReader).resolveLoci('A:20-24').loci.get(p.structureRef)!;
    expect(same(last(MarkerAction.Select)?.loci, selected)).toBe(true);
  });

  for (const [what, params] of [
    // a type change the transformer cannot apply in place: a new representation object
    ['recreated by an update', { type: { name: 'ball-and-stick', params: {} } }],
    // the same representation, its geometry rebuilt under the same structure
    ['rebuilt in place', { type: { name: 'cartoon', params: { sizeFactor: 0.4 } } }],
  ] as const) {
    it(`a representation ${what} keeps the selection's marks`, async () => {
      const cells = p.engine.state.data;
      const cartoon = [...(cells.tree.children.get(polymer)?.values() ?? [])][0];
      const before = cells.cells.get(cartoon)!.transform.params;
      await p.run('selection.set', { target: 'A:30-33' });
      await p.settle();
      marks.length = 0;
      await p.engine
        .build()
        .to(cartoon)
        .update(params as never)
        .commit();
      await p.settle();
      const selected = (p.plugin.targets as StructTargetReader).resolveLoci('A:30-33').loci.get(p.structureRef)!;
      expect(marks.at(-1)?.[1]).toBe(MarkerAction.Select);
      expect(same(last(MarkerAction.Select)?.loci, selected)).toBe(true);
      await p.engine
        .build()
        .to(cartoon)
        .update(before as never)
        .commit();
    });
  }

  it('the bridge reads no selection and marks nothing of it: the selection’s reaction does', () => {
    const bridge = readFileSync(fileURLToPath(new URL('../../../engine/bridge.ts', import.meta.url)), 'utf8');
    expect(bridge).not.toMatch(/from '\.\.\/selection\//);
    expect(bridge).not.toContain('managers.structure.selection');
    expect(bridge).not.toContain('MarkerAction');
  });

  it("a click on a component's residue focuses that residue of the structure", async () => {
    const pick = atomLoci(component, 200);
    click(p.engine, pick);
    await p.settle();
    const e = clicks.at(-1)!;
    expect(e).toMatchObject({ command: 'focus.toggle' });
    expect(e.target?.structures).toEqual([p.structureRef]);
    const reader = p.plugin.targets as StructTargetReader;
    expect(same(reader.resolveLoci(e.target!).loci.get(p.structureRef), residueOf(pick))).toBe(true);
    expect(p.models.focus.current.value).toBeDefined();
  });
});
