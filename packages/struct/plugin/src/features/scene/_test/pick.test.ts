/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `scene.pick` (plugin › Interaction, Pick) headless: the attached canvas's pick pass stood in (what the canvas reads
// at a point or along a ray), the rest the plugin's: the atoms made a target at the level, its label, nothing for
// empty space or what is hidden.

import type { Vec2 } from '@molstar/core/math/linear-algebra';
import type { Ray3D } from '@molstar/core/math/geometry/primitives/ray3d';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import { Bond } from '@molstar/model/model/structure/structure/unit/bonds';
import { Volume } from '@molstar/model/model/volume/volume';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import type { LoadResult } from '../../../load/types.js';
import type { StructHighlightModel } from '../../../models/highlight.js';
import { nodeData } from '../../../selection/node-parts.js';
import { ccp4Map } from '../../../testing.js';
import { Volume as VolumeFeature } from '../../volume/index.js';
import { standInCanvasHost } from '../../canvas/_test/stand-in.js';
import { atomLoci, type PointerTestPlugin, pointerTestPlugin } from '../../hover/_test/pointer-fixture.js';
import type { PickedAtoms, PickedPart } from '../pick.js';

let p: PointerTestPlugin;
/** What the stood-in pick pass finds next, and where it was asked. */
let under: { loci: unknown; visible: boolean; transparency?: object } | undefined;
const asked: (Vec2 | Ray3D)[] = [];
beforeAll(async () => {
  p = await pointerTestPlugin({ features: [VolumeFeature] });
  const standIn = standInCanvasHost();
  Object.assign(standIn.canvas3d, {
    asyncIdentify: (at: Vec2 | Ray3D) => {
      asked.push(at);
      return {
        wait: async () =>
          under ? { id: { objectId: 1, instanceId: 0, groupId: 0 }, position: Vec3.create(1, 2, 3) } : undefined,
      };
    },
    getLoci: () => ({
      loci: under!.loci,
      repr: { state: { visible: under!.visible, transparency: under!.transparency } },
    }),
  });
  await p.plugin.attachCanvas(standIn.host);
  await p.settle();
});
afterAll(() => p.dispose());

const pick = (args: object) => p.plugin.commands.run('scene.pick', args);

describe('scene.pick', () => {
  it('an atom under a point: a target at the hover level, its label, where it hit; a read', async () => {
    under = { loci: atomLoci(p.structure, 0), visible: true };
    const steps = p.models.history.steps.value.length;
    const r = await pick({ point: [10, 20] });
    expect(r.ok).toBe(true);
    const v = r.value as PickedAtoms;
    expect(v.target.structures).toEqual([p.structureRef]);
    expect(v.label).toMatch(/\S/);
    expect(v.position).toEqual([1, 2, 3]);
    expect(Array.from(asked.at(-1) as Vec2)).toEqual([10, 20]);
    // the residue level by default: more than the atom
    const residue = p.plugin.targets.resolve(v.target).count.atoms;
    expect(residue).toBeGreaterThan(1);
    expect(p.models.history.steps.value.length).toBe(steps);
  });

  it("at the chosen picking level when none is asked: Chain picks the chain (the context menu's title and Focus)", async () => {
    await p.run('selection.set-granularity', { level: 'chain' });
    try {
      under = { loci: atomLoci(p.structure, 0), visible: true };
      const v = (await pick({ point: [10, 20] })).value as PickedAtoms;
      const count = p.plugin.targets.resolve(v.target).count;
      expect(count.chains).toBe(1);
      expect(count.residues).toBeGreaterThan(100);
      expect(v.label).not.toMatch(/^[A-Z]{3} \d/);
    } finally {
      await p.run('selection.set-granularity', { level: 'residue' });
      await p.run('selection.set-mode', { mode: 'interact' });
    }
  });

  it('at a level asked: one atom at element', async () => {
    under = { loci: atomLoci(p.structure, 0), visible: true };
    const v = (await pick({ point: [10, 20], granularity: 'element' })).value as PickedAtoms;
    expect(p.plugin.targets.resolve(v.target).count.atoms).toBe(1);
  });

  it('along a ray: the canvas is asked with the ray', async () => {
    under = { loci: atomLoci(p.structure, 3), visible: true };
    const r = await pick({ ray: { origin: [0, 0, 100], direction: [0, 0, -1] } });
    expect((r.value as PickedAtoms).target.structures).toEqual([p.structureRef]);
    expect(asked.at(-1)).toHaveProperty('origin');
  });

  it('nothing under the point: null, nothing changed', async () => {
    under = undefined;
    const r = await pick({ point: [1, 1] });
    expect(r).toMatchObject({ ok: true, value: null });
    expect(r.ok && r.result.changed).toBe(false);
  });

  it('a hidden object: nothing, though the pick buffer still holds it', async () => {
    under = { loci: atomLoci(p.structure, 0), visible: false };
    expect((await pick({ point: [10, 20] })).value).toBeNull();
  });

  it('a level not among the levels is refused by the stub, before the chunk runs', async () => {
    const r = await pick({ point: [0, 0], granularity: 'bogus' });
    expect(r).toMatchObject({ ok: false, code: 'invalid', field: 'granularity' });
  });

  it('a point or a ray, exactly one; another view is not found', async () => {
    expect(await pick({})).toMatchObject({ ok: false, code: 'invalid' });
    expect(await pick({ point: [0, 0], ray: { origin: [0, 0, 0], direction: [0, 0, 1] } })).toMatchObject({
      ok: false,
      code: 'invalid',
    });
    const other = await pick({ point: [0, 0], view: 'side' });
    expect(other).toMatchObject({ ok: false });
    expect(other.ok || other.detail?.code).toBe('struct.view.not-found');
  });

  it('a bond: its two atoms, made a target at the level', async () => {
    const unit = p.structure.units.find((u) => Unit.isAtomic(u) && u.bonds.edgeCount > 0) as Unit.Atomic;
    const { a, b } = unit.bonds;
    const bond = Bond.Location(p.structure, unit, a[0], p.structure, unit, b[0]);
    under = { loci: Bond.Loci(p.structure, [bond]), visible: true };
    const v = (await pick({ point: [10, 20], granularity: 'element' })).value as PickedAtoms;
    expect(p.plugin.targets.resolve(v.target).count.atoms).toBe(2);
  });

  it('a volume’s cell lit by a channel, as the menu on it asks, over the hover; gone with its node', async () => {
    const r = await p.plugin.commands.run('data.load-volume', { file: ccp4Map('lit.ccp4') });
    if (!r.ok) throw new Error(r.message);
    await p.settle();
    const node = (r.value as LoadResult).made.find((m) => m.kind === 'volume')!.ref;
    const lit = vi.spyOn(p.engine.managers.interactivity.lociHighlights, 'highlight');
    const last = () => lit.mock.calls.at(-1)?.[0].loci;
    await p.run('highlight.set', { channel: 'menu', part: { node, cells: [3] } });
    // (the kinds' code comes with the first)
    await vi.waitFor(async () => {
      await p.settle();
      expect(Volume.Cell.isLoci(last()!)).toBe(true);
    });
    const { highlight } = p.models as unknown as { highlight: StructHighlightModel };
    expect(highlight.parts.get('menu')).toMatchObject({ cells: [3] });
    // atoms in its place
    await p.run('highlight.set', {
      channel: 'menu',
      target: { structures: [p.structureRef], select: { address: 'A:12' } },
    });
    expect(highlight.parts.size).toBe(0);
    await p.run('highlight.set', { channel: 'menu', part: { node, cells: [4] } });
    expect(highlight.own.size).toBe(0);
    await p.run('volume.remove', { ref: node });
    await p.settle();
    expect(highlight.parts.size).toBe(0);
    lit.mockRestore();
  });

  it('a volume: its node’s part and label; hidden or of no node, nothing', async () => {
    const r = await p.plugin.commands.run('data.load-volume', { file: ccp4Map('blob.ccp4') });
    if (!r.ok) throw new Error(r.message);
    await p.settle();
    const ref = (r.value as LoadResult).made.find((m) => m.kind === 'volume')!.ref;
    const volume = nodeData(p.engine, ref, 'volume') as Volume;
    const loci = Volume.Cell.Loci(volume, [
      { indices: OrderedSet.ofSingleton(3 as never), instances: OrderedSet.ofSingleton(0 as never) },
    ]);
    under = { loci, visible: true };
    const v = (await pick({ point: [10, 20] })).value as PickedPart;
    expect(v).toMatchObject({ kind: 'volume', part: { node: ref, cells: [3] }, position: [1, 2, 3] });
    expect(v.target).toBeUndefined();
    expect(v.label).toBe(p.models.scene.get(ref)!.label);
    under = { loci, visible: false };
    expect((await pick({ point: [10, 20] })).value).toBeNull();
    under = { loci: Volume.Cell.Loci({ ...volume } as Volume, loci.elements), visible: true };
    expect((await pick({ point: [10, 20] })).value).toBeNull();
  });

  it('a target hidden by a transparency layer (a hide): nothing; a later clear over it shows it again', async () => {
    const atom = atomLoci(p.structure, 0);
    const hide = { loci: atom, value: 1 };
    under = { loci: atom, visible: true, transparency: { kind: 'element-loci', layers: [hide] } };
    expect((await pick({ point: [10, 20] })).value).toBeNull();
    under = {
      loci: atom,
      visible: true,
      transparency: { kind: 'element-loci', layers: [hide, { loci: atom, value: 0 }] },
    };
    expect((await pick({ point: [10, 20] })).value).not.toBeNull();
    // half transparent is still there
    under = { loci: atom, visible: true, transparency: { kind: 'element-loci', layers: [{ loci: atom, value: 0.5 }] } };
    expect((await pick({ point: [10, 20] })).value).not.toBeNull();
  });
});
