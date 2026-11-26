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
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { standInCanvasHost } from '../../canvas/_test/stand-in.js';
import { atomLoci, type PointerTestPlugin, pointerTestPlugin } from '../../hover/_test/pointer-fixture.js';
import type { ScenePick } from '../pick.js';

let p: PointerTestPlugin;
/** What the stood-in pick pass finds next, and where it was asked. */
let under: { loci: unknown; visible: boolean; transparency?: object } | undefined;
const asked: (Vec2 | Ray3D)[] = [];
beforeAll(async () => {
  p = await pointerTestPlugin();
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
    const v = r.value as ScenePick;
    expect(v.target.structures).toEqual([p.structureRef]);
    expect(v.label).toMatch(/\S/);
    expect(v.position).toEqual([1, 2, 3]);
    expect(Array.from(asked.at(-1) as Vec2)).toEqual([10, 20]);
    // the residue level by default: more than the atom
    const residue = p.plugin.targets.resolve(v.target).count.atoms;
    expect(residue).toBeGreaterThan(1);
    expect(p.models.history.steps.value.length).toBe(steps);
  });

  it('at the chosen picking level when none is asked: Chain picks the chain (the context menu\'s title and Focus)', async () => {
    await p.run('selection.set-granularity', { level: 'chain' });
    try {
      under = { loci: atomLoci(p.structure, 0), visible: true };
      const v = (await pick({ point: [10, 20] })).value as ScenePick;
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
    const v = (await pick({ point: [10, 20], granularity: 'element' })).value as ScenePick;
    expect(p.plugin.targets.resolve(v.target).count.atoms).toBe(1);
  });

  it('along a ray: the canvas is asked with the ray', async () => {
    under = { loci: atomLoci(p.structure, 3), visible: true };
    const r = await pick({ ray: { origin: [0, 0, 100], direction: [0, 0, -1] } });
    expect((r.value as ScenePick).target.structures).toEqual([p.structureRef]);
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
