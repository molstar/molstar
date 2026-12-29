/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import fs from 'node:fs';
import path from 'node:path';
import { beforeAll, describe, expect, it } from 'vitest';
import { RuntimeContext } from '@molstar/core/task';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CIF } from '@molstar/io/reader/cif';
import { trajectoryFromMmCIF } from '@molstar/model/formats/structure/mmcif';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { Structure } from '@molstar/model/model/structure';
import { StructureUnitTransforms } from '@molstar/model/model/structure/structure/util/unit-transforms';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import { getMergedMembers, isMergedRenderObject } from '@molstar/graphics/gl/render-object';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { BuiltInColorThemes } from '@molstar/graphics/theme/color/catalog';
import { SizeTheme } from '@molstar/graphics/theme/size';
import { BuiltInSizeThemes } from '@molstar/graphics/theme/size/catalog';
import { Theme } from '@molstar/graphics/theme/theme';
import { SpacefillRepresentationProvider } from '../representation/spacefill.js';
import { BallAndStickRepresentationProvider as Provider, withBallsLevels } from '../representation/ball-and-stick.js';

const BallAndStick = Provider;
const Spacefill = SpacefillRepresentationProvider as unknown as typeof BallAndStick;

const registries = (() => {
  const colorThemeRegistry = ColorTheme.createRegistry();
  for (const p of Object.values(BuiltInColorThemes)) colorThemeRegistry.add(p as ColorTheme.Provider<any, any, any>);
  const sizeThemeRegistry = SizeTheme.createRegistry();
  for (const p of Object.values(BuiltInSizeThemes)) sizeThemeRegistry.add(p as SizeTheme.Provider<any, any>);
  return { colorThemeRegistry, sizeThemeRegistry };
})();

/** The parts of a GraphicsContext the CPU geometry paths read, with impostor support */
const graphics = {
  capabilities: { fragDepth: true, flatInterpolation: true, texture: true },
  resources: {
    limits: { maxTextureSize: 16384, max3dTextureSize: 2048 },
    texture: () => new Proxy({} as any, { get: (t, k) => (k === 'then' ? undefined : k in t ? t[k] : () => {}) }),
    ownsTexture: () => true,
  },
} as any;

let structure: Structure;
beforeAll(async () => {
  const file = path.resolve(import.meta.dirname, '../../../../../../data/examples/1cbs_updated.cif');
  const parsed = await CIF.parse(fs.readFileSync(file, 'utf8')).run();
  if (parsed.isError) throw new Error(parsed.message);
  structure = Structure.ofModel(
    (await trajectoryFromMmCIF(parsed.result.blocks[0], parsed.result).run()).representative,
  );
});

type Values = { [k: string]: { ref: { version: number; value: any } } };

describe('levels of ball & stick of structures', () => {
  /** a representation updated by props: the values of its balls and sticks, a unit each */
  async function create(
    Provider: typeof BallAndStick = BallAndStick,
    visuals = ['element-sphere', 'intra-bond'],
    sizeTheme = 'physical',
  ) {
    const repr = Provider.factory({ graphics, ...registries }, Provider.getParams);
    repr.setTheme(
      Theme.create(registries, { structure }, {
        colorTheme: { name: 'uniform' },
        sizeTheme: { name: sizeTheme },
      } as never),
    );
    const defaults = PD.getDefaultValues(Provider.getParams(registries, structure));
    let props = { ...defaults, visuals } as unknown as typeof defaults;
    const update = async (change: Partial<typeof defaults> = {}, size?: number) => {
      if (size !== undefined) {
        repr.setTheme(
          Theme.create(registries, { structure }, {
            colorTheme: { name: 'uniform' },
            sizeTheme: { name: 'uniform', params: { value: size } },
          } as never),
        );
      }
      props = { ...props, ...change };
      await repr.createOrUpdate(props, structure).runInContext(RuntimeContext.Synchronous);
      const of = (type: string) =>
        repr.renderObjects
          .filter((o) => o.type === type)
          .flatMap((o) => (isMergedRenderObject(o) ? [...getMergedMembers(o)] : [o]))
          .map((o) => o.values as unknown as Values);
      return { balls: of('spheres'), sticks: of('cylinders'), meshes: of('mesh') };
    };
    return Object.assign(update, { setState: repr.setState });
  }
  const levels = (values: Values) => values.lodLevels.ref.value as LodLevelsValue;

  it('end balls and sticks where one prop says, spheres of full size after, without a geometry made again', async () => {
    const update = await create();
    const off = await update();
    expect(off.balls.length).toBeGreaterThan(0);
    expect(off.sticks.length).toBeGreaterThan(0);
    for (const v of [...off.balls, ...off.sticks]) expect(levels(v)).toHaveLength(0);
    const cylinders = off.sticks.map((v) => v.tCylinder.ref.version);
    const radii = off.balls.map((v) => v.invariantBoundingSphere.ref.value.radius);

    const cells = off.balls.map((v) => v.instanceGrid.ref.value.cellSpheres[3] as number);

    for (const sticksUntil of [1.15, 0.5, 1.15]) {
      const on = await update({ lodPixelSize: 3, sticksUntil });
      const fresh = await (await create())({ lodPixelSize: 3, sticksUntil });
      on.sticks.forEach((v, i) => {
        expect(levels(v)).toHaveLength(1);
        expect(levels(v)[0].slice(0, 3)).toEqual([0, sticksUntil, v.drawCount.ref.value]);
        expect(levels(v).minPixels).toBe(1);
        expect(v.tCylinder.ref.version).toBe(cylinders[i]);
      });
      on.balls.forEach((v, i) => {
        const [near, far] = levels(v);
        expect([near[1], near[3]]).toEqual([sticksUntil, 1]);
        expect(far[0]).toBe(sticksUntil);
        // the bounds, and the grid the instances are culled by, hold the spheres at full size, as those made at once
        const { radius } = v.invariantBoundingSphere.ref.value;
        const cell = v.instanceGrid.ref.value.cellSpheres[3];
        expect(radius).toBeGreaterThan(radii[i] + 1);
        expect(cell).toBeGreaterThan(cells[i] + 1);
        expect(radius).toBeCloseTo(fresh.balls[i].invariantBoundingSphere.ref.value.radius, 4);
        expect(cell).toBeCloseTo(fresh.balls[i].instanceGrid.ref.value.cellSpheres[3], 4);
        expect(v.padding.ref.value).toBeLessThan(0.5);
      });
    }

    const wider = await update({ stickMinPixels: 2.5 });
    wider.sticks.forEach((v, i) => {
      expect(levels(v).minPixels).toBe(2.5);
      expect(v.tCylinder.ref.version).toBe(cylinders[i]);
    });

    const again = await update({ lodPixelSize: 0 });
    for (const v of [...again.balls, ...again.sticks]) expect(levels(v)).toHaveLength(0);
    expect(again.balls.map((v) => v.invariantBoundingSphere.ref.value.radius)).toEqual(radii);
  });

  it('have bounds and a grid by the size factor and the size theme, as made at once', async () => {
    const bounds = async (update: Awaited<ReturnType<typeof create>>, change = {}, size?: number) =>
      (await update(change, size)).balls.map((v) => [
        v.invariantBoundingSphere.ref.value.radius,
        v.instanceGrid.ref.value.cellSpheres[3],
      ]);
    const update = await create();
    const props = { lodPixelSize: 3 };
    const at = await bounds(update, props, 1);
    for (const [change, size] of [
      [{ sizeFactor: 2 }, 1],
      [{ sizeFactor: 0.15 }, 5],
      // the geometry made again keeps no older bounds
      [{ ignoreHydrogens: true }, 3],
      // without levels too
      [{ lodPixelSize: 0, sizeFactor: 1 }, 6],
    ] as const) {
      Object.assign(props, change);
      const now = await bounds(update, change, size);
      const fresh = await bounds(await create(), props, size);
      now.forEach((b, i) => {
        expect(b[0]).toBeCloseTo(fresh[i][0], 3);
        expect(b[1]).toBeCloseTo(fresh[i][1], 3);
        expect(b[1]).toBeGreaterThan(at[i][1] + 0.9);
      });
    }
  });

  it('have the bounds of spacefill by the size theme in each of its visuals', async () => {
    for (const visual of ['element-sphere', 'structure-element-sphere']) {
      for (const tryUseImpostor of [true, false]) {
        const make = () => create(Spacefill, [visual]);
        const radii = async (update: Awaited<ReturnType<typeof make>>, size: number, sizeFactor = 1) => {
          const { balls, meshes } = await update({ tryUseImpostor, sizeFactor } as never, size);
          const values = tryUseImpostor ? balls : meshes;
          expect(values.length).toBeGreaterThan(0);
          return values.flatMap((v) => [
            v.boundingSphere.ref.value.radius as number,
            (v.instanceGrid.ref.value.cellSpheres[3] ?? 0) as number,
          ]);
        };
        const update = await make();
        const small = await radii(update, 1);
        const large = await radii(update, 6);
        const fresh = await radii(await make(), 6);
        large.forEach((r, i) => expect(r).toBeCloseTo(fresh[i], 3));
        expect(large[0]).toBeGreaterThan(small[0] + 4);
        // by the size factor alone, the object's
        await radii(update, 1);
        expect((await radii(update, 1, 6))[0]).toBeGreaterThan(small[0] + 4);
      }
    }
  });

  it('have the bounds of spacefill as made at once where other atoms are drawn', async () => {
    for (const visual of ['element-sphere', 'structure-element-sphere']) {
      for (const tryUseImpostor of [true, false]) {
        const radii = async (update: Awaited<ReturnType<typeof create>>, change: object) => {
          const { balls, meshes } = await update({ tryUseImpostor, ...change } as never);
          return [...balls, ...meshes].flatMap((v) => [
            v.boundingSphere.ref.value.radius as number,
            v.instanceGrid.ref.value.cellSpheres[3] as number,
          ]);
        };
        const make = () => create(Spacefill, [visual], 'uncertainty');
        const update = await make();
        const trace = await radii(update, { traceOnly: true, sizeFactor: 1 });
        // the size factor alone, then with a geometry made again
        await radii(update, { sizeFactor: 2 });
        const all = await radii(update, { traceOnly: false });
        const fresh = await radii(await make(), { traceOnly: false, sizeFactor: 2 });
        all.forEach((r, i) => expect(r).toBeCloseTo(fresh[i], 3));
        expect(all[0]).toBeGreaterThan(trace[0] + 4);
      }
    }
  });

  it('keep the units where a state moved them as the bounds change', async () => {
    const moved = new StructureUnitTransforms(structure);
    for (const u of structure.units) moved.setTransform(Mat4.fromTranslation(Mat4(), Vec3.create(1000, 0, 0)), u);
    for (const tryUseImpostor of [true, false]) {
      const update = await create();
      await update({ tryUseImpostor }, 1);
      update.setState({ unitTransforms: moved });
      for (const [change, size] of [
        [{}, 2],
        [{ lodPixelSize: 3 }, 2],
        [{ sizeFactor: 1.5 }, 2],
      ] as const) {
        const { balls, sticks, meshes } = await update(change, size);
        const all = [...balls, ...sticks, ...meshes];
        expect(all.length).toBeGreaterThan(0);
        for (const v of all) expect(v.boundingSphere.ref.value.center[0]).toBeGreaterThan(900);
      }
    }
  });

  it('count the cylinders as the bonds drawn change', async () => {
    const update = await create();
    const all = await update({ lodPixelSize: 3 });
    const count = all.sticks.map((v) => v.drawCount.ref.value);
    const single = await update({ multipleBonds: 'off', aromaticBonds: false } as never);
    single.sticks.forEach((v, i) => {
      expect(levels(v)[0][2]).toBe(v.drawCount.ref.value);
      if (i === 0) expect(v.drawCount.ref.value).toBeLessThan(count[0]);
    });
  });

  it('are none where balls or sticks are not both drawn as impostors in a grid', () => {
    const props = { ...PD.getDefaultValues(Provider.getParams(registries, structure)), lodPixelSize: 3 };
    const has = (p: object, g = graphics) => withBallsLevels({ ...props, ...p }, g).lodPixelSize > 0;
    expect(has({})).toBe(true);
    expect(has({ visuals: ['intra-bond'] })).toBe(false);
    expect(has({ visuals: ['element-sphere', 'inter-bond'] })).toBe(false);
    expect(has({ tryUseImpostor: false })).toBe(false);
    expect(has({ cellSize: 0 })).toBe(false);
    expect(has({}, { capabilities: { fragDepth: false } })).toBe(false);
  });

  it('are on by default for large structures alone', () => {
    const size = (s: Structure) => PD.getDefaultValues(Provider.getParams(registries, s)).lodPixelSize;
    expect(size(structure)).toBe(0);
    const large = new Proxy(structure, {
      get: (t, k) => (k === 'polymerResidueCount' ? 50_000 : Reflect.get(t, k, t)),
    });
    expect(size(large)).toBe(3);
  });
});
