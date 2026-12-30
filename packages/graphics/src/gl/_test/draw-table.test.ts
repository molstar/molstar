/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { ValueCell } from '@molstar/core/util/value-cell';
import { ColorNames } from '@molstar/core/util/color/names';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Vec4 } from '@molstar/core/math/linear-algebra/3d/vec4';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { Points } from '@molstar/graphics/geo/geometry/points/points';
import { GaussianSplats } from '@molstar/graphics/geo/geometry/gaussian-splats/gaussian-splats';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import { createRenderObject } from '../render-object.js';
import { RenderableState, type GraphicsRenderable } from '../renderable.js';
import { createDrawTable, DrawFact, DrawRow, DrawState, getDrawFacts } from '../draw-table.js';
import { createMergedValues, type MergeableValues } from '../renderable/merged.js';
import { PassDraws } from '../renderer/pass-draws.js';

/** A render object standing in for its renderable: the table reads only the values and the state */
function meshObject(props: Partial<PD.Values<Mesh.Params>> = {}) {
  const p = { ...PD.getDefaultValues(Mesh.Params), ...props };
  const values = Mesh.Utils.createValuesSimple(Mesh.createEmpty(), p, ColorNames.orange, 1);
  ValueCell.update(values.drawCount, 3);
  return createRenderObject('mesh', values, Mesh.Utils.createRenderableState(p), -1) as unknown as GraphicsRenderable;
}

function pointsObject() {
  const p = { ...PD.getDefaultValues(Points.Params), pointStyle: 'fuzzy' as const };
  const values = Points.Utils.createValuesSimple(Points.createEmpty(), p, ColorNames.orange, 1);
  return createRenderObject(
    'points',
    values,
    Points.Utils.createRenderableState(p),
    -1,
  ) as unknown as GraphicsRenderable;
}

function splatsObject() {
  const p = PD.getDefaultValues(GaussianSplats.Params);
  const values = GaussianSplats.Utils.createValuesSimple(GaussianSplats.createEmpty(), p, ColorNames.orange, 1);
  return createRenderObject(
    'gaussian-splats',
    values,
    GaussianSplats.Utils.createRenderableState(p),
    -1,
  ) as unknown as GraphicsRenderable;
}

function row(table: ReturnType<typeof createDrawTable>, r: GraphicsRenderable) {
  const o = table.getSlot(r) * DrawRow.Stride;
  return {
    sphere: Array.from(table.floats.subarray(o, o + 4)),
    lod: [table.floats[o + DrawRow.LodMin], table.floats[o + DrawRow.LodMax]],
    facts: table.bits[o + DrawRow.Facts],
    state: table.bits[o + DrawRow.State],
  };
}

describe('draw table', () => {
  it('writes the rows of added objects, in the group order', () => {
    const renderables: GraphicsRenderable[] = [];
    const table = createDrawTable(renderables);
    const a = meshObject();
    const b = pointsObject();
    ValueCell.update(a.values.boundingSphere, Sphere3D.create(Vec3.create(1, 2, 3), 4));
    ValueCell.update(a.values.uLod, Vec4.create(10, 20, 0, 0));
    for (const r of [a, b]) {
      renderables.push(r);
      table.add(r);
    }
    table.refresh();

    expect(table.count).toBe(2);
    expect(Array.from(table.order.subarray(0, 2))).toEqual([table.getSlot(a), table.getSlot(b)]);
    expect(row(table, a).sphere).toEqual([1, 2, 3, 4]);
    expect(row(table, a).lod).toEqual([10, 20]);
    expect(row(table, a).facts).toBe(getDrawFacts(a.values));
    expect(row(table, a).facts & DrawFact.DrawCount).toBeTruthy();
    expect(row(table, a).facts & DrawFact.AlphaOne).toBeTruthy();
    expect(row(table, b).facts & DrawFact.FuzzyPoints).toBeTruthy();
    expect(row(table, b).facts & DrawFact.DrawCount).toBe(0);
    // sides: a mesh's given (`uDoubleSided`), points have none
    const sides = DrawFact.SingleSided | DrawFact.DoubleSided;
    expect(row(table, a).facts & sides).toBe(
      a.values.uDoubleSided.ref.value ? DrawFact.DoubleSided : DrawFact.SingleSided,
    );
    expect(row(table, b).facts & sides).toBe(0);
    expect(row(table, a).state).toBe(DrawState.Visible | DrawState.Pickable | DrawState.Opaque | DrawState.WriteDepth);
  });

  it('follows the values the facts read, and only those', () => {
    const renderables: GraphicsRenderable[] = [];
    const table = createDrawTable(renderables);
    const a = meshObject();
    renderables.push(a);
    table.add(a);
    table.refresh();
    const slot = table.getSlot(a);
    const version = table.version;
    const rowVersion = table.rowVersions[slot];

    ValueCell.update(a.values.uAlpha, 0.5);
    ValueCell.update(a.values.markerAverage, 1);
    ValueCell.update(a.values.dTransparentBackfaces, 'opaque');
    expect(table.rowVersions[slot]).toBe(rowVersion);
    table.refresh();
    expect(table.rowVersions[slot]).toBe(rowVersion + 1);
    expect(table.version).toBeGreaterThan(version);
    const { facts } = row(table, a);
    expect(facts & DrawFact.AlphaOne).toBe(0);
    expect(facts & DrawFact.MarkerAny).toBeTruthy();
    expect(facts & DrawFact.MarkerFull).toBeTruthy();
    expect(facts & DrawFact.BackfacesOpaque).toBeTruthy();
    expect(facts).toBe(getDrawFacts(a.values));

    // a cell the facts don't read
    ValueCell.update(a.values.uMetalness, 0.3);
    table.refresh();
    expect(table.rowVersions[slot]).toBe(rowVersion + 1);
  });

  it('has levels of detail only where the geometry has levels, not their empty default', () => {
    const p = PD.getDefaultValues(Spheres.Params);
    const values = Spheres.Utils.createValuesSimple(Spheres.createEmpty(), p, ColorNames.orange, 1);
    // spheres default to no levels: an empty list, culled and replayed as any object
    expect(values.lodLevels.ref.value.length).toBe(0);
    expect(getDrawFacts(values) & DrawFact.LodLevels).toBe(0);
    ValueCell.update(values.lodLevels, Object.assign([[0, 100, 6, 1]], { pixelSize: 0 }) as never);
    expect(getDrawFacts(values) & DrawFact.LodLevels).toBeTruthy();
  });

  it('advances the values versions with any value, at once; volatile cells on refresh', () => {
    const renderables: GraphicsRenderable[] = [];
    const table = createDrawTable(renderables);
    const a = meshObject();
    const b = meshObject();
    const volatile = { ...ValueCell.create(0), volatile: true };
    (b.values as unknown as { [k: string]: unknown }).uVolatileTest = volatile;
    for (const r of [a, b]) {
      renderables.push(r);
      table.add(r);
    }
    table.refresh();
    const slotA = table.getSlot(a);
    const slotB = table.getSlot(b);
    const versionA = table.valuesVersions[slotA];
    const versionB = table.valuesVersions[slotB];
    const epoch = table.valuesEpoch;
    const rowVersion = table.rowVersions[slotA];

    // a cell the facts don't read: the values version, not the row
    ValueCell.update(a.values.uMetalness, 0.3);
    expect(table.valuesVersions[slotA]).toBe(versionA + 1);
    expect(table.valuesVersions[slotB]).toBe(versionB);
    expect(table.valuesEpoch).toBe(epoch + 1);
    table.refresh();
    expect(table.rowVersions[slotA]).toBe(rowVersion);

    // changed without notifying: compared on refresh
    volatile.ref = { ...volatile.ref, version: volatile.ref.version + 1 };
    expect(table.valuesVersions[slotB]).toBe(versionB);
    table.refresh();
    expect(table.valuesVersions[slotB]).toBe(versionB + 1);
    table.refresh();
    expect(table.valuesVersions[slotB]).toBe(versionB + 1);

    // removed: no longer followed
    renderables.splice(0, 1);
    table.remove(a);
    const removed = table.valuesEpoch;
    ValueCell.update(a.values.uMetalness, 0.6);
    expect(table.valuesEpoch).toBe(removed);
  });

  it('follows the state through its setters', () => {
    const renderables: GraphicsRenderable[] = [];
    const table = createDrawTable(renderables);
    const a = meshObject();
    renderables.push(a);
    table.add(a);
    table.refresh();
    const slot = table.getSlot(a);
    const rowVersion = table.rowVersions[slot];

    // unchanged writes don't queue
    a.state.visible = true;
    table.refresh();
    expect(table.rowVersions[slot]).toBe(rowVersion);

    a.state.visible = false;
    Object.assign(a.state, { colorOnly: true });
    table.refresh();
    expect(table.rowVersions[slot]).toBe(rowVersion + 1);
    expect(row(table, a).state & DrawState.Visible).toBe(0);
    expect(row(table, a).state & DrawState.ColorOnly).toBeTruthy();
  });

  it('compares plain states when refreshing', () => {
    const renderables: GraphicsRenderable[] = [];
    const table = createDrawTable(renderables);
    const a = meshObject();
    const state: RenderableState = {
      disposed: false,
      visible: true,
      pickable: true,
      colorOnly: false,
      opaque: true,
      writeDepth: true,
    };
    const plain = { values: a.values, state } as unknown as GraphicsRenderable;
    expect(RenderableState.isObservable(state)).toBe(false);
    renderables.push(plain);
    table.add(plain);
    table.refresh();
    state.pickable = false;
    table.refresh();
    expect(row(table, plain).state & DrawState.Pickable).toBe(0);
  });

  it('frees the slots of removed objects for reuse, and stops following them', () => {
    const renderables: GraphicsRenderable[] = [];
    const table = createDrawTable(renderables);
    const a = meshObject();
    const b = meshObject();
    for (const r of [a, b]) {
      renderables.push(r);
      table.add(r);
    }
    table.refresh();
    const slotA = table.getSlot(a);

    renderables.splice(0, 1);
    table.remove(a);
    table.refresh();
    expect(table.getSlot(a)).toBe(-1);
    expect(table.objects[slotA]).toBeUndefined();
    expect(table.bits[slotA * DrawRow.Stride + DrawRow.State]).toBe(DrawState.Disposed);
    expect(Array.from(table.order.subarray(0, table.count))).toEqual([table.getSlot(b)]);

    const version = table.version;
    ValueCell.update(a.values.uAlpha, 0.2);
    a.state.visible = false;
    table.refresh();
    expect(table.version).toBe(version);

    const c = meshObject();
    renderables.push(c);
    table.add(c);
    table.refresh();
    expect(table.getSlot(c)).toBe(slotA);
    expect(table.capacity).toBeGreaterThanOrEqual(2);
  });

  it('follows a reordered group when told', () => {
    const renderables: GraphicsRenderable[] = [];
    const table = createDrawTable(renderables);
    const a = meshObject();
    const b = meshObject();
    for (const r of [a, b]) {
      renderables.push(r);
      table.add(r);
    }
    table.refresh();
    renderables.reverse();
    table.invalidateOrder();
    const version = table.version;
    table.refresh();
    expect(Array.from(table.order.subarray(0, 2))).toEqual([table.getSlot(b), table.getSlot(a)]);
    expect(table.version).toBeGreaterThan(version);
  });

  it('writes what objects add to the scene averages with their rows', () => {
    const renderables: GraphicsRenderable[] = [];
    const table = createDrawTable(renderables);
    const a = meshObject();
    const b = pointsObject();
    for (const r of [a, b]) {
      renderables.push(r);
      table.add(r);
    }
    ValueCell.update(a.values.uAlpha, 0.8);
    ValueCell.update(a.values.markerAverage, 0.25);
    ValueCell.update(a.values.emissiveAverage, 0.1);
    ValueCell.update(a.values.uEmissive, 0.2);
    ValueCell.update(a.values.transparencyAverage, 0.5);
    table.refresh();
    const c = table.contributions;
    const sa = table.getSlot(a);
    const sb = table.getSlot(b);
    expect(c.marker[sa]).toBe(0.25);
    expect(c.emissive[sa]).toBeCloseTo(0.3);
    expect(c.opacity[sa]).toBeCloseTo(0.4);
    expect(c.transparencyMin[sa]).toBeCloseTo(0.2);
    expect(c.opaque[sa]).toBe(0);
    // fuzzy points: half transparent
    expect(c.opacity[sb]).toBeCloseTo(0.5);
    expect(c.transparencyMin[sb]).toBe(0.5);
    expect(c.opaque[sb]).toBe(1);

    expect(row(table, a).facts & DrawFact.Animated).toBe(0);
    ValueCell.update(a.values.uWiggleAmplitude, 1);
    ValueCell.update(a.values.uWiggleSpeed, 1);
    ValueCell.update(a.values.uWiggleFrequency, 1);
    table.refresh();
    expect(row(table, a).facts & DrawFact.Animated).toBeTruthy();
  });

  it('draws gaussian splats by their own pass only, half transparent and never opaque', () => {
    const renderables: GraphicsRenderable[] = [];
    const table = createDrawTable(renderables);
    const s = splatsObject();
    renderables.push(s);
    table.add(s);
    table.refresh();
    const { facts, state } = row(table, s);
    expect(facts & DrawFact.GaussianSplats).toBeTruthy();
    expect(table.contributions.opacity[table.getSlot(s)]).toBeCloseTo(0.5);
    expect(table.contributions.opaque[table.getSlot(s)]).toBe(0);
    expect(state & DrawState.Opaque).toBe(0);
    expect(PassDraws.gaussianSplats.check(facts, state)).toBe(true);
    expect(PassDraws.gaussianSplatsBackground.check(facts, state)).toBe(true);
    for (const pass of [
      PassDraws.opaque,
      PassDraws.depthOpaque,
      PassDraws.tracing,
      PassDraws.blendedTransparent,
      PassDraws.wboitTransparent,
      PassDraws.dpoitTransparent,
      PassDraws.depthTransparent,
    ]) {
      expect(pass.check(facts, state)).toBe(false);
    }
    // picked, as other objects
    expect(PassDraws.pick.check(facts, state)).toBe(true);
    // not drawn at alpha 0; other objects not by the splats' pass
    ValueCell.update(s.values.uAlpha, 0);
    table.refresh();
    expect(PassDraws.gaussianSplats.check(row(table, s).facts, row(table, s).state)).toBe(false);
    const m = meshObject({ alpha: 0.5 });
    expect(PassDraws.gaussianSplats.select!(getDrawFacts(m.values), 0)).toBe(false);
  });

  it('draws splats that add light by the light pass only, and picks them', () => {
    const renderables: GraphicsRenderable[] = [];
    const table = createDrawTable(renderables);
    const s = splatsObject();
    renderables.push(s);
    table.add(s);
    table.refresh();
    const covering = row(table, s);
    expect(PassDraws.splatLight.check(covering.facts, covering.state)).toBe(false);
    ValueCell.update(s.values.dSplatLight, true);
    table.refresh();
    const { facts, state } = row(table, s);
    expect(PassDraws.splatLight.check(facts, state)).toBe(true);
    expect(PassDraws.pick.check(facts, state)).toBe(true);
    for (const pass of [
      PassDraws.gaussianSplats,
      PassDraws.gaussianSplatsBackground,
      PassDraws.opaque,
      PassDraws.depth,
      PassDraws.pickDepth,
      PassDraws.blendedTransparent,
      PassDraws.clipGhost,
    ]) {
      expect(pass.check(facts, state)).toBe(false);
    }
  });

  it('lists the slots whose values changed, each once', () => {
    const renderables: GraphicsRenderable[] = [];
    const table = createDrawTable(renderables);
    const objects = [meshObject(), meshObject(), meshObject()];
    for (const r of objects) {
      renderables.push(r);
      table.add(r);
    }
    expect(table.hasChanged).toBe(true);
    expect(table.takeChanged().sort()).toEqual(objects.map((r) => table.getSlot(r)).sort());
    expect(table.hasChanged).toBe(false);
    expect(table.takeChanged()).toEqual([]);
    ValueCell.update(objects[1].values.markerAverage, 1);
    ValueCell.update(objects[1].values.uMetalness, 0.3);
    expect(table.hasChanged).toBe(true);
    expect(table.takeChanged()).toEqual([table.getSlot(objects[1])]);
    expect(table.hasChanged).toBe(false);
  });

  it('takes the changed slots a filter accepts, the others left to take', () => {
    const renderables: GraphicsRenderable[] = [];
    const table = createDrawTable(renderables);
    const objects = [meshObject(), meshObject(), meshObject()];
    for (const r of objects) {
      renderables.push(r);
      table.add(r);
    }
    table.takeChanged();
    for (const r of objects) ValueCell.update(r.values.uMetalness, 0.3);
    table.dropChanged(table.getSlot(objects[2]));
    const first = table.getSlot(objects[0]);
    expect(table.takeChanged((slot) => slot === first)).toEqual([first]);
    expect(table.hasChanged).toBe(true);
    expect(table.takeChanged((slot) => slot === first)).toEqual([]);
    // the dropped one not kept
    expect(table.takeChanged()).toEqual([table.getSlot(objects[1])]);
    expect(table.hasChanged).toBe(false);
  });

  it('lists a merged object whose members changed: a mark of a member, not of the object', () => {
    const renderables: GraphicsRenderable[] = [];
    const table = createDrawTable(renderables);
    const members = [meshObject(), meshObject()];
    const merged = createMergedValues(
      'mesh',
      members[0].values as unknown as MergeableValues,
      members.map((m) => m.values as unknown as MergeableValues),
    );
    const r = {
      values: merged.values,
      state: members[0].state,
      memberCells: merged.memberCells,
    } as unknown as GraphicsRenderable;
    renderables.push(r);
    table.add(r);
    table.takeChanged();
    ValueCell.update(members[1].values.markerStatus, -1);
    expect(table.takeChanged()).toEqual([table.getSlot(r)]);
  });

  it("tells a change of a merged object's members from its own values', until it is updated", () => {
    const renderables: GraphicsRenderable[] = [];
    const table = createDrawTable(renderables);
    const members = [meshObject(), meshObject()];
    const merged = createMergedValues(
      'mesh',
      members[0].values as unknown as MergeableValues,
      members.map((m) => m.values as unknown as MergeableValues),
    );
    const r = {
      values: merged.values,
      state: members[0].state,
      memberCells: merged.memberCells,
    } as unknown as GraphicsRenderable;
    renderables.push(r);
    table.add(r);
    const slot = table.getSlot(r);
    table.takeChanged();
    expect(table.hasChangedMembers(slot)).toBe(false);
    // as a cull or a draw writes it
    ValueCell.update(r.values.uMetalness, 0.3);
    expect(table.takeChanged()).toEqual([slot]);
    expect(table.hasChangedMembers(slot)).toBe(false);
    ValueCell.update(members[1].values.markerStatus, -1);
    expect(table.hasChangedMembers(slot)).toBe(true);
    expect(table.takeChanged()).toEqual([slot]);
    expect(table.hasChangedMembers(slot)).toBe(true);
    table.dropChanged(slot);
    expect(table.hasChangedMembers(slot)).toBe(false);
    // no longer observed
    renderables.length = 0;
    table.remove(r);
    table.takeChanged();
    ValueCell.update(members[1].values.markerStatus, 0);
    expect(table.takeChanged()).toEqual([]);
  });

  it("follows a merged object's members' aggregates, back to the defaults", () => {
    const members = [meshObject(), meshObject()];
    const merged = createMergedValues(
      'mesh',
      members[0].values as unknown as MergeableValues,
      members.map((m) => m.values as unknown as MergeableValues),
    );
    const v = merged.values as unknown as MergeableValues;
    expect(v.transparencyAverage.ref.value).toBe(0);
    expect(v.transparencyMin.ref.value).toBe(1);
    ValueCell.update(members[1].values.transparencyAverage, 0.5);
    ValueCell.update(members[1].values.transparencyMin, 0.2);
    merged.sync();
    expect(v.transparencyAverage.ref.value).toBeGreaterThan(0);
    expect(v.transparencyMin.ref.value).toBeCloseTo(0.2);
    ValueCell.update(members[1].values.transparencyAverage, 0);
    ValueCell.update(members[1].values.transparencyMin, 1);
    ValueCell.update(members[0].values.emissiveAverage, 0.3);
    merged.sync();
    expect(v.transparencyAverage.ref.value).toBe(0);
    expect(v.transparencyMin.ref.value).toBe(1);
    expect(v.emissiveAverage.ref.value).toBeGreaterThan(0);
    ValueCell.update(members[0].values.emissiveAverage, 0);
    merged.sync();
    expect(v.emissiveAverage.ref.value).toBe(0);
  });

  it('drops a changed slot until its values change again', () => {
    const renderables: GraphicsRenderable[] = [];
    const table = createDrawTable(renderables);
    const [a, b] = [meshObject(), meshObject()];
    for (const r of [a, b]) {
      renderables.push(r);
      table.add(r);
    }
    table.takeChanged();
    ValueCell.update(a.values.uMetalness, 0.3);
    ValueCell.update(b.values.uMetalness, 0.3);
    table.dropChanged(table.getSlot(a));
    expect(table.takeChanged()).toEqual([table.getSlot(b)]);

    // dropped, then changed again: taken once
    ValueCell.update(a.values.uMetalness, 0.4);
    table.dropChanged(table.getSlot(a));
    ValueCell.update(a.values.uMetalness, 0.5);
    ValueCell.update(a.values.uMetalness, 0.6);
    expect(table.takeChanged()).toEqual([table.getSlot(a)]);
    expect(table.takeChanged()).toEqual([]);
  });

  it('advances the visible version with what is visible only', () => {
    const renderables: GraphicsRenderable[] = [];
    const table = createDrawTable(renderables);
    const a = meshObject();
    const b = meshObject();
    for (const r of [a, b]) {
      renderables.push(r);
      table.add(r);
    }
    table.refresh();
    let version = table.visibleVersion;
    // values and other state: the same visibility
    ValueCell.update(a.values.uAlpha, 0.5);
    a.state.pickable = false;
    table.refresh();
    expect(table.visibleVersion).toBe(version);
    a.state.visible = false;
    table.refresh();
    expect(table.visibleVersion).toBeGreaterThan(version);
    version = table.visibleVersion;
    // removed: no longer visible
    renderables.splice(renderables.indexOf(b), 1);
    table.remove(b);
    table.refresh();
    expect(table.visibleVersion).toBeGreaterThan(version);
  });

  it('advances the drawn version with what an object draws, not with a mark or its picking', () => {
    const renderables: GraphicsRenderable[] = [];
    const table = createDrawTable(renderables);
    const a = meshObject();
    renderables.push(a);
    let version = table.drawnVersion;
    /** whether the version advanced since the last time */
    const isAdvanced = () => {
      table.refresh();
      const is = table.drawnVersion > version;
      version = table.drawnVersion;
      return is;
    };
    table.add(a);
    expect(isAdvanced()).toBe(true);
    a.state.pickable = false;
    expect(isAdvanced()).toBe(false);
    ValueCell.update(a.values.markerAverage, 1);
    expect(isAdvanced()).toBe(false);
    // moved, a drag's preview too: what is behind it seen
    ValueCell.update(a.values.boundingSphere, Sphere3D.create(Vec3.create(1, 2, 3), 4));
    expect(isAdvanced()).toBe(true);
    ValueCell.update(a.values.uObjectTransform, Mat4.fromTranslation(Mat4(), Vec3.create(5, 0, 0)));
    expect(isAdvanced()).toBe(true);
    // made transparent, its depth not written
    ValueCell.update(a.values.uAlpha, 0.5);
    expect(isAdvanced()).toBe(true);
    a.state.opaque = false;
    expect(isAdvanced()).toBe(true);
    a.state.writeDepth = false;
    expect(isAdvanced()).toBe(true);
    a.state.visible = false;
    expect(isAdvanced()).toBe(true);
    expect(isAdvanced()).toBe(false);
    a.state.visible = true;
    expect(isAdvanced()).toBe(true);
    renderables.length = 0;
    table.remove(a);
    expect(isAdvanced()).toBe(true);
  });

  it('grows, keeping the rows', () => {
    const renderables: GraphicsRenderable[] = [];
    const table = createDrawTable(renderables);
    const objects = Array.from({ length: 100 }, () => meshObject());
    objects.forEach((r, i) => ValueCell.update(r.values.boundingSphere, Sphere3D.create(Vec3.create(i, 0, 0), 1)));
    for (const r of objects.slice(0, 10)) {
      renderables.push(r);
      table.add(r);
    }
    table.refresh();
    for (const r of objects.slice(10)) {
      renderables.push(r);
      table.add(r);
    }
    table.refresh();
    expect(table.capacity).toBeGreaterThanOrEqual(100);
    for (let i = 0; i < 100; ++i) expect(row(table, objects[i]).sphere[0]).toBe(i);
  });
});
