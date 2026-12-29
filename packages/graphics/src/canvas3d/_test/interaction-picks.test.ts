/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Vec3 } from '@molstar/core/math/linear-algebra';
import { ButtonsType, InputObserver, ModifiersKeys } from '@molstar/core/util/input/input-observer';
import { describe, expect, it, vi } from 'vitest';
import type { PickingId } from '../../geo/geometry/picking.js';
import { Representation } from '../../repr/representation.js';
import { Camera } from '../camera.js';
import type { Canvas3D } from '../canvas3d.js';
import type { TrackballControls } from '../controls/trackball.js';
import { Canvas3dInteractionHelper, type Canvas3dInteractionHelperProps } from '../helper/interaction-events.js';
import { createAsyncPickData, type PickData } from '../passes/pick.js';

const id: PickingId = { objectId: 1, instanceId: 0, groupId: 7 };
const picked: PickData = { id, position: Vec3.create(1, 2, 3) };
const pickedLoci = { repr: Representation.Empty, loci: { kind: 'every-loci' } } as Representation.Loci;

function setup(props: Partial<Canvas3dInteractionHelperProps>, getShownScale?: () => number) {
  const camera = new Camera({ position: Vec3.create(0, 0, 50), target: Vec3(), up: Vec3.unitY });
  camera.viewport = { x: 0, y: 0, width: 800, height: 600 };
  const input = InputObserver.create();
  Object.defineProperties(input, { pixelRatio: { value: 1 } });
  const identify = vi.fn(() => picked);
  const asyncIdentify = vi.fn(() => createAsyncPickData(() => picked));
  const getLoci = vi.fn((pickingId: PickingId | undefined) => (pickingId ? pickedLoci : Representation.Loci.Empty));
  const helper = new Canvas3dInteractionHelper(
    identify as unknown as Canvas3D['identify'],
    asyncIdentify as unknown as Canvas3D['asyncIdentify'],
    getLoci,
    input,
    camera,
    { isMoving: false } as TrackballControls,
    props,
    true,
    getShownScale,
  );
  const hovers: Canvas3D.HoverEvent[] = [];
  const clicks: Canvas3D.ClickEvent[] = [];
  helper.events.hover.subscribe((e) => hovers.push(e));
  helper.events.click.subscribe((e) => clicks.push(e));
  return { input, helper, camera, identify, asyncIdentify, getLoci, hovers, clicks };
}

const base = { buttons: ButtonsType.Flag.None, button: ButtonsType.Flag.None, modifiers: ModifiersKeys.None };

function moveAndClick(input: InputObserver, helper: Canvas3dInteractionHelper) {
  input.move.next({ ...base, x: 100, y: 120, pageX: 100, pageY: 120, inside: true, onElement: true });
  helper.tick(100); // the move, past the throttle: a hover pick starts (or, off, the hover is emitted)
  helper.tick(101); // the hover pick read
  input.click.next({ ...base, x: 100, y: 120, pageX: 100, pageY: 120 });
}

describe('the interaction helper picks on a move and a click', () => {
  it("runs no identify with picking 'off', and the events fire with an empty loci and no position", () => {
    const { input, helper, identify, asyncIdentify, hovers, clicks } = setup({ picking: 'off' });
    moveAndClick(input, helper);
    expect(identify).toHaveBeenCalledTimes(0);
    expect(asyncIdentify).toHaveBeenCalledTimes(0);
    expect(hovers.length).toBe(1);
    expect(clicks.length).toBe(1);
    for (const e of [...hovers, ...clicks]) {
      expect(Representation.Loci.isEmpty(e.current)).toBe(true);
      expect(e.position).toBeUndefined();
      expect(e.pickingId).toBeUndefined();
      expect(Array.from(e.page!)).toEqual([100, 120]);
    }
    helper.dispose();
    input.dispose();
  });

  it("identifies on a move and a click with picking 'on' (the default)", () => {
    const { input, helper, identify, asyncIdentify, hovers, clicks } = setup({});
    expect(helper.props.picking).toBe('on');
    moveAndClick(input, helper);
    expect(asyncIdentify).toHaveBeenCalledTimes(1);
    expect(identify).toHaveBeenCalledTimes(1);
    expect(hovers.length).toBe(1);
    expect(clicks.length).toBe(1);
    for (const e of [...hovers, ...clicks]) {
      expect(e.current.loci).toBe(pickedLoci.loci);
      expect(e.position).toBe(picked.position);
      // the id the loci was made from: a host reading ids its own way needs no second pick
      expect(e.pickingId).toBe(id);
    }
    // a modifier pressed: the hover again, with its id
    input.modifiers.next(ModifiersKeys.create({ shift: true }));
    expect(hovers.length).toBe(2);
    expect(hovers[1].pickingId).toBe(id);
    helper.dispose();
    input.dispose();
  });

  it('forgets what the last pick found when picks turn off: a modifier or a drag emits no stale loci or id', () => {
    const { input, helper, hovers } = setup({});
    const drags: Canvas3D.DragEvent[] = [];
    helper.events.drag.subscribe((e) => drags.push(e));
    input.move.next({ ...base, x: 100, y: 120, pageX: 100, pageY: 120, inside: true, onElement: true });
    helper.tick(100);
    helper.tick(101);
    expect(hovers[0].pickingId).toBe(id);
    helper.setProps({ picking: 'off' });
    input.modifiers.next(ModifiersKeys.create({ shift: true }));
    expect(hovers.length).toBe(2);
    expect(Representation.Loci.isEmpty(hovers[1].current)).toBe(true);
    expect(hovers[1].pickingId).toBeUndefined();
    expect(hovers[1].position).toBeUndefined();
    const drag = { ...base, buttons: ButtonsType.Flag.Primary, button: ButtonsType.Flag.Primary, dx: 0, dy: 0 };
    input.drag.next({ ...drag, x: 100, y: 120, pageX: 100, pageY: 120, isStart: true });
    input.drag.next({ ...drag, x: 130, y: 120, pageX: 130, pageY: 120, isStart: false });
    expect(drags.length).toBeGreaterThan(0);
    for (const d of drags) expect(Representation.Loci.isEmpty(d.current)).toBe(true);
    helper.dispose();
    input.dispose();
  });

  it('drops a hover pick under way when picks turn off', () => {
    const { input, helper, hovers } = setup({});
    input.move.next({ ...base, x: 100, y: 120, pageX: 100, pageY: 120, inside: true, onElement: true });
    helper.tick(100);
    helper.setProps({ picking: 'off' });
    helper.tick(101);
    expect(hovers.length).toBe(0);
    helper.dispose();
    input.dispose();
  });
});

describe('a hovered bond drawn with lines in pixels', () => {
  /** The kind of loci a hover `pixels` from the bond's first atom gives, its lines 10 CSS pixels wide */
  function hoverAt(pixels: number, shownScale: number) {
    const { input, helper, identify, asyncIdentify, hovers, camera, getLoci } = setup({}, () => shownScale);
    camera.update();
    const at = Vec3.create(pixels * camera.getPixelSize(Vec3()), 0, 0);
    asyncIdentify.mockImplementation(() => createAsyncPickData(() => ({ id, position: at })));
    const aUnit = {
      id: 0,
      elements: [0],
      conformation: { position: (_: number, out: Vec3) => Vec3.set(out, 0, 0, 0) },
    };
    const loci = { kind: 'bond-loci', structure: {}, bonds: [{ aUnit, aIndex: 0 }, {}] };
    const repr = { theme: { size: { size: () => 10 } }, props: { sizeFactor: 1, lineSizeUnit: 'pixel' } };
    getLoci.mockImplementation(() => ({ repr, loci }) as unknown as Representation.Loci);
    input.move.next({ ...base, x: 400, y: 300, pageX: 400, pageY: 300, inside: true, onElement: true });
    helper.tick(100);
    helper.tick(101);
    expect(identify).not.toHaveBeenCalled();
    helper.dispose();
    input.dispose();
    return hovers[0].current.loci.kind;
  }

  it("its atoms reach by the line's half width at the shown scale, the pointer's padding (3) as it is", () => {
    const [atom, bond] = ['element-loci', 'bond-loci'];
    // half of 10 px and the padding: 8 at a scale of 1, 13 at 2, 5.5 at 0.5
    expect([7.9, 8.1].map((px) => hoverAt(px, 1))).toEqual([atom, bond]);
    expect([12.9, 13.1].map((px) => hoverAt(px, 2))).toEqual([atom, bond]);
    expect([5.4, 5.6].map((px) => hoverAt(px, 0.5))).toEqual([atom, bond]);
  });
});
