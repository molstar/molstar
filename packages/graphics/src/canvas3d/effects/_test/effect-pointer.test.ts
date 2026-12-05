/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Scene } from '@molstar/graphics/gl/scene';
import { createEffectPointer, readsPointer, releasePointer, type ScreenEffect, updatePointer } from '../effect.js';

const scene = {} as Scene;

/** an effect on where its value is true, reading the pointer where `reads` */
function effect(id: string, reads?: boolean, phase?: 'sample' | 'output'): ScreenEffect<boolean> {
  return {
    id,
    param: PD.Boolean(false),
    stage: 'optics',
    order: 0,
    phase,
    reads: [],
    readsPointer: reads === undefined ? undefined : () => reads,
    programs: [],
    isEnabled: (on) => on,
    create: () => ({ plan() {}, setSize() {}, getByteCount: () => 0, dispose() {} }),
  };
}

describe('the pointer of the effects', () => {
  it('is in device pixels of the drawing buffer from the top-left, changed only by a move', () => {
    const pointer = createEffectPointer();
    expect(updatePointer(pointer, 10, 20, 0, true, 2)).toBe(true);
    expect(pointer).toMatchObject({ inside: true, x: 20, y: 40, buttons: 0 });
    expect(updatePointer(pointer, 10, 20, 0, true, 2)).toBe(false);
    expect(updatePointer(pointer, 10, 20, 0, false, 2)).toBe(true);
    expect(pointer.inside).toBe(false);
  });

  it('ignores moves outside the canvas after the one that left: it keeps where it left', () => {
    const pointer = createEffectPointer();
    updatePointer(pointer, 10, 20, 0, true, 1);
    expect(updatePointer(pointer, 30, 40, 0, false, 1)).toBe(true);
    expect(pointer).toMatchObject({ inside: false, x: 30, y: 40 });
    expect(updatePointer(pointer, 500, 600, 1, false, 1)).toBe(false);
    expect(pointer).toMatchObject({ inside: false, x: 30, y: 40, buttons: 0 });
    expect(updatePointer(pointer, 5, 6, 0, true, 1)).toBe(true);
    expect(pointer).toMatchObject({ inside: true, x: 5, y: 6 });
  });

  it('is released without a move (a button up, the end of a touch)', () => {
    const pointer = createEffectPointer();
    updatePointer(pointer, 5, 5, 1, true, 1);
    expect(releasePointer(pointer)).toBe(true);
    expect(pointer.buttons).toBe(0);
    expect(releasePointer(pointer)).toBe(false);
  });

  it('keeps where the last press began, the buttons from none to some', () => {
    const pointer = createEffectPointer();
    updatePointer(pointer, 5, 5, 0, true, 1);
    updatePointer(pointer, 6, 7, 1, true, 1);
    expect([pointer.pressX, pointer.pressY]).toEqual([6, 7]);
    // a drag: the press stays, a second button held too
    updatePointer(pointer, 9, 9, 3, true, 1);
    expect([pointer.x, pointer.y, pointer.pressX, pointer.pressY, pointer.buttons]).toEqual([9, 9, 6, 7, 3]);
    updatePointer(pointer, 9, 9, 0, true, 1);
    updatePointer(pointer, 2, 3, 2, true, 1);
    expect([pointer.pressX, pointer.pressY]).toEqual([2, 3]);
  });

  it('is read where an effect reading it draws: not where off, not reading or post-processing off', () => {
    const sky = effect('sky', true);
    const still = effect('still', false);
    const other = effect('other');
    const props = { enabled: true, sky: true, still: true, other: true };
    expect(readsPointer([sky, still, other], props, scene)).toBe('frame');
    expect(readsPointer([sky, still, other], { ...props, sky: false }, scene)).toBe(false);
    expect(readsPointer([still, other], props, scene)).toBe(false);
    expect(readsPointer([sky], { ...props, enabled: false }, scene)).toBe(false);
  });

  it('asks for an output frame where only output-phase effects read it, else a whole frame', () => {
    const background = effect('background', true, 'output');
    const sampled = effect('sampled', true, 'sample');
    const props = { enabled: true, background: true, sampled: true };
    expect(readsPointer([background], props, scene)).toBe('output');
    expect(readsPointer([background, sampled], props, scene)).toBe('frame');
    expect(readsPointer([background, sampled], { ...props, sampled: false }, scene)).toBe('output');
  });

  it("asks for a whole frame where the helpers' overlay puts an output-phase effect per sample", () => {
    // of an image stage: under the helpers, per sample with the overlay drawn
    const background = effect('background', true, 'output');
    const props = { enabled: true, background: true, image: true };
    expect(readsPointer([background], props, scene)).toBe('output');
    expect(readsPointer([background], props, scene, true)).toBe('frame');
    // after the image stages: per sample only where an effect under the helpers after it draws
    const late: ScreenEffect<boolean> = { ...background, stage: 'antialias' };
    const below: ScreenEffect<boolean> = { ...effect('image'), stage: 'antialias', belowHelpers: true };
    expect(readsPointer([late], props, scene, true)).toBe('output');
    expect(readsPointer([late, below], props, scene, true)).toBe('frame');
    expect(readsPointer([late, below], { ...props, image: false }, scene, true)).toBe('output');
  });
});
