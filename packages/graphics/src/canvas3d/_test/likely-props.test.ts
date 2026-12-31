/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { deepClone } from '@molstar/core/util/object';
import { type Canvas3DProps, DefaultCanvas3DParams } from '../canvas3d-params.js';
import { DefaultCanvasEffects } from '../effects/default.js';
import { getLikelyProps, type LikelyPropsContext } from '../likely-props.js';

const All: LikelyPropsContext = {
  effects: DefaultCanvasEffects,
  illumination: true,
  transparency: 'wboit',
  transparencies: ['wboit', 'dpoit', 'blended'],
};

const get = (change: (p: Canvas3DProps) => void = () => {}, ctx: Partial<LikelyPropsContext> = {}) => {
  const props = deepClone(DefaultCanvas3DParams) as Canvas3DProps;
  change(props);
  return { props, likely: [...getLikelyProps(props, { ...All, ...ctx })] };
};

describe('the props likely next', () => {
  it('change one thing each: illumination, the projection, every effect, the other transparency modes', () => {
    const { props, likely } = get();
    expect(likely.map((p) => Object.keys(p))).toEqual([
      ['illumination'],
      ['camera'],
      ...DefaultCanvasEffects.map(() => ['postprocessing']),
      ['transparency'],
      ['transparency'],
    ]);
    expect(likely[0].illumination).toEqual({ ...props.illumination, enabled: !props.illumination.enabled });
    expect(likely.slice(-2).map((p) => p.transparency)).toEqual(['dpoit', 'blended']);
    const effects = likely.filter((p) => p.postprocessing);
    effects.forEach(({ postprocessing }, i) => {
      const { id } = DefaultCanvasEffects[i];
      const [value, before] = [postprocessing, props.postprocessing].map((p) => (p as Record<string, any>)[id]);
      // switched, the rest as it is
      expect((value.name === 'off') !== (before.name === 'off')).toBe(true);
      expect({ ...postprocessing, [id]: before }).toEqual(props.postprocessing);
    });
  });

  it('switch an effect on with its defaults', () => {
    const { likely } = get((p) => {
      p.postprocessing.outline = { name: 'off', params: {} };
      p.postprocessing.antialiasing = { name: 'off', params: {} };
    });
    const values = likely.map((p) => p.postprocessing as Record<string, any> | undefined);
    const outline = values.find((v) => v && v.outline.name !== 'off')!.outline;
    expect(outline).toMatchObject({ name: 'on', params: { includeTransparent: true } });
    // of several values its default
    expect(values.some((v) => v?.antialiasing.name === 'smaa')).toBe(true);
  });

  it('turn stereo off with an orthographic camera', () => {
    const { likely } = get((p) => {
      p.camera.stereo.name = 'on';
    });
    expect(likely[1].camera).toMatchObject({ mode: 'orthographic', stereo: { name: 'off' } });
    const back = get((p) => {
      p.camera.mode = 'orthographic';
    });
    expect(back.likely[1].camera!.mode).toBe('perspective');
  });

  it('leave out what the context cannot draw, and the effects where the post-processing is off', () => {
    const { likely } = get(
      (p) => {
        p.postprocessing.enabled = false;
      },
      { illumination: false, transparencies: ['wboit'] },
    );
    expect(likely.map((p) => Object.keys(p))).toEqual([['camera']]);
  });
});
