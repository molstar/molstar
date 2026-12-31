/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Canvas3DParams } from '@molstar/graphics/canvas3d/canvas3d';
import { DefaultCanvasEffects } from '@molstar/graphics/canvas3d/effects/default';
import { EffectList } from '@molstar/graphics/canvas3d/effects/effect-list';
import { MaxLightCount } from '@molstar/graphics/gl/renderable/schema';
import { engineLook, patchLook, ShownEffects } from '../look.js';
import { fitted } from '../../../values/fitted.js';
import { fittedCanvas, fittedLook } from '../look-of-file.js';
import { ofSide } from './sides.js';

// What a file says of the canvas (plugin › Canvas › Look and device): nothing of a look is lost, nothing else is in.

/** Every choice of every mapped param, by its defaults. */
function everyChoice(p: PD.Any, path = ''): [string, PD.Any, unknown][] {
  if (p.type === 'group') return Object.entries(p.params).flatMap(([k, q]) => everyChoice(q as PD.Any, `${path}.${k}`));
  if (p.type !== 'mapped') return [[path, p, p.defaultValue]];
  return p.select.options.flatMap(([name]) => {
    const q = p.map(name);
    return [
      [`${path}:${name}`, p, { name, params: q.defaultValue }] as [string, PD.Any, unknown],
      ...everyChoice(q, `${path}:${name}`),
    ];
  });
}

describe('what a file says of the canvas', () => {
  it('every param of the canvas takes its own default', () => {
    for (const [path, p, v] of everyChoice(PD.Group(Canvas3DParams) as PD.Any)) {
      // (the effects' order: by effect id, read apart)
      if (path !== '.postprocessing.priority') expect(fitted(p, v, 16), path).toEqual(v);
    }
  });

  it('a whole look is as it was, effects off with their params and an own background too', () => {
    const look = patchLook(engineLook(), {
      background: { color: 0x123456, own: true, style: { name: 'image', params: { opacity: 0.5 } } },
      illumination: { params: { denoiseTolerance: [0.2, 0.9] } },
      effectOrder: { bloom: 3, 'my-effect': 7 },
      marking: { adaptive: true },
      shadow: { on: false, params: { steps: 7 } },
      ...Object.fromEntries(ShownEffects.slice(2).map((id) => [id, { on: true }])),
    });
    expect(patchLook(engineLook(), fittedLook(JSON.parse(JSON.stringify(look))))).toEqual(look);
  });

  it('the light of a room, of the skybox, of an image, each with its own items', () => {
    const lit = (name: string, params = {}) => fittedLook({ lighting: { params: { environment: { name, params } } } });
    expect(lit('sky', { saturation: 0.5 }).lighting?.params).toMatchObject({
      environment: { name: 'sky', params: { saturation: 0.5 } },
    });
    expect(lit('skybox').lighting?.params).toMatchObject({ environment: { name: 'skybox' } });
    const source = { name: 'url', params: 'https://example.org/a.hdr' };
    expect(lit('image', { source, fixedTo: 'wall' }).lighting?.params).toEqual({
      environment: { name: 'image', params: { source } },
    });
    expect(lit('room').lighting?.params).toEqual({});
  });

  it('a panorama behind the scene, its address and turn', () => {
    const source = { name: 'url', params: 'https://example.org/a.hdr' };
    const style = { name: 'panorama', params: { source, rotation: { y: 400 }, faces: {} } };
    expect(fittedLook({ background: { style } })).toEqual({
      background: { style: { name: 'panorama', params: { source, rotation: { y: 360 } } } },
    });
  });

  it('what is unknown, of another kind or out of range is not: the defaults’, or the nearest', () => {
    const bad = JSON.parse(`{
      "__proto__": { "polluted": 1 }, "nothing": { "x": 1 }, "camera": "wide",
      "background": { "color": "red; }", "own": "yes", "transparent": 1, "style": { "name": "constructor" }, "more": {} },
      "lighting": { "light": 7, "exposure": 1e9, "colorSpace": "cmyk", "ambient": { "intensity": null } },
      "illumination": { "on": true, "params": { "steps": 1e12, "bounces": -4, "maxIterations": 99 } },
      "effectOrder": { "bloom": "first" }, "fog": [1]
    }`);
    expect(fittedLook(bad)).toEqual({
      background: {},
      lighting: { exposure: 3, ambient: {} },
      illumination: { on: true, params: { steps: 1024, bounces: 1 } },
      effectOrder: {},
    });
    for (const none of [undefined, null, 1, 'x', []]) expect(fittedLook(none)).toEqual({});
  });

  it('a frame’s canvas the same', () => {
    const effects = new EffectList(DefaultCanvasEffects);
    const all = PD.getDefaultValues(Canvas3DParams);
    const props = ofSide(all, 'look');
    expect(fittedCanvas({ props: all, ownBackground: true }, effects)).toEqual({
      props,
      isPartial: true,
      ownBackground: true,
    });
    const far = { ...all, sceneRadiusFactor: 1e9, x: 1 };
    expect(fittedCanvas({ props: far, ownBackground: 'yes' }, effects)).toEqual({
      props: { ...props, sceneRadiusFactor: 10 },
      isPartial: true,
    });
    // (nothing said, or what is said of no kind)
    for (const none of [{}, { postprocessing: 1 }, { postprocessing: { priority: {} }, renderer: 'x' }])
      expect(fittedCanvas({ props: none, ownBackground: true }, effects)?.ownBackground).toBe(true);
    expect(fittedCanvas({ props: 'x' }, effects)).toBeUndefined();
  });

  it('as many lights as are drawn', () => {
    const light = Array.from({ length: 1000 }, () => ({ inclination: 10 }));
    expect(fittedLook({ lighting: { light } }).lighting?.light).toHaveLength(MaxLightCount);
  });
});
