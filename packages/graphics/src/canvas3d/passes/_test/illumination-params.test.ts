/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Canvas3DParams, DefaultCanvas3DParams } from '../../canvas3d.js';
import { ImageParams } from '../image.js';
import { IlluminationParams } from '../params.js';

describe('Illumination params', () => {
  it('are a group switched by its enabled boolean, in the canvas and in the image', () => {
    expect((Canvas3DParams.illumination as PD.Group<any>).switchedBy).toBe('enabled');
    expect((ImageParams.illumination as PD.Group<any>).switchedBy).toBe('enabled');
  });

  it('keep the value shape: enabled one of the group values', () => {
    expect(DefaultCanvas3DParams.illumination).toEqual(PD.getDefaultValues(IlluminationParams));
    expect(DefaultCanvas3DParams.illumination.enabled).toBe(false);
  });

  it('mark the switch and the rows tuned first essential, the rest advanced', () => {
    const essential = Object.keys(IlluminationParams).filter((k) => (IlluminationParams as PD.Params)[k].isEssential);
    expect(essential).toEqual(['enabled', 'denoise', 'steps', 'bounces']);
  });
});
