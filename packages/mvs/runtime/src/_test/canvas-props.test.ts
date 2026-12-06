/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Canvas3DParams } from '@molstar/graphics/canvas3d/canvas3d';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { describe, expect, it } from 'vitest';
import { modifyCanvasProps } from '../camera.js';

describe("an MVS canvas node's post-processing params", () => {
  it("old names of renamed params load at their meaning: occlusion's exponents as Å, depth of field's `PPM`", () => {
    const canvas = {
      params: {},
      custom: {
        molstar_postprocessing: {
          enable_ssao: true,
          ssao_params: { radius: 8, multiScale: { name: 'on', params: { baseRadius: 3, spacing: 2, reach: 2 } } },
          enable_depth_of_field: true,
          depth_of_field_params: { PPM: 50 },
        },
      },
    } as any;
    const props = modifyCanvasProps(PD.getDefaultValues(Canvas3DParams), canvas, undefined);
    const occlusion = props.postprocessing.occlusion as any;
    expect(occlusion.params.distance).toBe(256);
    expect(occlusion.params.multiScale.params.baseDistance).toBe(8);
    expect((props.postprocessing.dof as any).params.focusRange).toBe(50);
  });
});
