/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { describe, expect, it } from 'vitest';
import {
  DofParams,
  getDofSamples,
  getOutlineRadius,
  getSsaoBlurTexels,
  MaxBlurReach,
  MaxDofSamples,
  MaxOutlineRadius,
  OutlineParams,
  SsaoParams,
} from '../params.js';
import { getMarkingEdgeOffset, MarkingParams } from '../marking.js';

// sizes in heights of the image (graphics spec, effects.md §1): the defaults draw master's look at 1080 pixels, the
// same share of a larger or smaller image
describe('effect sizes in heights of the image', () => {
  it("outlines: a pixel wide at 1080 (master's scale 1), wider with the image, at least a pixel", () => {
    const { width } = PD.getDefaultValues(OutlineParams);
    expect(getOutlineRadius(width, 1080)).toBe(0);
    // 2.16 pixels: 3 wide, the nearest odd width (a pixel's edges widened by r a side: 2r + 1)
    expect(getOutlineRadius(width, 2160)).toBe(1);
    // 4.32 pixels: 5 wide
    expect(getOutlineRadius(width, 4320)).toBe(2);
    expect(getOutlineRadius(3 / 1080, 1080)).toBe(1);
    expect(getOutlineRadius(5 / 1080, 1080)).toBe(2);
    expect(getOutlineRadius(width, 200)).toBe(0);
    expect(getOutlineRadius(1, 100000)).toBe(MaxOutlineRadius);
  });

  it("outlines: the least gap outlined, of the image's height at its depth, master's at 1080 (50 × 0.33 widths)", () => {
    const { depthGap } = PD.getDefaultValues(OutlineParams);
    // `OutlinePass`: the gap in pixels' widths at its depth, the frame's height of them the image's
    expect(Math.abs(depthGap * 1080 - 50 * 0.33) / (50 * 0.33)).toBeLessThan(0.02);
  });

  it("marking's edges: master's 2 pixels at 1080 (its reads a pixel apart), as wide a share of a larger image", () => {
    const { edgeWidth } = PD.getDefaultValues(MarkingParams);
    expect(getMarkingEdgeOffset(edgeWidth, 1080)).toBeCloseTo(1.026, 3);
    expect(getMarkingEdgeOffset(edgeWidth, 4320)).toBeCloseTo(4.104, 3);
    // at least a pixel apart
    expect(getMarkingEdgeOffset(edgeWidth, 200)).toBe(1);
  });

  it("depth of field: master's 9 samples a pixel apart at 1080, spread past its samples", () => {
    const { blurReach } = PD.getDefaultValues(DofParams);
    const at1080 = getDofSamples(blurReach, 1080);
    expect(at1080.samples).toBe(4);
    expect(at1080.spread).toBeCloseTo(1.08, 5);
    // the same share of a 4K image: twice the pixels
    expect(getDofSamples(blurReach, 2160).samples * getDofSamples(blurReach, 2160).spread).toBeCloseTo(8.64, 5);
    // past the samples, the spread reaches it
    const large = getDofSamples(0.1, 2160);
    expect(large.samples).toBe(MaxDofSamples);
    expect(large.samples * large.spread).toBeCloseTo(216, 5);
    expect(getDofSamples(0, 1080)).toEqual({ samples: 0, spread: 0 });
  });

  it("occlusion's blur: master's 15 taps at half resolution at 1080, in the pass's texels, cut past its maximum", () => {
    const { blurReach } = PD.getDefaultValues(SsaoParams);
    expect(getSsaoBlurTexels(blurReach, 1080, 0.5)).toBe(7);
    // a pixel ratio of 2: the occlusion at a quarter, the same texels
    expect(getSsaoBlurTexels(blurReach, 2160, 0.25)).toBe(7);
    expect(getSsaoBlurTexels(blurReach, 4320, 0.5)).toBe(28);
    expect(getSsaoBlurTexels(blurReach, 16384, 0.5)).toBe(MaxBlurReach);
    expect(getSsaoBlurTexels(0, 1080, 0.5)).toBe(0);
  });
});
