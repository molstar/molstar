/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { getSignatureKey, type ObjectSignature } from '@molstar/graphics/gl/precompile';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { AutoItemClass } from '@molstar/graphics/gl/compute/cell-cull';
import { canCullOnGpu } from '@molstar/graphics/gl/renderable/merged';
import { getGeometrySignatures, withMergedSignatures } from '@molstar/graphics/repr/signatures';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';

function textureMesh(dIsoArena: boolean): ObjectSignature {
  return {
    type: 'texture-mesh',
    defines: { dIsoArena, dColorType: 'group', dVaryingGroup: true },
    linearTextures: [],
    doubleSided: false,
    hasReflection: false,
    opaque: true,
    transparent: false,
    emissive: false,
  } as ObjectSignature;
}

describe('merged signatures', () => {
  it("merge texture meshes in the vertex arena alone: WebGL's (in textures) keep their plain signature", () => {
    const inArena = withMergedSignatures([textureMesh(true)], {}, undefined, true);
    expect(inArena.map((s) => !!s.merged)).toEqual([true]);
    expect(inArena[0].defines.dSegmented).toBe(true);
    const inTextures = withMergedSignatures([textureMesh(false)], {}, undefined, true);
    expect(inTextures.map((s) => !!s.merged)).toEqual([false]);
    expect(inTextures[0].defines.dIsoArena).toBe(false);
  });

  it('tell items drawn by class where the objects are known to be many, surfaces not', () => {
    const graphics = {
      capabilities: { atomicMinMax64: false, indirectInstanceRanges: true },
      compute: { isKernelSupported: () => true },
    } as unknown as GraphicsContext;
    const of = (type: string, objects: number) =>
      withMergedSignatures(
        [{ ...textureMesh(type === 'texture-mesh'), type } as ObjectSignature],
        { gpuCulling: true },
        { objects, instances: 100_000, levels: 1, graphics },
        true,
      ).map((s) => [!!s.gpuCulled, !!s.itemClasses]);
    expect(canCullOnGpu(graphics)).toBe(true);
    for (const type of ['tubes', 'spheres', 'cylinders']) {
      // tubes of another finest grid an object of their own, of too few members for classes
      const few = type === 'tubes' ? [[true, false]] : [];
      expect(of(type, AutoItemClass.members)).toEqual([...few, [true, true]]);
      expect(of(type, AutoItemClass.members - 1)).toEqual([[true, false]]);
    }
    expect(of('texture-mesh', AutoItemClass.members)).toEqual([[true, false]]);
    const [s] = withMergedSignatures([textureMesh(true)], { gpuCulling: true }, undefined, true);
    expect(getSignatureKey({ ...s, itemClasses: true })).not.toBe(getSignatureKey(s));
    // surfaces whose levels are made as a view wants them: another program, of culled objects only
    expect(getSignatureKey({ ...s, isoClasses: true })).not.toBe(getSignatureKey(s));
    const unculled = { ...s, gpuCulled: false };
    expect(getSignatureKey({ ...unculled, isoClasses: true })).toBe(getSignatureKey(unculled));
  });

  it('give smoothed layers their per-vertex type whatever the theme prefers, as the layers smooth', () => {
    const props = { ...PD.getDefaultValues(Mesh.Params), smoothColors: { name: 'auto', params: {} }, resolution: 1 };
    const layers = {
      overpaint: true,
      transparency: true,
      emissive: false,
      substance: false,
      clipping: false,
      wiggle: false,
    };
    const types = (preferSmoothing: boolean, key: string) => {
      const ctx = {
        color: { types: ['group' as const], palette: false, preferSmoothing },
        size: { types: [] },
        layers,
      };
      const merged = withMergedSignatures(getGeometrySignatures(Mesh.Utils, props, ctx), {}, undefined, true);
      return new Set(merged.filter((s) => s.merged).map((s) => s.defines[key]));
    };
    // a theme by chain (no smoothing preferred): colors by group (read by index), the layers smoothed all the same
    expect(types(false, 'dColorType')).toEqual(new Set(['texture']));
    expect(types(false, 'dOverpaintType')).toEqual(new Set(['texture', 'vertexInstance']));
    expect(types(false, 'dTransparencyType')).toEqual(new Set(['texture', 'vertexInstance']));
    expect(types(true, 'dOverpaintType')).toEqual(new Set(['texture', 'vertexInstance']));
  });
});
