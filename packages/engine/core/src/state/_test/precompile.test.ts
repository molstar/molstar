/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { PluginContext } from '@molstar/engine/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createVolumeRepresentationParams } from '@molstar/engine/state/helpers/volume-representation-params';
import { StateTree } from '@molstar/core/state';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { PluginStateObject, PluginStateTransform } from '@molstar/engine/state/objects';
import {
  getSnapshotsPrecompileList,
  getTreePrecompileList,
  registerTransformSignatures,
} from '@molstar/engine/state/precompile';
import { VolumeRepresentation3D } from '@molstar/engine/state/transforms/volume/representation';

describe('precompile lists from state trees', () => {
  it('take an undefined param as its default (MVS writes `clip: undefined` without clip nodes)', async () => {
    const plugin = new PluginContext(DefaultPluginSpec());
    await plugin.init();
    try {
      const params = createVolumeRepresentationParams(plugin, undefined, { type: 'isosurface' });
      const derive = (typeParams: object) => {
        const builder = plugin.build();
        builder.toRoot().apply(VolumeRepresentation3D, { ...params, type: { name: 'isosurface', params: typeParams } });
        return getTreePrecompileList(plugin, builder.getTree()).objects;
      };
      const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
      const withDefaults = derive({ ...params.type.params });
      const withUndefined = derive({ ...params.type.params, clip: undefined });
      expect(warn).not.toHaveBeenCalled();
      expect(withUndefined.length).toBeGreaterThan(0);
      expect(withUndefined).toEqual(withDefaults);
    } finally {
      plugin.dispose();
    }
  });

  it("plan a snapshot's canvas props as it applies them: an older snapshot's missing keys their defaults", async () => {
    const plugin = new PluginContext(DefaultPluginSpec());
    await plugin.init();
    try {
      // a session of 2021: postprocessing without `enabled`, occlusion without the params added since
      const postprocessing = {
        occlusion: { name: 'on', params: { samples: 32 } },
        outline: { name: 'off', params: {} },
      };
      const snapshot = { id: 'a', canvas3d: { props: { postprocessing } } } as any;
      const { props } = getSnapshotsPrecompileList(plugin, [snapshot]);
      expect(props).toHaveLength(1);
      const p = props[0].postprocessing!;
      expect(p.enabled).toBe(true);
      expect(p.occlusion.name).toBe('on');
      expect((p.occlusion.params as { transparentThreshold?: number }).transparentThreshold).toBeTypeOf('number');
    } finally {
      plugin.dispose();
    }
  });
});

describe('precompile lists from snapshots', () => {
  it('of a level of detail set along the steps: its fade is among them', async () => {
    const plugin = new PluginContext(DefaultPluginSpec());
    await plugin.init();
    try {
      const params = createVolumeRepresentationParams(plugin, undefined, { type: 'isosurface' });
      const snapshot = (id: string, lod: number[]) => {
        const type = { name: 'isosurface', params: { ...params.type.params, lod } };
        const tree = plugin
          .build()
          .toRoot()
          .apply(VolumeRepresentation3D, { ...params, type })
          .getTree();
        return { id, data: { tree: StateTree.toJSON(tree) } } as any;
      };
      const { list } = getSnapshotsPrecompileList(plugin, [snapshot('a', [0, 0, 0]), snapshot('b', [1, 500, 20])]);
      const fades = new Set(list.objects.map((o) => (o.defines as Record<string, unknown>).dLodFade));
      expect(fades).toEqual(new Set([false, true]));
    } finally {
      plugin.dispose();
    }
  });

  it('derive what differs in more than its numbers: the frames of a mesh moved, its opacity from full to none', async () => {
    const plugin = new PluginContext(DefaultPluginSpec());
    await plugin.init();
    try {
      const Moved = PluginStateTransform.BuiltIn({
        name: 'test-precompile-moved',
        display: 'Moved',
        from: PluginStateObject.Root,
        to: PluginStateObject.Shape.Provider,
        params: { mesh: PD.Value<object>({}), alpha: PD.Numeric(1) },
      })({ apply: () => undefined as never });
      const derived: number[] = [];
      registerTransformSignatures(Moved, (p) => {
        derived.push(p.alpha);
        return [];
      });
      const frame = (i: number, alpha: number) => {
        const vertices = Array.from({ length: 30 }, (_, k) => k + i / 7);
        const tree = plugin
          .build()
          .toRoot()
          .apply(Moved, { mesh: { vertices, center: [i, 0, 1] }, alpha })
          .getTree();
        return { durationInMs: 1, data: { tree: StateTree.toJSON(tree) } };
      };
      const frames = [1, 1, 1, 0.75, 0.5, 0.25, 0].map((alpha, i) => frame(i, alpha));
      getSnapshotsPrecompileList(plugin, [{ id: 'a', transition: { frames } } as any]);
      expect(derived).toEqual([1, 0.75, 0]);
    } finally {
      plugin.dispose();
    }
  });

  it("normalize the snapshots' canvas props: a session's of an older version gets what was added since", async () => {
    const plugin = new PluginContext(DefaultPluginSpec());
    await plugin.init();
    try {
      // post-processing as saved before the glow light: planning reads it
      const old = { postprocessing: { enabled: true, occlusion: { name: 'off', params: {} } } };
      const { props } = getSnapshotsPrecompileList(plugin, [{ id: 'a', canvas3d: { props: old } } as any]);
      expect(props).toHaveLength(1);
      const postprocessing = props[0].postprocessing as Record<string, any>;
      expect(postprocessing.glowLight?.name).toBeDefined();
      expect(postprocessing.occlusion.name).toBe('off');
    } finally {
      plugin.dispose();
    }
  });
});
