/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { until } from '@molstar/test-harness/wait';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { BaseGeometry } from '@molstar/graphics/geo/geometry/base';
import type { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';
import type { StorageBuffer } from '@molstar/graphics/gl/compute';
import { releaseScratchBuffers, ScratchIdleMs } from '@molstar/graphics/gl/compute/scratch';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import {
  createTargetGeometry,
  destroyTargetGeometry,
} from '@molstar/graphics/repr/particles/representation/target/geometry';
import { createTargetMember } from '@molstar/graphics/repr/particles/representation/target/member';
import { type ParticleTargetProps } from '@molstar/graphics/repr/particles/representation/target/common';
import { ParticleTargetStructureParams } from '@molstar/graphics/repr/particles/representation/target/params';
import { createResidentSurfaceLevels } from '@molstar/graphics/repr/particles/representation/target/resident-levels';
import type { VisualContext } from '@molstar/graphics/repr/visual';
import { Theme } from '@molstar/graphics/theme/theme';
import type { ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { ParticleSites } from '@molstar/model/model/particles/particle-list';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

/** `count` sites of `typeCount` radii as a pack has them, and the same not quantized */
function createTargets(count: number, typeCount: number) {
  const n = Math.ceil(Math.cbrt(count));
  const origin = Vec3.create(90, -70, 3);
  const scale = 0.01;
  const typeRadii = Float32Array.from({ length: typeCount }, (_, t) => 1.2 + (1.2 * t) / typeCount);
  const data = new Int16Array(4 * count);
  const positions = new Float32Array(3 * count);
  const radii = new Float32Array(count);
  for (let i = 0; i < count; ++i) {
    for (let d = 0; d < 3; ++d) {
      data[4 * i + d] = Math.round((3 * ((Math.floor(i / n ** d) % n) - n / 2) + Math.sin(i * (d + 1))) / scale);
      positions[3 * i + d] = origin[d] + scale * data[4 * i + d];
    }
    data[4 * i + 3] = i % typeCount;
    radii[i] = typeRadii[i % typeCount];
  }
  const packed = ParticleSites.ofQuantized(count, { data, origin, scale, typeRadii });
  const toTarget = (sites: ParticleSites) => ({ kind: 'sites', sites, center: Vec3.clone(origin) }) as ParticleTarget;
  return { packed: toTarget(packed), gathered: toTarget({ count, positions, radii }) };
}

const getProps = (props: object) =>
  ({
    ...PD.getDefaultValues(BaseGeometry.Params),
    ...PD.getDefaultValues(ParticleTargetStructureParams),
    quality: 'custom',
    tryUseGpu: true,
    ...props,
  }) as unknown as ParticleTargetProps;

describe.skipIf(!WebGPU.module)("a particle target's surfaces of packed atoms on WebGPU", () => {
  let plugin: Awaited<ReturnType<typeof createWebGPUPlugin>>;
  let graphics: GraphicsContext;
  let ctx: VisualContext;
  beforeAll(async () => {
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    await plugin.init();
    graphics = plugin.canvas3d!.graphics as GraphicsContext;
    ctx = { graphics, runtime: SyncRuntimeContext } as unknown as VisualContext;
  });
  afterAll(() => plugin?.dispose());

  const theme = Theme.createEmpty();

  for (const type of ['molecular-surface', 'gaussian-surface']) {
    it(`are those of the same atoms gathered, of one, two and many types, at every grid: ${type}`, {
      tags: type === 'molecular-surface' ? [] : ['medium'],
    }, async () => {
      for (const [count, typeCount] of [
        [1, 1],
        [2, 2],
        [300, 60],
      ]) {
        const targets = createTargets(count, typeCount);
        for (const props of [
          { lodTolerance: 0, resolution: 0.5 },
          { lodTolerance: 0, resolution: 3 },
          { lodTolerance: 0.5, resolution: 1, lodRange: [0, 2, 0], lodFinest: 1 },
          { lodTolerance: 8, resolution: 2, lodRange: [2, 4, 1], lodFinest: 1 },
        ]) {
          const label = `${count} atoms, ${JSON.stringify(props)}`;
          const counts: number[] = [];
          for (const target of [targets.gathered, targets.packed]) {
            const mesh = await createTargetGeometry(ctx, target, theme, getProps({ type, ...props }), graphics);
            expect(mesh.kind, label).toBe('texture-mesh');
            const { arena } = mesh as TextureMesh;
            await arena.extracted;
            counts.push(arena.readCount!);
            destroyTargetGeometry(mesh);
          }
          // a sphere through points of its grid: the cells there cut or not by rounding
          const off = count === 1 ? 0.2 : 0.01;
          // a grid coarser than the atoms may miss a few
          if (props.resolution < 2) expect(counts[0], label).toBeGreaterThan(0);
          expect(Math.abs(counts[1] - counts[0]), label).toBeLessThanOrEqual(off * counts[0]);
        }
      }
    });
  }

  // the texture a surface made alone reads its density from: shared, only grown, held for good before
  it('let their density texture go once unused for a while, the next surface as the one before', async () => {
    const target = createTargets(300, 3).packed;
    const props = getProps({ type: 'gaussian-surface', lodTolerance: 0, resolution: 0.5 });
    // the release armed as the surface is made: faked from before it, none armed by the tests before
    releaseScratchBuffers(graphics.compute!);
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout', 'performance'] });
    try {
      const create = async () => {
        const mesh = (await createTargetGeometry(ctx, target, theme, props, graphics)) as TextureMesh;
        await mesh.arena.extracted;
        await graphics.resources.pending.whenReady();
        const count = mesh.arena.readCount!;
        destroyTargetGeometry(mesh);
        return count;
      };
      const count = await create();
      expect(count).toBeGreaterThan(0);
      const held = graphics.resources.getByteCounts().texture;
      vi.advanceTimersByTime(ScratchIdleMs + 100);
      // 8 bytes a cell of a grid of 21 Å at least a side, at half an Å
      expect(held - graphics.resources.getByteCounts().texture).toBeGreaterThan(8 * 40 ** 3);
      expect(await create()).toBe(count);
      expect(graphics.resources.getByteCounts().texture).toBe(held);
    } finally {
      vi.useRealTimers();
    }
  });

  it("keep a list's atoms on the GPU till most are unused or it is gone, none of a surface made after", async () => {
    const compute = graphics.compute!;
    const live = new Set<StorageBuffer>();
    const { createBuffer } = compute;
    const made = vi.spyOn(compute, 'createBuffer').mockImplementation((byteLength, label) => {
      const buffer = createBuffer.call(compute, byteLength, label);
      if (label !== 'packed atoms') return buffer;
      live.add(buffer);
      const destroy = buffer.destroy.bind(buffer);
      buffer.destroy = () => {
        live.delete(buffer);
        destroy();
      };
      return buffer;
    });
    const targets = [createTargets(60, 3).packed, createTargets(400, 4).packed];
    const props = getProps({ type: 'molecular-surface', lodTolerance: 0.5, resolution: 1 });
    const members: Awaited<ReturnType<typeof createTargetMember>>[] = [];
    let begun: (() => void) | undefined;
    const create = async () => {
      const residents = createResidentSurfaceLevels({
        getGraphics: () => graphics,
        getTheme() {
          begun?.();
          return theme;
        },
        materialId: 0,
        written: () => {},
        told: () => {},
        run: (turn) => turn(SyncRuntimeContext),
        getMemory: () => 0,
        isLive: () => true,
      });
      for (let id = 0; id < 2; ++id) {
        const own = residents.add(id, targets[id], props)!;
        const member = await createTargetMember(ctx, targets[id], theme, own, graphics, 0);
        members.push(member);
        residents.setObject(id, member.renderObject);
      }
      return residents;
    };
    const lists: Awaited<ReturnType<typeof create>>[] = [];
    try {
      const residents = await create();
      lists.push(residents);
      expect(live.size).toBe(0);
      residents.tell([0, 1], [0, 0]);
      await residents.whenMade();
      expect(live.size).toBe(1);
      // the smaller one gone: kept
      residents.retain(new Set([1]));
      expect(live.size).toBe(1);
      residents.clear();
      expect(live.size).toBe(0);

      // the larger one gone, most of what is held: let go
      const other = await create();
      lists.push(other);
      other.tell([0, 1], [0, 0]);
      await other.whenMade();
      expect(live.size).toBe(1);
      other.retain(new Set([0]));
      expect(live.size).toBe(0);

      // gone with its list
      const gone = await create();
      lists.push(gone);
      gone.tell([0, 1], [0, 0]);
      await gone.whenMade();
      expect(live.size).toBe(1);
      gone.dispose();
      expect(live.size).toBe(0);

      // its list gone once a surface is begun, before the surface asks for its atoms
      const late = await create();
      lists.push(late);
      begun = vi.fn(() => queueMicrotask(() => late.dispose()));
      releaseScratchBuffers(compute);
      const uploads = made.mock.calls.length;
      late.tell([0, 1], [0, 0]);
      await late.whenMade();
      // uploaded for the surface alone
      const isUploaded = () => made.mock.calls.slice(uploads).some(([, label]) => label === 'gathered atoms');
      await until(() => isUploaded() && live.size === 0, { message: 'atoms not uploaded, or kept' });
      expect(begun).toHaveBeenCalled();
    } finally {
      for (const list of lists) list.dispose();
      for (const member of members) destroyTargetGeometry(member.geometry);
      made.mockRestore();
    }
    expect(live.size).toBe(0);
  });
});
