/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @module-tag medium

import { describe, expect, it } from 'vitest';
import { now } from '@molstar/core/util/now';
import { WboitPass } from '@molstar/graphics/canvas3d/passes/wboit';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultRegistry } from '@molstar/engine/default-registry';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { DefaultPasses } from '@molstar/engine/registry/passes';
import { WebGPU } from './webgpu-module.js';

/** a grid of atoms, some transparent (drawn by the transparency mode) */
const Pdb = `${Array.from({ length: 24 }, (_, i) => {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const serial = String(i + 1).padStart(5);
  const residue = String(i + 1).padStart(4);
  const [x, y, z] = [(i % 4) * 2.5, Math.floor(i / 4) * 2.5, (i % 3) * 1.5];
  return `ATOM  ${serial}  CA  ALA A${residue}    ${f(x)}${f(y)}${f(z)}  1.00  0.00           C`;
}).join('\n')}\nEND\n`;

const Size = 64;

/** A plugin of the default spec, its registry without the optional passes where `passes` is false */
async function createPlugin(passes: boolean) {
  const spec = DefaultPluginSpec();
  const registry = passes ? spec.registry : DefaultRegistry.filter((e) => e !== DefaultPasses);
  const plugin = await HeadlessPluginContext.create(
    { webgpu: WebGPU.module! },
    { ...spec, registry },
    { width: Size, height: Size },
    { backend: 'webgpu' },
  );
  await plugin.init();
  const data = await plugin.builders.data.rawData({ data: Pdb, label: 'test' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  const structure = await plugin.builders.structure.createStructure(model);
  await plugin.builders.structure.representation.addRepresentation(structure, {
    type: 'spacefill',
    typeParams: { alpha: 0.6 },
  });
  return plugin;
}

/** A few frames of the canvas (every pass it plans drawn), then the image */
async function draw(plugin: HeadlessPluginContext) {
  const canvas = plugin.canvas3d!;
  let time = now();
  for (let i = 0; i < 4; ++i) {
    canvas.requestDraw();
    canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
    await canvas.graphics.resources.pending.whenReady();
  }
  expect((canvas.graphics as { takeErrors(): unknown[] }).takeErrors()).toEqual([]);
  return Array.from((await plugin.getImageRaw({ width: Size, height: Size })).data);
}

describe.skipIf(!WebGPU.module)('a pass replaced in the set on WebGPU', () => {
  it("draws with the new class's instance, not the old one's", { timeout: 60_000 }, async () => {
    const plugin = await HeadlessPluginContext.create(
      { webgpu: WebGPU.module! },
      DefaultPluginSpec(),
      { width: 16, height: 16 },
      { backend: 'webgpu' },
    );
    try {
      await plugin.init();
      const data = await plugin.builders.data.rawData({ data: Pdb, label: 'test' });
      const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
      const model = await plugin.builders.structure.createModel(trajectory);
      const structure = await plugin.builders.structure.createStructure(model);
      await plugin.builders.structure.representation.addRepresentation(structure, {
        type: 'spacefill',
        typeParams: { alpha: 0.5 },
      });
      plugin.setCanvas3DContextProps({ transparency: 'wboit' });
      const canvas = plugin.canvas3d!;
      const frame = async () => {
        for (let i = 0; i < 2; ++i) {
          canvas.commit(true);
          canvas.requestDraw();
          canvas.tick(now(), { isSynchronous: true });
          await canvas.graphics.resources.pending.whenReady();
        }
      };
      await frame();
      const { passes } = plugin.canvas3dContext!;
      const old = passes.draw.wboit;
      expect(old).toBeInstanceOf(WboitPass);
      class Replacement extends WboitPass {}
      const set = plugin.canvas3dPasses;
      set.remove({ wboit: WboitPass });
      set.add({ wboit: Replacement });
      try {
        await frame();
        expect(passes.draw.wboit).toBeInstanceOf(Replacement);
        expect(passes.draw.wboit).not.toBe(old);
        expect(canvas.graphics.takeErrors()).toEqual([]);
      } finally {
        set.remove({ wboit: Replacement });
        set.add({ wboit: WboitPass });
      }
    } finally {
      plugin.dispose();
    }
  });
});

describe.skipIf(!WebGPU.module)('the optional passes of a plugin on WebGPU', () => {
  it('draw without them as unsupported ones, and as the defaults once registered', {
    tags: ['medium'],
    timeout: 120_000,
  }, async () => {
    const without = await createPlugin(false);
    const blended = await createPlugin(true);
    const full = await createPlugin(true);
    try {
      expect(without.canvas3dContext!.passes.draw.transparency).toBe('blended');
      expect(without.canvas3dContext!.passes.multiSample).toBeUndefined();
      expect(without.canvas3dContext!.passes.illumination).toBeUndefined();
      // their props kept (the context's transparency, the canvas's multi-sampling)
      expect(without.canvas3dContext!.props.transparency).toBe('wboit');
      expect(without.canvas3d!.props.multiSample.mode).not.toBe('off');

      // as a plugin with them, its transparency blended and multi-sampling off
      blended.canvas3dContext!.setProps({ transparency: 'blended' });
      blended.canvas3d!.setProps({ multiSample: { ...blended.canvas3d!.props.multiSample, mode: 'off' } });
      blended.renderer.imagePass.setProps({
        multiSample: { ...blended.renderer.imagePass.props.multiSample, mode: 'off' },
      });
      const image = await draw(without);
      expect(image).toEqual(await draw(blended));

      // registered later: drawn from then on, as the defaults
      without.register(DefaultPasses);
      expect(without.canvas3dContext!.passes.draw.transparency).toBe('wboit');
      const registered = await draw(without);
      expect(registered).not.toEqual(image);
      expect(registered).toEqual(await draw(full));
    } finally {
      without.dispose();
      blended.dispose();
      full.dispose();
    }
  });
});
