/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { Vec2 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ClipGhostParams } from '@molstar/graphics/canvas3d/passes/clip-ghost';
import { DofParams } from '@molstar/graphics/canvas3d/passes/dof';
import { FxaaParams } from '@molstar/graphics/canvas3d/passes/fxaa';
import { OutlineParams } from '@molstar/graphics/canvas3d/passes/outline';
import { SsaoParams } from '@molstar/graphics/canvas3d/passes/params';
import {
  createSignatureProgramItem,
  getObjectSignature,
  getSignatureKey,
  type ObjectSignature,
} from '@molstar/graphics/gl/precompile';
import { Renderer, type RendererProps } from '@molstar/graphics/gl/renderer';
import { Scene } from '@molstar/graphics/gl/scene';
import type { GlobalDefines } from '@molstar/graphics/gl/renderable/schema';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
// contexts of their own (`own`): two at once compared (what one compiles, the other does not)
import { WebGPU } from './webgpu-module.js';

const Pdb = `ATOM      1  N   ALA A   1      -1.458   0.000   0.000  1.00  0.00           N
ATOM      2  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C
ATOM      3  C   ALA A   1       0.551   1.420   0.000  1.00  0.00           C
ATOM      4  O   ALA A   1      -0.200   2.390   0.000  1.00  0.00           O
ATOM      5  CB  ALA A   1       0.540  -0.760  -1.210  1.00  0.00           C
ATOM      6  N   GLY A   2       1.870   1.550   0.000  1.00  0.00           N
ATOM      7  CA  GLY A   2       2.520   2.860   0.000  1.00  0.00           C
ATOM      8  C   GLY A   2       4.030   2.720   0.000  1.00  0.00           C
ATOM      9  O   GLY A   2       4.570   1.610   0.000  1.00  0.00           O
HETATM   10  O   HOH A   3       6.000   0.000   0.000  1.00  0.00           O
END
`;

const Passes: Renderer.Pass[] = [
  { name: 'opaque' },
  { name: 'wboitTransparent' },
  { name: 'blendedTransparent' },
  { name: 'depthOpaque' },
  { name: 'depthTransparent' },
  { name: 'markingDepth' },
  { name: 'markingMask' },
  { name: 'pick', variant: 'pick' },
];

const createPlugin = async () => {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 32, height: 32 }, { own: true });
  await plugin.init();
  // the lists under test only: the representation transforms prepare their objects while they build too (here also
  // the label's text, which has no canvas to draw its glyphs with and so draws nothing)
  plugin.canvas3d!.prepareObjects = () => {};
  const graphics = plugin.canvas3d!.graphics;
  // the draw pass's formats, with stencil
  const target = graphics.describeTarget(graphics.createRenderTarget(8, 8, 'depth-stencil'));
  return { plugin, graphics, renderer: Renderer.create(graphics), target };
};

/** meshes, sphere and cylinder impostors, text; opaque, transparent, double sided */
async function addRepresentations(plugin: HeadlessPluginContext) {
  const data = await plugin.builders.data.rawData({ data: Pdb, label: 'test' });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  const structure = await plugin.builders.structure.createStructure(model);
  const { representation } = plugin.builders.structure;
  await representation.addRepresentation(structure, { type: 'cartoon' });
  await representation.addRepresentation(structure, { type: 'ball-and-stick', typeParams: { alpha: 0.5 } });
  await representation.addRepresentation(structure, { type: 'label' });
  await representation.addRepresentation(structure, {
    type: 'molecular-surface',
    typeParams: { doubleSided: true, transparentBackfaces: 'on' },
  });
  plugin.canvas3d!.commit(true);
}

async function addScene(plugin: HeadlessPluginContext) {
  await addRepresentations(plugin);
  // a scene of the plugin's render objects, as Canvas3D draws them
  const scene = Scene.create(plugin.canvas3d!.graphics, Transparency, Globals);
  for (const ro of plugin.canvas3d!.getRenderObjects()) scene.add(ro);
  scene.commit();
  return scene;
}

const Transparency = 'wboit';
/** a render pipeline's compile, of the work `pending` tracks */
const isRenderPipeline = (label: string) => label.startsWith('pipeline ');
const Globals: GlobalDefines = { dColorMarker: true, dLightCount: 1, dLinearColor: false };

describe.skipIf(!WebGPU.module)('object signatures on WebGPU', () => {
  it('prepare the programs and pipelines of their objects, also in another context', { tags: ['medium'] }, async () => {
    const a = await createPlugin();
    const b = await createPlugin();
    try {
      const scene = await addScene(a.plugin);
      expect(scene.renderables.length).toBeGreaterThan(3);
      const { resources } = a.graphics;
      for (const pass of Passes) {
        await resources.preparePipelines(a.renderer.collect(pass, scene, a.target, { all: true }));
      }

      // signatures as plain data (as a precompile list stores them), deduplicated
      const signatures = new Map<string, ObjectSignature>();
      for (const r of scene.renderables) {
        const signature = getObjectSignature(r);
        expect(signature).toBeDefined();
        signatures.set(getSignatureKey(signature!), JSON.parse(JSON.stringify(signature)));
      }
      const items = [...signatures.values()].map((signature) => ({
        signature,
        item: createSignatureProgramItem(a.graphics, signature, Transparency, Globals)!,
      }));

      // in the same context: the objects' programs and pipelines, nothing new
      const programs = a.graphics.stats.resourceCounts.program;
      const tracked = resources.pending.trackedCount;
      let requestCount = 0;
      for (const pass of Passes) {
        const requests = a.renderer.collectSignatures(pass, items, a.target, { all: true });
        expect(requests.length).toBeGreaterThan(0);
        requestCount += requests.length;
        await resources.preparePipelines(requests);
      }
      expect(requestCount).toBeGreaterThanOrEqual(items.length * Passes.length);
      expect(resources.pending.trackedSince(tracked)).toEqual([]);
      expect(a.graphics.stats.resourceCounts.program).toBe(programs);
      for (const { item } of items) item.destroy();

      // in a new context, prepared from the signatures before the objects exist: drawing them compiles nothing more
      // into the target (Canvas3D's own targets aside)
      const bItems = [...signatures.values()].map((signature) => ({
        signature,
        item: createSignatureProgramItem(b.graphics, signature, Transparency, Globals)!,
      }));
      const bPending = b.graphics.resources.pending;
      const beforePrepare = bPending.trackedCount;
      for (const pass of Passes) {
        await b.graphics.resources.preparePipelines(
          b.renderer.collectSignatures(pass, bItems, b.target, { all: true }),
        );
      }
      expect(bPending.trackedCount).toBeGreaterThan(beforePrepare);
      const bScene = await addScene(b.plugin);
      // what Canvas3D compiles for its own scene, passes and first interaction settled first (its idle warm-up prepares
      // the interaction only once the frame is ready)
      await b.plugin.canvas3d!.prepare({ interaction: true });
      await bPending.whenReady();
      const before = bPending.trackedCount;
      for (const pass of Passes) {
        await b.graphics.resources.preparePipelines(b.renderer.collect(pass, bScene, b.target, { all: true }));
      }
      // pipeline labels end with their key, `<render state>|<target>|<draw mode>`
      const intoTarget = bPending
        .trackedSince(before)
        .filter((label) => label.split(' ').at(-1)!.split('|').slice(1, -1).join('|') === b.target.key);
      expect(intoTarget).toEqual([]);

      // control: without the signatures prepared, the same compiles something into the target
      const c = await createPlugin();
      try {
        const cPending = c.graphics.resources.pending;
        const cScene = await addScene(c.plugin);
        await cPending.whenReady();
        const cBefore = cPending.trackedCount;
        for (const pass of Passes) {
          await c.graphics.resources.preparePipelines(c.renderer.collect(pass, cScene, c.target, { all: true }));
        }
        const cInto = cPending
          .trackedSince(cBefore)
          .filter((label) => label.split(' ').at(-1)!.split('|').slice(1, -1).join('|') === c.target.key);
        expect(cInto.length).toBeGreaterThan(0);
      } finally {
        c.plugin.dispose();
      }
    } finally {
      a.plugin.dispose();
      b.plugin.dispose();
    }
  });

  it('an updated representation records its objects again, not the rest of the scene', async () => {
    const { plugin } = await createPlugin();
    try {
      const data = await plugin.builders.data.rawData({ data: Pdb, label: 'test' });
      const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
      const model = await plugin.builders.structure.createModel(trajectory);
      const structure = await plugin.builders.structure.createStructure(model);
      const { representation } = plugin.builders.structure;
      const cartoon = (await representation.addRepresentation(structure, { type: 'cartoon' })).data!.repr;
      const spacefill = (await representation.addRepresentation(structure, { type: 'spacefill' })).data!.repr;
      const canvas = plugin.canvas3d!;
      canvas.commit(true);

      // the types of the signatures recorded since `keys`
      const keysOf = () => new Map(canvas.getPrecompileList().objects.map((o) => [getSignatureKey(o), o.type]));
      const newTypes = (keys: Map<string, string>) =>
        new Set([...keysOf()].filter(([k]) => !keys.has(k)).map(([, type]) => type));
      const before = keysOf();

      // a signature value changed on the objects of both (tubes, spheres), an update of the cartoon only
      for (const repr of [cartoon, spacefill]) {
        for (const ro of repr.renderObjects)
          ValueCell.update(ro.values.uDoubleSided!, !ro.values.uDoubleSided!.ref.value);
      }
      canvas.update(cartoon);
      expect(newTypes(before)).toEqual(new Set(['tubes']));

      // the spheres' change is recorded with their own update
      canvas.update(spacefill);
      expect(newTypes(before)).toEqual(new Set(['tubes', 'spheres']));
    } finally {
      plugin.dispose();
    }
  });

  it('a recorded precompile list prepares what frames draw the objects with, before they exist', {
    tags: ['medium'],
  }, async () => {
    const a = await createPlugin();
    const b = await createPlugin();
    const c = await createPlugin();
    try {
      const canvasA = a.plugin.canvas3d!;
      canvasA.resetPrecompileList();
      await addRepresentations(a.plugin);
      const list = JSON.parse(JSON.stringify(canvasA.getPrecompileList()));
      expect(list.objects.length).toBeGreaterThan(3);

      // the context's own (empty scene) settled, then the list for the current transparency (wboit) and blended
      const canvasB = b.plugin.canvas3d!;
      const pending = b.graphics.resources.pending;
      await canvasB.prepare({ interaction: true });
      await pending.whenReady();
      const beforePrecompile = pending.trackedCount;
      await canvasB.precompile(list, [{}, { transparency: 'blended' }]);
      expect(pending.trackedCount).toBeGreaterThan(beforePrecompile);

      // the objects added (only to Canvas3D, not to a scene of the test): their frames and the first interaction compile
      // no render pipeline more (the GPU surface's compute kernels and readbacks are its own, prepared as it computes)
      const before = pending.trackedCount;
      await addRepresentations(b.plugin);
      await canvasB.prepare({ interaction: true });
      await pending.whenReady();
      expect(pending.trackedSince(before).filter(isRenderPipeline)).toEqual([]);

      // control: without the list, the same compiles
      const canvasC = c.plugin.canvas3d!;
      const cPending = c.graphics.resources.pending;
      await canvasC.prepare({ interaction: true });
      await cPending.whenReady();
      const cBefore = cPending.trackedCount;
      await addRepresentations(c.plugin);
      await canvasC.prepare({ interaction: true });
      await cPending.whenReady();
      expect(cPending.trackedSince(cBefore).filter(isRenderPipeline).length).toBeGreaterThan(0);
    } finally {
      a.plugin.dispose();
      b.plugin.dispose();
      c.plugin.dispose();
    }
  });

  it('a precompile list with effects on prepares their programs, made on first use: applied, nothing compiles', {
    tags: ['medium'],
  }, async () => {
    const a = await createPlugin();
    const b = await createPlugin();
    try {
      const canvas = a.plugin.canvas3d!;
      canvas.resetPrecompileList();
      await addRepresentations(a.plugin);
      const list = JSON.parse(JSON.stringify(canvas.getPrecompileList()));
      const pending = a.graphics.resources.pending;
      await canvas.prepare({ interaction: true });
      await pending.whenReady();

      // outlines (a compose producer), DOF and FXAA (effects): none drawn by the defaults, so not yet made
      const postprocessing = {
        ...canvas.props.postprocessing,
        outline: { name: 'on' as const, params: PD.getDefaultValues(OutlineParams) },
        dof: { name: 'on' as const, params: PD.getDefaultValues(DofParams) },
        antialiasing: { name: 'fxaa' as const, params: PD.getDefaultValues(FxaaParams) },
      };
      await canvas.precompile(list, [{ postprocessing }]);
      await pending.whenReady();
      const before = pending.trackedCount;
      canvas.setProps({ postprocessing });
      await canvas.prepare({ interaction: true });
      await pending.whenReady();
      expect(pending.trackedSince(before)).toEqual([]);

      // control: without the precompile, applying them compiles their pipelines
      const other = b.plugin.canvas3d!;
      const otherPending = b.graphics.resources.pending;
      await addRepresentations(b.plugin);
      await other.prepare({ interaction: true });
      await otherPending.whenReady();
      const otherBefore = otherPending.trackedCount;
      other.setProps({ postprocessing });
      await other.prepare({ interaction: true });
      await otherPending.whenReady();
      expect(otherPending.trackedSince(otherBefore).length).toBeGreaterThan(0);
    } finally {
      a.plugin.dispose();
      b.plugin.dispose();
    }
  });

  it('a precompile list plans the ghost of what clip objects remove, its scenes counts only', {
    tags: ['medium'],
  }, async () => {
    const a = await createPlugin();
    const b = await createPlugin();
    try {
      const canvasA = a.plugin.canvas3d!;
      canvasA.resetPrecompileList();
      await addRepresentations(a.plugin);
      const list = JSON.parse(JSON.stringify(canvasA.getPrecompileList()));

      // the planned scenes hold no renderables: the ghost may draw there (its depth variant, its composite planned)
      const clipGhost = { name: 'on' as const, params: PD.getDefaultValues(ClipGhostParams) };
      const canvasB = b.plugin.canvas3d!;
      await canvasB.precompile(list, [
        { clipGhost },
        { clipGhost, multiSample: { ...canvasB.props.multiSample, mode: 'temporal' } },
      ]);
      await b.graphics.resources.pending.whenReady();
    } finally {
      a.plugin.dispose();
      b.plugin.dispose();
    }
  });

  // frames after a props change wait for their own pipelines only; those of hovering (pick, marking) with the new
  // props are warmed up in idle time, so the first hover after it compiles nothing
  it('a props change warms up the hover pipelines of its frames', { tags: ['medium'] }, async () => {
    const switchOcclusion = (plugin: HeadlessPluginContext) => {
      const { postprocessing } = plugin.canvas3d!.props;
      const isOn = postprocessing.occlusion.name === 'on';
      const on = { name: 'on' as const, params: PD.getDefaultValues(SsaoParams) };
      const occlusion = isOn ? { name: 'off' as const, params: {} } : on;
      plugin.canvas3d!.setProps({ postprocessing: { ...postprocessing, enabled: true, occlusion } });
    };
    const light = (plugin: HeadlessPluginContext) => plugin.setLightMode('natural');
    for (const [warmUp, change, isCompiled] of [
      // marks are shaded as the occlusion has it
      [true, switchOcclusion, false],
      // control: without warming up, the hover compiles them
      [false, switchOcclusion, true],
      // nothing of a pick or a mark goes by the lights
      [false, light, false],
    ] as const) {
      const { plugin, graphics } = await createPlugin();
      try {
        const canvas = plugin.canvas3d!;
        await addRepresentations(plugin);
        const { pending } = graphics.resources;
        let time = now();
        const frame = () => {
          canvas.requestDraw();
          canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
        };
        /** frames until nothing is pending, after the idle warm-up (a timeout without `requestIdleCallback`) */
        const settle = async () => {
          for (let i = 0; i < 4; ++i) {
            frame();
            await new Promise((resolve) => setTimeout(resolve, 10));
            await pending.whenReady();
          }
        };
        await settle();
        canvas.setAttribs({ warmUp });
        change(plugin);
        await settle();
        const tracked = pending.trackedCount;
        canvas.mark({ loci: { kind: 'every-loci' } }, MarkerAction.Highlight);
        frame();
        await canvas.asyncIdentify(Vec2.create(16, 16))?.wait();
        const compiled = pending.trackedSince(tracked);
        if (isCompiled) expect(compiled.length).toBeGreaterThan(0);
        else expect(compiled).toEqual([]);
      } finally {
        plugin.dispose();
      }
    }
  });

  // `prepare` with renderer props: the passes planned with them, the objects' programs under the globals they give
  // (the colour space, the light count), so that setting them after compiles nothing
  it('prepares the frames of renderer props given, also a precompile list: setting them after compiles nothing', {
    tags: ['medium'],
  }, async () => {
    const cases: [string, (r: RendererProps) => Partial<RendererProps>][] = [
      ['the linear colour space', () => ({ colorSpace: 'linear' })],
      ['a second light', (r) => ({ light: [...r.light, { ...r.light[0], inclination: 30 }] })],
    ];
    for (const [name, change] of cases)
      for (const how of ['prepare', 'precompile'] as const) {
        const { plugin, graphics } = await createPlugin();
        try {
          const canvas = plugin.canvas3d!;
          await addRepresentations(plugin);
          const { pending } = graphics.resources;
          let time = now();
          const frame = () => {
            canvas.requestDraw();
            canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
          };
          // no idle warm-up: what is ready is what the prepare made ready
          canvas.setAttribs({ warmUp: false });
          for (let i = 0; i < 3; ++i) {
            frame();
            await pending.whenReady();
          }
          const renderer = { ...canvas.props.renderer, ...change(canvas.props.renderer) };
          if (how === 'prepare') await canvas.prepare({ props: { renderer } });
          else await canvas.precompile(canvas.getPrecompileList(), [{ renderer }]);
          const tracked = pending.trackedCount;
          canvas.setProps({ renderer });
          frame();
          await pending.whenReady();
          frame();
          const compiled = pending.trackedSince(tracked).filter((label) => label.startsWith('pipeline '));
          expect(compiled, `${name}, ${how}`).toEqual([]);
        } finally {
          plugin.dispose();
        }
      }
  });
});
