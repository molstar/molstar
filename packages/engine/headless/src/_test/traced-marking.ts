/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { expect, vi } from 'vitest';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { SsaoParams } from '@molstar/graphics/canvas3d/passes/ssao';
import { MarkingPass } from '@molstar/graphics/canvas3d/passes/marking';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { addMoreAtoms, type Atom, comeCloser, createTicks, getTracingPass, showAtoms } from './traced-light.js';

// What marking takes for the depth of a traced scene, held against its own depth pass, by each backend's tests
// (`webgl-illumination`, `webgpu-illumination`).

/** Unmarked: one in front of the half of the highlighted atom, one in front of all of the selected, one behind */
const Unmarked: readonly Atom[] = [
  { position: [1.5, 0, 4], color: Color(0x804020) },
  { position: [-3.5, 0, 4], color: Color(0x408020) },
  { position: [0, 1.5, -4], color: Color(0x204080) },
];
const Highlighted: Atom = { position: [0, 0, 0], color: Color(0x808080) };
const Selected: Atom = { position: [-3.8, 0, 0], color: Color(0xa0a0a0) };

export interface MarkedView {
  /** marked once the image is traced (a hover at rest), else before */
  readonly atRest?: boolean;
  /** multi-sampled, by 2 to its power samples */
  readonly sampleLevel?: number;
  /** the opacity of the unmarked atoms */
  readonly alpha?: number;
  /** what is not marked dimmed */
  readonly dim?: boolean;
  /** the pointer helper on, which draws into the scene's depth */
  readonly pointer?: boolean;
}

export interface MarkedLayers {
  /** marking's layer as drawn, and with its depth pass in any case: premultiplied, 4 channels a pixel, 1 at most */
  readonly layer: readonly number[];
  readonly passed: readonly number[];
  /** as drawn without illumination */
  readonly untraced: readonly number[];
  /** whether the scene was drawn again for marking's depth */
  readonly isDrawnAgain: boolean;
}

/** Marking over atoms traced on `plugin`'s canvas; undefined where the backend cannot trace */
export async function traceMarked(
  plugin: HeadlessPluginContext,
  { atRest, sampleLevel, alpha = 1, dim, pointer }: MarkedView,
): Promise<MarkedLayers | undefined> {
  const iterations = 2 ** (sampleLevel ?? 1);
  const quality = { rendersPerFrame: [1, 1] as [number, number], targetFps: 0, maxIterations: sampleLevel ?? 1 };
  await showAtoms(plugin, Unmarked, quality, { typeParams: { alpha } });
  if (!getTracingPass(plugin)) return;
  await addMoreAtoms(plugin, [Highlighted], {});
  await addMoreAtoms(plugin, [Selected], {});
  const canvas = plugin.canvas3d!;
  const { props } = canvas;
  canvas.setProps({
    // (the camera's move below no interaction that holds the iterations back)
    userInteractionReleaseMs: 0,
    cameraFog: { name: 'off', params: {} },
    multiSample: { ...props.multiSample, mode: sampleLevel ? 'on' : 'off', sampleLevel: sampleLevel ?? 0 },
    renderer: { ...props.renderer, dimStrength: dim ? 0.8 : 0 },
    pointer: { ...props.pointer, enabled: pointer ? 'on' : 'off' },
    // (the occlusion of a transparent layer: its depth drawn)
    postprocessing: {
      ...props.postprocessing,
      occlusion: { name: 'on', params: { ...PD.getDefaultValues(SsaoParams), transparentThreshold: 1 } },
    },
  });
  canvas.commit(true);
  canvas.requestCameraReset({ durationMs: 0 });
  comeCloser(plugin, 0.7);
  const { frame, warmUp } = createTicks(plugin);

  const objects = canvas.getRenderObjects().filter((o) => o.state.visible && o.type === 'spheres');
  const [highlighted, selected] = objects
    .slice(-2)
    .map(({ id }) => canvas.getLoci({ objectId: id, instanceId: 0, groupId: 0 }));
  const mark = (on: boolean) => {
    canvas.mark(highlighted, on ? MarkerAction.Highlight : MarkerAction.RemoveHighlight);
    canvas.mark(selected, on ? MarkerAction.Select : MarkerAction.Deselect);
  };

  const { marking } = plugin.renderer.canvas3dContext!.passes.draw;
  const { layerTarget } = marking as unknown as { layerTarget: RenderTarget };
  // (private: which of the two marking takes)
  const sceneDepth = vi.spyOn(MarkingPass.prototype as unknown as { getSceneDepth(): unknown }, 'getSceneDepth');
  const draw = async () => {
    // (what marking draws with compiled, or its first layer lacks it)
    mark(true);
    await warmUp();
    // (the calls of the frames below alone, not of what was prepared)
    sceneDepth.mockClear();
    mark(!atRest);
    await frame(true);
    for (let i = 1; i < iterations; ++i) await frame();
    if (atRest) {
      mark(true);
      // (the samples of its layer one after another)
      for (let i = 0; i < iterations + 1; ++i) await frame();
    }
    const { array } = await canvas.graphics.readTextureData(layerTarget.texture);
    return Array.from(array, array instanceof Uint8Array ? (v) => v / 255 : undefined);
  };

  try {
    const layer = await draw();
    expect(sceneDepth).toHaveBeenCalled();
    const isDrawnAgain = sceneDepth.mock.results.some((r) => r.value === null);
    canvas.setProps({ illumination: { ...canvas.props.illumination, enabled: false } });
    const untraced = await draw();
    canvas.setProps({ illumination: { ...canvas.props.illumination, enabled: true } });
    sceneDepth.mockReturnValue(null);
    return { layer, passed: await draw(), untraced, isDrawnAgain };
  } finally {
    sceneDepth.mockRestore();
    const { userInteractionReleaseMs, multiSample, renderer, pointer, postprocessing } = props;
    canvas.setProps({ userInteractionReleaseMs, multiSample, renderer, pointer, postprocessing });
  }
}

/** The side of the image of `traceMarkedImage`, in pixels */
const ImageSize = 240;

/**
 * An image of the marked atoms, of 4 samples with twice as many iterations (each sample's input drawn once for two), as
 * drawn and with marking's depth pass in any case; undefined where the backend cannot trace
 */
export async function traceMarkedImage(plugin: HeadlessPluginContext) {
  await showAtoms(plugin, Unmarked, { rendersPerFrame: [1, 1], targetFps: 0 }, {});
  if (!getTracingPass(plugin)) return;
  await addMoreAtoms(plugin, [Highlighted], {});
  await addMoreAtoms(plugin, [Selected], {});
  const canvas = plugin.canvas3d!;
  canvas.commit(true);
  canvas.requestCameraReset({ durationMs: 0 });
  comeCloser(plugin, 0.7);
  await createTicks(plugin).warmUp();
  const objects = canvas.getRenderObjects().filter((o) => o.state.visible && o.type === 'spheres');
  const [highlighted, selected] = objects
    .slice(-2)
    .map(({ id }) => canvas.getLoci({ objectId: id, instanceId: 0, groupId: 0 }));

  const { imagePass } = plugin.renderer;
  const { multiSample, illumination } = imagePass.props;
  imagePass.setProps({
    multiSample: { ...multiSample, mode: 'on', sampleLevel: 2 },
    illumination: { ...canvas.props.illumination, maxIterations: 3 },
  });
  const draw = async () =>
    Array.from((await imagePass.getPixels(SyncRuntimeContext, ImageSize, ImageSize)).data, (v) => v / 255);
  // (private: null has the scene drawn again)
  const sceneDepth = vi.spyOn(MarkingPass.prototype as unknown as { getSceneDepth(): unknown }, 'getSceneDepth');
  try {
    const unmarked = await draw();
    canvas.mark(highlighted, MarkerAction.Highlight);
    canvas.mark(selected, MarkerAction.Select);
    // (what marking draws with compiled)
    await draw();
    const read = await draw();
    sceneDepth.mockReturnValue(null);
    return { unmarked, read, passed: await draw() };
  } finally {
    sceneDepth.mockRestore();
    imagePass.setProps({ multiSample, illumination });
  }
}

const Channels = [0, 1, 2, 3];

/** The pixels of `layer` that differ from those of `other` by more than 8 of 255 levels in one of `channels` */
function countDiffering(layer: readonly number[], other: readonly number[], channels = Channels) {
  let count = 0;
  for (let i = 0; i < layer.length; i += 4) {
    if (channels.some((k) => Math.abs(layer[i + k] - other[i + k]) > 8 / 255)) count += 1;
  }
  return count;
}

/** Views whose marking reads the depth of what was traced: the marks as with the scene drawn again for it */
export const ReadViews: readonly (readonly [name: string, view: MarkedView, pixels: number])[] = [
  ['marked before', {}, 0],
  ['marked at rest', { atRest: true }, 0],
  // each sample by the depth of its own input: 16 where its jitter is left out
  ['multi-sampled', { sampleLevel: 2 }, 0],
  // all of them by the last one's, the edges of what is in front up to a pixel off: 16 on both backends (a limit to how
  // far off: with the jitter left out it is no worse, the view above shows that)
  ['multi-sampled, marked at rest', { sampleLevel: 2, atRest: true }, 24],
  ['behind transparent atoms', { alpha: 0.8 }, 0],
  ['the others dimmed', { dim: true }, 0],
  ['the others dimmed and transparent', { dim: true, alpha: 0.8 }, 0],
];

export function expectReadDepth({ layer, passed, isDrawnAgain }: MarkedLayers, pixels: number) {
  expect(isDrawnAgain).toBe(false);
  const none = layer.map(() => 0);
  expect(countDiffering(passed, none)).toBeGreaterThan(100);
  expect(countDiffering(layer, passed)).toBeLessThanOrEqual(pixels);
}

/** Unmarked atoms more transparent than `MarkingParams.transparentThreshold`: marks behind them are not hidden */
export const SeenThrough: MarkedView = { alpha: 0.5 };

/** How much marking covers, as without illumination (its color takes the shading of the image) */
export function expectSeenThrough({ layer, passed, untraced }: MarkedLayers) {
  expect(countDiffering(layer, untraced, [3])).toBe(0);
  // the marking depth pass takes all that is transparent for solid
  expect(countDiffering(layer, passed, [3])).toBeGreaterThan(100);
}

/** An image's marks are hidden to the pixel by the depth read, however many iterations its samples have */
export function expectImageMarked({ unmarked, read, passed }: { [k in 'unmarked' | 'read' | 'passed']: number[] }) {
  // (661 pixels; 15 of them off on both backends where a sample an iteration is taken, whatever its input's jitter)
  expect(countDiffering(unmarked, passed)).toBeGreaterThan(400);
  expect(countDiffering(read, passed)).toBe(0);
}
