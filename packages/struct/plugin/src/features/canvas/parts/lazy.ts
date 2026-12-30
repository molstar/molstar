/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canvas's parts as lazy loaders (plugin › Canvas › Parts): each a declaration, its code a chunk of its own
// fetched when the look, the device or an image first needs it. A part's module is reached by `import()` alone.

import {
  AntialiasingParam,
  DofParam,
  SharpeningParam,
  ToneMappingParam,
} from '@molstar/graphics/canvas3d/effects/params';
import type { PassKind } from '@molstar/graphics/canvas3d/passes/pass-set';
import type { LookEffect } from '../look.js';
import type { CanvasPart, CanvasUse, ChainPlace, LazyCanvasPart } from '../part.js';

/** An effect's loader: needed while the post-processing is on (the device's) and `on` says so. */
const effect = (
  id: string,
  title: string,
  on: (use: CanvasUse) => boolean,
  load: () => Promise<CanvasPart>,
  chain?: ChainPlace,
): LazyCanvasPart => ({
  kind: 'effect',
  id,
  title,
  needed: (use) => postprocessing(use).enabled !== false && on(use),
  load,
  ...(chain ? { chain } : {}),
});

const pass = (
  id: PassKind,
  title: string,
  needed: (use: CanvasUse) => boolean,
  load: () => Promise<CanvasPart>,
): LazyCanvasPart => ({ kind: 'pass', id, title, needed, load });

const postprocessing = (use: CanvasUse) =>
  use.device.postprocessing as { enabled?: boolean; antialiasing?: { name: string } };
const on = (e: LookEffect | undefined) => !!e?.on;

export const LazyOcclusion = /* @__PURE__ */ effect(
  'occlusion',
  'Occlusion',
  (u) => on(u.look.occlusion),
  async () => (await import('./occlusion.js')).OcclusionPart,
);
export const LazyOutline = /* @__PURE__ */ effect(
  'outline',
  'Outline',
  (u) => on(u.look.outline),
  async () => (await import('./outline.js')).OutlinePart,
);
export const LazyShadow = /* @__PURE__ */ effect(
  'shadow',
  'Shadow',
  (u) => on(u.look.shadow),
  async () => (await import('./shadow.js')).ShadowPart,
);
/** On by default (its emissive mode, which draws nothing without something emissive): it loads with the first view. */
export const LazyBloom = /* @__PURE__ */ effect(
  'bloom',
  'Bloom',
  (u) => on(u.look.bloom),
  async () => (await import('./bloom.js')).BloomPart,
);
export const LazyGlowLight = /* @__PURE__ */ effect(
  'glowLight',
  'Glow light',
  (u) => on(u.look.glowLight),
  async () => (await import('./glow-light.js')).GlowLightPart,
);
export const LazyDepthOfField = /* @__PURE__ */ effect(
  'dof',
  'Depth of field',
  (u) => on(u.look.depthOfField),
  async () => (await import('./depth-of-field.js')).DepthOfFieldPart,
  { param: DofParam, stage: 'optics', order: 0, classes: ['focus'] },
);
export const LazyToneMapping = /* @__PURE__ */ effect(
  'toneMapping',
  'Tone mapping',
  (u) => on(u.look.toneMapping),
  async () => (await import('./tone-mapping.js')).ToneMappingPart,
  { param: ToneMappingParam, stage: 'color', order: -20, classes: ['tone'], before: ['tint', 'grade'] },
);
/** On by default: it loads with the first view. */
export const LazyAntialiasing = /* @__PURE__ */ effect(
  'antialiasing',
  'Antialiasing',
  (u) => (postprocessing(u).antialiasing?.name ?? 'off') !== 'off',
  async () => (await import('./antialiasing.js')).AntialiasingPart,
  { param: AntialiasingParam, stage: 'antialias', order: 0, classes: ['antialias'] },
);
export const LazySharpening = /* @__PURE__ */ effect(
  'sharpening',
  'Sharpening',
  (u) => u.device.sharpening.name === 'on',
  async () => (await import('./sharpening.js')).SharpeningPart,
  { param: SharpeningParam, stage: 'final', order: 0, classes: ['sharpen'] },
);
/** On by default (the device's transparency): it loads with the first view. */
export const LazyWboit = /* @__PURE__ */ pass(
  'wboit',
  'Weighted blended transparency',
  (u) => u.device.transparency === 'wboit',
  async () => (await import('./wboit.js')).WboitPart,
);
export const LazyDpoit = /* @__PURE__ */ pass(
  'dpoit',
  'Depth-peeled transparency',
  (u) => u.device.transparency === 'dpoit',
  async () => (await import('./dpoit.js')).DpoitPart,
);
/** On by default (volumes at half the resolution): it loads with the first view. */
export const LazyVolume = /* @__PURE__ */ pass(
  'volume',
  'Volumes at a lower resolution',
  (u) => (u.device.volumeResolutionScale as number) < 1,
  async () => (await import('./volume.js')).VolumePart,
);
export const LazyClipGhost = /* @__PURE__ */ pass(
  'clipGhost',
  'Clip ghost',
  (u) => on(u.look.clipping.ghost),
  async () => (await import('./clip-ghost.js')).ClipGhostPart,
);
/** It loads with the first view: neither the look nor the device says that the scene has splats that add light. */
export const LazySplatLight = /* @__PURE__ */ pass(
  'splatLight',
  'Splats that add light',
  () => true,
  async () => (await import('./splat-light.js')).SplatLightPart,
);
export const LazyIllumination = /* @__PURE__ */ pass(
  'illumination',
  'Illumination',
  (u) => on(u.look.illumination),
  async () => (await import('./illumination.js')).IlluminationPart,
);
/** On by default (temporal), and for every image: it loads with the first view. */
export const LazyMultiSample = /* @__PURE__ */ pass(
  'multiSample',
  'Multi-sampling',
  (u) => !!u.image || (u.device.multiSample as { mode?: string }).mode !== 'off',
  async () => (await import('./multi-sample.js')).MultiSamplePart,
);

/** Every part's loader, `AllCanvasParts`' order. */
export const AllLazyCanvasParts: readonly LazyCanvasPart[] = [
  LazyOcclusion,
  LazyOutline,
  LazyShadow,
  LazyBloom,
  LazyGlowLight,
  LazyDepthOfField,
  LazyToneMapping,
  LazyAntialiasing,
  LazySharpening,
  LazyWboit,
  LazyDpoit,
  LazyVolume,
  LazyClipGhost,
  LazySplatLight,
  LazyIllumination,
  LazyMultiSample,
];
