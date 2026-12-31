/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Every canvas part (plugin › Canvas › Parts), all of their code. A composition of some imports each from its own module:
// a part's shaders register as its module is read, so one module for all would carry them all.

import { AntialiasingPart } from './antialiasing.js';
import { BloomPart } from './bloom.js';
import { ClipGhostPart } from './clip-ghost.js';
import { DepthOfFieldPart } from './depth-of-field.js';
import { DpoitPart } from './dpoit.js';
import { GlowLightPart } from './glow-light.js';
import { IlluminationPart } from './illumination.js';
import { MultiSamplePart } from './multi-sample.js';
import { OcclusionPart } from './occlusion.js';
import { OutlinePart } from './outline.js';
import { ShadowPart } from './shadow.js';
import { SharpeningPart } from './sharpening.js';
import { SplatLightPart } from './splat-light.js';
import { ToneMappingPart } from './tone-mapping.js';
import { VolumePart } from './volume.js';
import { WboitPart } from './wboit.js';
import type { CanvasPart } from '../part.js';

/** Every part, the engine's order. */
export const AllCanvasParts: readonly CanvasPart[] = [
  OcclusionPart,
  OutlinePart,
  ShadowPart,
  BloomPart,
  GlowLightPart,
  DepthOfFieldPart,
  ToneMappingPart,
  AntialiasingPart,
  SharpeningPart,
  WboitPart,
  DpoitPart,
  VolumePart,
  ClipGhostPart,
  SplatLightPart,
  IlluminationPart,
  MultiSamplePart,
];
