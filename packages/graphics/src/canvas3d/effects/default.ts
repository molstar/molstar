/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { AntialiasingEffect } from './antialiasing.js';
import { BloomProducer } from './bloom.js';
import type { ComposeProducer } from './compose.js';
import { GlowLightProducer } from './glow-light.js';
import { OcclusionProducer } from './occlusion.js';
import { OutlineProducer } from './outline.js';
import { ShadowProducer } from './shadow.js';
import { DofEffect } from './dof.js';
import type { ScreenEffect } from './effect.js';
import type { CanvasEffect } from './effect-list.js';
import { SharpeningEffect } from './sharpening.js';
import { ToneMappingEffect } from './tone-mapping.js';

/** The built-in effects of the output chain, in stage order (`EffectList.screen`) */
export const DefaultEffects: readonly ScreenEffect[] = [
  DofEffect,
  ToneMappingEffect,
  AntialiasingEffect,
  SharpeningEffect,
];

/** The built-in producers of the compose program (internal) */
export const DefaultComposeProducers: readonly ComposeProducer[] = [
  OcclusionProducer,
  OutlineProducer,
  ShadowProducer,
  BloomProducer,
  GlowLightProducer,
];

/** What a canvas draws by default (`Canvas3D.effects`): the built-in compose producers and effects */
export const DefaultCanvasEffects: readonly CanvasEffect[] = [...DefaultComposeProducers, ...DefaultEffects];
