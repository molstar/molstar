/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { ColorSpace } from '@molstar/graphics/gl/renderer';
import type { ShaderCode } from '@molstar/graphics/gl/shader-code';
import { type CanvasEffect, EffectOff, isScreenEffect } from '../effects/effect-list.js';
import { SkyboxShaderCode } from './background.js';
import { getHdrColorType } from './hdr.js';
import { DimShaderCode, type MarkingProps, OverlayShaderCode } from './marking.js';
import type { MultiSampleProps } from './multi-sample.js';
import type { PassRegistry } from './pass-set.js';
import type { PostprocessingProps } from './postprocessing.js';

export type SupportedProps = {
  marking: MarkingProps;
  multiSample: MultiSampleProps;
  postprocessing: PostprocessingProps;
};

function supports(ctx: GraphicsContext, shaderCodes: readonly ShaderCode[]) {
  return shaderCodes.every((c) => ctx.isProgramSupported(c));
}

/**
 * Turns off the features of `props` whose programs `ctx` doesn't implement, replacing the changed sub-objects: of the
 * post-processing, the effects of `effects` (a view's, `EffectList`) by their programs (`programsFor`, else
 * `programs`); of the optional passes, those of `passes` (the context's: an absent one is not drawn, not checked).
 * Returns the names of the turned off features (an effect's: its id)
 */
export function limitToSupported(
  ctx: GraphicsContext,
  props: SupportedProps,
  effects: Iterable<CanvasEffect> = [],
  passes?: PassRegistry,
): string[] {
  const off: string[] = [];

  if (props.marking.enabled && !supports(ctx, [OverlayShaderCode, DimShaderCode])) {
    props.marking = { ...props.marking, enabled: false };
    off.push('marking');
  }
  const MultiSample = passes?.get('multiSample');
  if (props.multiSample.mode !== 'off' && MultiSample && !supports(ctx, MultiSample.programs)) {
    props.multiSample = { ...props.multiSample, mode: 'off' };
    off.push('multi-sampling');
  }

  const pp = props.postprocessing as PostprocessingProps & Record<string, any>;
  let ppOff: Record<string, any> | undefined;
  for (const effect of effects) {
    const value = pp[effect.id];
    if (value === undefined || value.name === 'off') continue;
    const programs = (isScreenEffect(effect) && effect.programsFor?.(value)) || effect.programs;
    if (supports(ctx, programs)) continue;
    (ppOff ??= {})[effect.id] = EffectOff;
    off.push(effect.id);
  }
  if (pp.background.variant.name !== 'off' && !supports(ctx, [SkyboxShaderCode])) {
    (ppOff ??= {}).background = { ...pp.background, variant: EffectOff };
    off.push('background');
  }
  if (ppOff) props.postprocessing = { ...pp, ...ppOff };

  return off;
}

/**
 * Why `ctx` can't draw each feature it can't, whatever the props (for a UI showing them disabled): the effects of
 * `effects` by their programs (one drawing its values with programs of its own, `programsFor`, where none of them is
 * supported: antialiasing where neither FXAA nor SMAA is), and the optional passes of `passes` (`illumination`,
 * `multiSample`; an absent one is not drawn, not reported). By feature: an effect's id, a pass's kind
 */
export function getUnsupportedReasons(
  ctx: GraphicsContext,
  effects: Iterable<CanvasEffect> = [],
  passes?: PassRegistry,
): Record<string, string> {
  const reasons: Record<string, string> = {};
  const backend = ctx.capabilities.backend;
  const notDrawn = `not supported by the graphics backend (${backend})`;
  for (const effect of effects) {
    if (supports(ctx, effect.programs)) continue;
    // a mode of its own supported (antialiasing's FXAA without SMAA): drawn in that mode
    const partly =
      isScreenEffect(effect) && !!effect.programsFor && effect.programs.some((c) => ctx.isProgramSupported(c));
    if (!partly) reasons[effect.id] = notDrawn;
  }
  const MultiSample = passes?.get('multiSample');
  if (MultiSample && !supports(ctx, MultiSample.programs)) reasons.multiSample = notDrawn;
  const reason = passes?.get('illumination')?.getUnsupportedReason(ctx);
  if (reason) reasons.illumination = `not supported by this device (${reason})`;
  return reasons;
}

/** `limitToSupported` with a console note on the features turned off for the first time */
export function createSupportedPropsLimiter(ctx: GraphicsContext) {
  const noted = new Set<string>();
  return (props: SupportedProps, effects?: Iterable<CanvasEffect>, passes?: PassRegistry) => {
    const off = limitToSupported(ctx, props, effects, passes).filter((f) => !noted.has(f));
    if (off.length === 0) return;
    for (const f of off) noted.add(f);
    console.info(`Not supported by the graphics backend, turned off: ${off.join(', ')}`);
  };
}

/**
 * Linear colour needs half-float colour targets (8-bit linear bands in the darks): display where the context has none it
 * filters, said once
 */
export function createColorSpaceLimiter(ctx: GraphicsContext) {
  let isNoted = false;
  return <R extends { colorSpace?: ColorSpace }>(props: R): R => {
    if (props.colorSpace !== 'linear' || getHdrColorType(ctx) !== 'uint8') return props;
    if (!isNoted) console.info('Not supported by the graphics backend, turned off: linear colour space');
    isNoted = true;
    return { ...props, colorSpace: 'display' };
  };
}
