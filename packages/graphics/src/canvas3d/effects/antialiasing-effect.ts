/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The antialiasing effect of the modes listed, without the modes' code: a bundle lists the modes it draws (`FxaaMode`,
// `SmaaMode`), the others left out with their programs

import type { RenderPassTarget } from '@molstar/graphics/gl/context';
import type { ShaderCode } from '@molstar/graphics/gl/shader-code';
import type { Texture } from '@molstar/graphics/gl/texture';
import type { Viewport } from '../camera/util.js';
import type { EffectBuilder, EffectContext, ScreenEffect } from './effect.js';
import { AntialiasingParam, type AntialiasingProps } from './params.js';

export { AntialiasingParam, type AntialiasingProps };

/** A mode's name in the effect's value */
export type AntialiasingModeName = Exclude<AntialiasingProps['name'], 'off'>;

/** The params of mode `N` */
export type AntialiasingModeParams<N extends AntialiasingModeName> = Extract<AntialiasingProps, { name: N }>['params'];

/** A pass of a mode, made when first drawn */
export interface AntialiasingModePass<P> {
  update(input: Texture, params: P): void;
  render(b: EffectBuilder, viewport: Viewport, target: RenderPassTarget): void;
  setSize(width: number, height: number): void;
  getByteCount(): number;
  dispose(): void;
}

/** A mode of the antialiasing effect: FXAA or SMAA */
export interface AntialiasingMode<N extends AntialiasingModeName = AntialiasingModeName> {
  readonly name: N;
  readonly programs: readonly ShaderCode[];
  /** its params where the value names a mode not listed (drawn by this one instead) */
  readonly defaults: AntialiasingModeParams<N>;
  /** how far it reads past a pixel with `params`, in pixels (`ScreenEffect.reach`) */
  reach(params: AntialiasingModeParams<N>): number;
  create(ctx: EffectContext): AntialiasingModePass<AntialiasingModeParams<N>>;
}

/** Any of the modes */
export type AnyAntialiasingMode = { [N in AntialiasingModeName]: AntialiasingMode<N> }[AntialiasingModeName];

/**
 * The antialiasing effect drawing `modes` (in the `antialias` stage, per sample: smoothed before the samples average,
 * without it the average has feathery edges). A value naming a mode not listed draws the first listed one with its
 * defaults (an FXAA-only bundle antialiases the default value, SMAA), 'off' nothing
 */
export function createAntialiasingEffect(modes: readonly AnyAntialiasingMode[]): ScreenEffect<AntialiasingProps> {
  const modeOf = (props: AntialiasingProps) =>
    props.name === 'off' ? undefined : (modes.find((m) => m.name === props.name) ?? modes[0]);
  const programs = modes.flatMap((m) => m.programs);
  return {
    id: 'antialiasing',
    param: AntialiasingParam,
    stage: 'antialias',
    classes: ['antialias'],
    order: 0,
    reads: [],
    programs,
    programsFor: (props) => modeOf(props)?.programs ?? [],
    isEnabled: (props) => modeOf(props) !== undefined,
    reach: (props) => {
      const mode = modeOf(props) as AntialiasingMode<any> | undefined;
      return mode ? mode.reach(mode.name === props.name ? (props as any).params : mode.defaults) : 0;
    },
    create(ctx) {
      // each made when first drawn: the others' programs not linked
      const passes = new Map<AnyAntialiasingMode, AntialiasingModePass<any>>();
      const passOf = (mode: AnyAntialiasingMode) => {
        let pass = passes.get(mode);
        if (!pass) {
          pass = mode.create(ctx);
          pass.setSize(ctx.width, ctx.height);
          passes.set(mode, pass);
        }
        return pass;
      };
      return {
        plan(b, io, props) {
          const mode = modeOf(props);
          if (!mode) return;
          const pass = passOf(mode);
          pass.update(io.input, mode.name === props.name ? props.params : mode.defaults);
          pass.render(b, io.viewport, io.output);
        },
        setSize(width, height) {
          for (const pass of passes.values()) pass.setSize(width, height);
        },
        getByteCount() {
          let count = 0;
          for (const pass of passes.values()) count += pass.getByteCount();
          return count;
        },
        dispose() {
          for (const pass of passes.values()) pass.dispose();
          passes.clear();
        },
      };
    },
  };
}
