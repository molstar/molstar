/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Quick styles and wiggle (plugin › Presets › Styles): v5's quick styles (Default, Illustrative) and Stylized, each
// the look's lighting and the canvas's effects set in one step (`structure.apply-style`); v5's wiggle (Dynamics,
// Uncertainty, Clear: `representation.wiggle`), the look's animation and wiggle layers over B-factor bands, one step;
// every theme the engine has listed in the catalog (`look.load-themes`, v5's list). The default spec's.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import { Changed, optional, Unchanged } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { StructFeatureContext } from '../../spec.js';
import type { TargetInput } from '../component/target.js';
import { type CanvasLook, type CanvasLookPatch, engineLook } from '../canvas/look.js';
import { structuresFor } from './apply.js';
import { ensureLookNames } from './index.js';
import type { LookValues } from './look-defaults.js';
import type { PaintedLook } from './thumbnails.js';

export type QuickStyleId = 'default' | 'illustrative' | 'stylized';
export type WiggleMode = 'dynamics' | 'uncertainty' | 'clear';

declare module '../../commands/table.js' {
  interface StructCommandTable {
    /** A quick style: the look's lighting and the canvas's outline, occlusion and shadow, one undo step. */
    'structure.apply-style': Cmd<{ style: QuickStyleId }>;
    /** v5's wiggle: Dynamics, Uncertainty (B-factor bands as wiggle layers), Clear; one undo step. */
    'representation.wiggle': Cmd<{ target?: TargetInput; mode: WiggleMode; scale?: number }>;
    /** Every color theme the engine has, registered and listed in the catalog (v5's list). */
    'look.load-themes': Cmd<Record<never, never>, { themes: number }>;
  }
}

export interface QuickStyle {
  readonly id: QuickStyleId;
  readonly title: string;
  readonly description: string;
  readonly ignoreLight: boolean;
  /** The canvas's effects, from the look now (an effect already on keeps its params, v5's). */
  canvas(now: CanvasLook): CanvasLookPatch;
  readonly painted: PaintedLook;
}

/** v5's illustrative outline and occlusion, when not on already. */
const Outline = { scale: 1, color: 0x000000, threshold: 0.33, includeTransparent: true };
const Occlusion = {
  multiScale: { name: 'off', params: {} },
  radius: 5,
  bias: 0.8,
  blurKernelSize: 15,
  blurDepthBias: 0.5,
  samples: 32,
  resolutionScale: 1,
  color: 0x000000,
  transparentThreshold: 0.4,
};
const on = (now: CanvasLook['outline'], params: object) => ({
  on: true,
  params: now.on ? (now.params ?? {}) : params,
});

const painted = (outline: boolean, flat: boolean): PaintedLook => ({
  parts: [
    { part: 'polymer', type: 'cartoon' },
    { part: 'ligand', type: 'ball-and-stick', color: 'element-symbol' },
  ],
  outline,
  flat,
});

export const QuickStyles: readonly QuickStyle[] = [
  {
    id: 'default',
    title: 'Default',
    description: 'Lit, no outline: the engine’s occlusion, shadow and outline (v5’s Default).',
    ignoreLight: false,
    canvas: () => {
      const e = engineLook();
      return { occlusion: e.occlusion, shadow: e.shadow, outline: e.outline };
    },
    painted: painted(false, false),
  },
  {
    id: 'illustrative',
    title: 'Illustrative',
    description: 'Flat colors with outlines and occlusion, light ignored (v5’s Illustrative).',
    ignoreLight: true,
    canvas: (now) => ({
      outline: on(now.outline, Outline),
      occlusion: on(now.occlusion, Occlusion),
      shadow: { on: false },
    }),
    painted: painted(true, true),
  },
  {
    id: 'stylized',
    title: 'Stylized',
    description: 'Lit, with outlines and occlusion.',
    ignoreLight: false,
    canvas: (now) => ({
      outline: on(now.outline, Outline),
      occlusion: on(now.occlusion, Occlusion),
      shadow: { on: false },
    }),
    painted: painted(true, false),
  },
];

/** Wiggle bands over the B-factor range (v5 used 256 buckets of elements; layers are queries, so a few bands). */
const WiggleBands = 8;

/** The B-factor range of the structures' atoms; none when every value is the same (no uncertainty to show). */
function bRange(structures: readonly Structure[]): { min: number; max: number } | undefined {
  let min = Infinity;
  let max = -Infinity;
  for (const s of structures) {
    for (const unit of s.units) {
      const B = unit.model.atomicConformation.B_iso_or_equiv;
      for (let i = 0, n = unit.elements.length; i < n; i++) {
        const v = B.value(unit.elements[i]);
        if (v < min) min = v;
        if (v > max) max = v;
      }
    }
  }
  return Number.isFinite(min) && max > min ? { min, max } : undefined;
}

/** A band's query: the atoms whose B-factor is in [lo, hi) (the last band's hi included). */
const bandQuery = (lo: number, hi: number, last: boolean) =>
  `(sel.atom.atoms :atom-test (and (>= (atom.B_iso_or_equiv) ${lo}) (${last ? '<=' : '<'} (atom.B_iso_or_equiv) ${hi})))`;

export function styleCommands(ctx: StructFeatureContext): StructCommand[] {
  const look = () => ctx.models.canvas.look().value;

  const applyStyle: StructCommand<{ style: QuickStyleId }> = {
    id: 'structure.apply-style',
    group: 'styles',
    title: 'Apply style',
    category: 'Look',
    effect: 'commit',
    params: () => ({
      style: PD.Select<QuickStyleId>(
        'default',
        QuickStyles.map((s) => [s.id, s.title]),
      ),
    }),
    async run(args, _c, signal, options) {
      const style = QuickStyles.find((s) => s.id === args.style);
      if (!style) throw new Error(`No style '${args.style}'`);
      const now = look();
      const patch = style.canvas(now);
      const values = lookNow(await ctx.commands.run('look.get', {}));
      const effects = now as unknown as Record<string, { on: boolean }>;
      const sameCanvas = Object.entries(patch).every(([k, v]) => effects[k].on === (v as { on: boolean }).on);
      if (values?.ignoreLight === style.ignoreLight && sameCanvas)
        return Unchanged(`The style is ${style.title} already`);
      const label = `Style: ${style.title}`;
      const r = await ctx.commands.group(
        label,
        async (scope) => {
          for (const run of [
            () => scope.run('look.set', { values: { ignoreLight: style.ignoreLight } }),
            () => scope.run('canvas.set', { look: patch }),
          ]) {
            const out = await run();
            failed(out);
          }
        },
        undefined,
        { signal: options.signal ?? signal },
      );
      failed(r);
      return { ...Changed(label), label };
    },
  };

  const wiggle: StructCommand<{ target?: TargetInput; mode: WiggleMode; scale?: number }> = {
    id: 'representation.wiggle',
    group: 'styles',
    needs: ['loaded-structure'],
    title: 'Wiggle',
    category: 'Representation',
    effect: 'commit',
    params: () => ({
      target: optional(PD.Value<TargetInput>('')),
      mode: PD.Select<WiggleMode>('dynamics', [
        ['dynamics', 'Dynamics'],
        ['uncertainty', 'Uncertainty'],
        ['clear', 'Clear'],
      ]),
      scale: optional(PD.Numeric(1, { min: 0, max: 1, step: 0.01 })),
    }),
    async run(args, _c, signal, options) {
      const structures: readonly Ref[] = structuresFor(ctx, args.target);
      const animation = lookNow(await ctx.commands.run('look.get', {})).animation;
      const next =
        args.mode === 'dynamics'
          ? { ...animation, wiggleSpeed: 7, wiggleAmplitude: 1, wiggleFrequency: 0.2 }
          : { ...animation, wiggleAmplitude: 0, tumbleAmplitude: 0 };
      const range =
        args.mode === 'uncertainty'
          ? bRange(structures.map((s) => ctx.models.scene.structureData(s)!).filter((s) => !!s))
          : undefined;
      const label = { dynamics: 'Wiggle: Dynamics', uncertainty: 'Wiggle: Uncertainty', clear: 'Wiggle cleared' }[
        args.mode
      ];
      const r = await ctx.commands.group(
        label,
        async (scope) => {
          const check = failed;
          check(await scope.run('look.set', { values: { animation: next } }));
          for (const s of structures)
            for (const l of ctx.models.looks.layers(s).value)
              if (l.kind === 'wiggle') check(await scope.run('representation.remove-layer', { ref: l.ref }));
          if (!range) return;
          const scale = args.scale ?? 1;
          const step = (range.max - range.min) / WiggleBands;
          for (let i = 0; i < WiggleBands; i++) {
            const lo = range.min + i * step;
            const hi = i === WiggleBands - 1 ? range.max : lo + step;
            const value = Math.min(1, ((i + 0.5) / WiggleBands) * scale);
            check(
              await scope.run('representation.add-layer', {
                target: bandQuery(lo, hi, i === WiggleBands - 1),
                kind: 'wiggle',
                value,
              }),
            );
          }
        },
        undefined,
        { signal: options.signal ?? signal },
      );
      failed(r);
      const note = args.mode === 'uncertainty' && !range ? ': every atom has the same B-factor, no bands' : '';
      return { ...Changed(`${label}${note}`), label };
    },
  };

  const loadThemes: StructCommand<object, { themes: number }> = {
    id: 'look.load-themes',
    title: 'List every color theme',
    category: 'Look',
    effect: 'read',
    safe: true,
    params: () => ({}),
    async run() {
      const { EngineColorThemes } = await import('./engine-themes.js');
      await ensureLookNames(ctx.config, { colorThemes: Object.keys(EngineColorThemes) });
      ctx.models.themes.refresh();
      const themes = ctx.models.themes.catalog.value.length;
      return { data: { themes }, message: `${themes} color themes` };
    },
  };

  return [applyStyle, wiggle, loadThemes];
}

/** The look's values a `look.get` read. */
function lookNow(r: { ok: boolean; value?: unknown; message?: string }): LookValues {
  failed(r);
  return r.value as LookValues;
}

/** A composed run's failure as this run's: its specific code where it has one. */
export function failed(out: { ok: boolean; message?: string; detail?: { code?: string } }) {
  if (out.ok) return;
  throw out.detail?.code ? codedError(out.detail.code, out.message ?? '') : new Error(out.message);
}
