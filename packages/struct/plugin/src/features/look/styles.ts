/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// Quick styles and wiggle (plugin › Presets › Styles): v5's quick styles (Default, Illustrative) and Stylized, each
// the look's lighting and the canvas's effects set in one step (`structure.apply-style`); v5's wiggle (Dynamics,
// Uncertainty, Clear: `representation.wiggle`), the look's animation and wiggle layers over B-factor bands, one step;
// every theme the engine has listed in the catalog (`look.load-themes`, v5's list). The default spec's.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import { Changed, optional, Unchanged } from '../../models/scene-edit.js';
import { structuresThatCame } from '../../models/scene-current.js';
import type { Ref } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { StructFeatureContext } from '../../spec.js';
import type { TargetInput } from '../component/target.js';
import { type CanvasLook, type CanvasLookPatch, engineLook } from '../canvas/look.js';
import { structuresFor } from './apply.js';
import { ensureLookNames } from './index.js';
import { type LookKey, LookOptionNames, type LookValues, wigglesOf } from './look-defaults.js';
import { StructureComponentManager } from '@molstar/engine/state/manager/structure/component';
import type { PluginContext } from '@molstar/engine/context';
import type { PaintedLook } from './thumbnails.js';
import { uncertaintyRange } from './wiggle.js';

export type QuickStyleId = 'default' | 'illustrative' | 'stylized';
export type WiggleMode = 'dynamics' | 'uncertainty' | 'clear';

declare module '../../commands/table.js' {
  interface StructCommandTable {
    /** A quick style: the look's lighting and the canvas's outline, occlusion and shadow, one undo step. */
    'structure.apply-style': Cmd<{ style: QuickStyleId }>;
    /** v5's wiggle: Dynamics, Uncertainty (an uncertainty wiggle layer per structure), Clear; one undo step. */
    'representation.wiggle': Cmd<{ target?: TargetInput; mode: WiggleMode; scale?: number }>;
    /** Every color theme the engine has, registered and listed in the catalog (v5's list). */
    'look.load-themes': Cmd<Record<never, never>, { themes: number }>;
    /** v5's trackball spin (the toolbar's Spin): on, off, or toggled; the device's, no undo step. */
    'camera.spin': Cmd<{ on?: boolean }>;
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
const Outline = { width: 0.001, color: 0x000000, depthGap: 0.015, includeTransparent: true };
const Occlusion = {
  multiScale: { name: 'off', params: {} },
  distance: 32,
  bias: 0.8,
  blurReach: 0.0065,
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
    description: 'Lit, no outlines: as a scene is at first.',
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
    description: 'Flat colors, no light, with outlines and occlusion.',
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

/** Whether a representation of the scene has its own value of one of `keys`. */
export function ownedKeys(engine: PluginContext, keys: readonly LookKey[]): boolean {
  for (const cell of engine.state.data.cells.values()) {
    const p = cell.transform.params as { type?: { name: string; params: Record<string, unknown> } } | undefined;
    if (cell.transform.transformer.id !== 'ms-plugin.structure-representation-3d' || !p?.type) continue;
    const own = StructureComponentManager.reprOptionOverrides(
      p.type.name,
      p.type.params,
      engine.managers.structure.component.state.options,
    );
    if (keys.some((k) => (own as readonly string[]).includes(LookOptionNames[k]))) return true;
  }
  return false;
}

/** The quick style applied last, by the plugin's config: re-applied after a preset row (v5's quick styles). */
export const LastStyle = new WeakMap<object, QuickStyleId>();

export function styleCommands(ctx: StructFeatureContext): StructCommand[] {
  const look = () => ctx.models.canvas.committedLook().value;

  const applyStyle: StructCommand<{ style: QuickStyleId }> = {
    id: 'structure.apply-style',
    group: 'styles',
    title: 'Apply style',
    category: 'Quick styles',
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
      const values = lookNow(await ctx.commands.run('look.get', {}, { signal: options.signal ?? signal }));
      const effects = now as unknown as Record<string, { on: boolean }>;
      const sameCanvas = Object.entries(patch).every(([k, v]) => effects[k].on === (v as { on: boolean }).on);
      LastStyle.set(ctx.config, style.id);
      // v5's: the style is the scene's, so a representation's own light goes too (a preset's spacefill)
      if (values?.ignoreLight === style.ignoreLight && sameCanvas && !ownedKeys(ctx.engine, ['ignoreLight']))
        return Unchanged(`The style is ${style.title} already`);
      const label = `Style: ${style.title}`;
      const r = await ctx.commands.group(
        label,
        async (scope) => {
          for (const run of [
            () => scope.run('look.set', { values: { ignoreLight: style.ignoreLight }, reset: ['ignoreLight'] }),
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
    icon: 'clapperboard',
    needs: ['loaded-structure'],
    title: 'Wiggle',
    category: 'Representation',
    effect: 'commit',
    params: () => ({
      target: optional(PD.Value<TargetInput>('')),
      mode: PD.Select<WiggleMode>(
        'dynamics',
        [
          ['dynamics', 'Dynamics'],
          ['uncertainty', 'Uncertainty'],
          ['clear', 'Clear'],
        ],
        { label: 'Mode', description: 'Dynamics: every atom moves; Uncertainty: each atom by its B-factor' },
      ),
      scale: optional(
        PD.Numeric(
          1,
          { min: 0, max: 1, step: 0.01 },
          {
            label: 'Amplitude',
            description: 'How far an uncertain atom moves',
            hideIf: (p) => p.mode !== 'uncertainty',
          },
        ),
      ),
    }),
    async run(args, _c, signal, options) {
      // to stop with no target is to stop all of it, also in a structure hidden or not the current one
      const structures: readonly Ref[] =
        args.mode === 'clear' && args.target === undefined
          ? structuresThatCame(ctx.models.scene)
          : structuresFor(ctx, args.target);
      const animation = lookNow(await ctx.commands.run('look.get', {}, { signal: options.signal ?? signal })).animation;
      // a part, or some of the structures: by its own layer, the look's amplitude being every representation's
      const roots = structuresThatCame(ctx.models.scene);
      const each = args.target === undefined || isAllOf(args.target);
      const whole = each || structures.every((x) => isNode(args.target, x));
      const part = !whole || !roots.every((x) => structures.includes(x));
      const moves =
        args.mode === 'dynamics'
          ? { wiggleSpeed: 7, wiggleAmplitude: 1, wiggleFrequency: 0.2 }
          : { wiggleAmplitude: 0, tumbleAmplitude: 0 };
      const next = { ...animation, ...moves };
      // v5's: each structure on its own range; one with none (every value the same) gets no wiggle
      const flat = structures.filter((s) => {
        const data = ctx.models.scene.structureData(s);
        if (!data) return true;
        const r = uncertaintyRange(data.root);
        return !(r.max > r.min);
      });
      const label = { dynamics: 'Wiggle: Dynamics', uncertainty: 'Wiggle: Uncertainty', clear: 'Wiggle cleared' }[
        args.mode
      ];
      const r = await ctx.commands.group(
        label,
        async (scope) => {
          const check = failed;
          const wiggles = (x: Ref) => ctx.models.looks.layers(x).value.filter((l) => l.kind === 'wiggle');
          const remove = async (x: Ref) => {
            for (const l of wiggles(x)) check(await scope.run('representation.remove-layer', { ref: l.ref }));
          };
          if (part) {
            // everything wiggling by the look goes on by a layer each, so a part can differ
            const all = animation.wiggleAmplitude;
            if (all > 0) {
              check(await scope.run('look.set', { values: { animation: { ...animation, wiggleAmplitude: 0 } } }));
              const value = Math.min(1, all);
              for (const x of roots)
                check(await scope.run('representation.add-layer', { target: `@${x}`, kind: 'wiggle', value }));
            }
            if (whole) for (const x of structures) await remove(x);
            const value =
              args.mode === 'dynamics' ? 1 : args.mode === 'clear' ? 'clear' : { uncertainty: args.scale ?? 1 };
            if (whole && args.mode === 'clear') return;
            if (args.mode === 'uncertainty' && structures.every((x) => flat.includes(x))) return;
            // (none named: the structures it is of, each its own)
            for (const target of each ? structures.map((x) => `@${x}`) : [args.target!])
              check(await scope.run('representation.add-layer', { target, kind: 'wiggle', value }));
            // clears that clear nothing are no layers
            for (const x of structures) if (wiggles(x).every((l) => l.value === 'clear')) await remove(x);
            return;
          }
          check(await scope.run('look.set', { values: { animation: next } }));
          for (const s of structures) await remove(s);
          // a representation with a value of its own (one a preset or a load made since stands still): its wiggle, the
          // rest of its animation as it is; and the layers another writer made (v5's controls, a session) are cleared
          const drawn = wigglesOf(ctx.engine);
          const b = ctx.engine.build();
          const own = args.mode === 'dynamics' ? drawn.still : drawn.representations;
          for (const ref of own)
            b.to(ref).update((old: { type: { params: { animation?: object } } }) => {
              const { animation: was } = old.type.params;
              if (was) old.type.params.animation = { ...was, ...moves };
            });
          const others = args.mode === 'clear' ? drawn.layers : [];
          for (const ref of others) b.delete(ref);
          if (own.length || others.length) await b.commit();
          if (args.mode !== 'uncertainty') return;
          const value = { uncertainty: args.scale ?? 1 };
          // each structure its own part: its own layer, never another structure's
          for (const s of structures)
            if (!flat.includes(s))
              check(await scope.run('representation.add-layer', { target: `@${s}`, kind: 'wiggle', value }));
        },
        undefined,
        { signal: options.signal ?? signal },
      );
      failed(r);
      const note =
        args.mode === 'uncertainty' && flat.length
          ? `: no uncertainty in ${flat.length} structure${flat.length === 1 ? '' : 's'}`
          : '';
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

  // made when first asked: a plugin without the settings feature has the command, never its state
  let spins: ReadonlyState<boolean> | undefined;
  const spun = () =>
    (spins ??= derive(
      ctx.models.settings.device,
      (d) => ((d.animate as { name: string } | undefined)?.name ?? 'off') !== 'off',
    ));
  const spinning = () => spun().value;
  const spin: StructCommand<{ on?: boolean }> = {
    id: 'camera.spin',
    title: 'Spin',
    category: 'Camera',
    effect: 'view',
    params: () => ({ on: optional(PD.Boolean(true)) }),
    on: spun,
    async run(args, _c, signal) {
      const on = args.on ?? !spinning();
      if (spinning() === on) return Unchanged(on ? 'Spinning already' : 'Not spinning');
      const animate = on ? { name: 'spin', params: { speed: 0.1, axis: [0, -1, 0] } } : { name: 'off', params: {} };
      failed(await ctx.commands.run('settings.set', { area: 'device', values: { animate } }, { signal }));
      return { changed: true, message: on ? 'Spinning' : 'Spin stopped' };
    },
  };

  return [applyStyle, wiggle, loadThemes, spin];
}

/** Whether a target names this structure's node. */
/** A target that is all of the structures it names, each whole. */
const isAllOf = (target: TargetInput) =>
  typeof target === 'object' && 'select' in target && 'all' in target.select && Array.isArray(target.structures);

const isNode = (target: TargetInput | undefined, structure: Ref) => target === `@${structure}`;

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
