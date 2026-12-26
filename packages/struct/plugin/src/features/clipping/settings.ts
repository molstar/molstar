/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// How cuts cut (plugin › Tools › Clipping, Settings): `clipping.settings`. The variant and the solid surface are the
// look's defaults (the engine's component options, `look-defaults.ts`: its checkpoint level restores them), the variant
// also on every cut representation (their own clip, which the options leave); the ghost is the canvas look's
// (`clipping.ghost`, its look kept while off, with the look's undo and session); the arrow's fade is this area's own
// state (`ClippingModel`: a checkpoint level and the engine's custom state, so Undo and a snapshot keep it).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { Clip } from '@molstar/core/util/clip';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ClipGhostParams } from '@molstar/graphics/canvas3d/passes/params';
import { RepresentationClip } from '@molstar/engine/state/helpers/representation-clip';
import type { Transaction, Transactions, TxSent } from '@molstar/ui/commands/transactions';
import type { StructCommand } from '../../commands/types.js';
import { EngineRead, overlay } from '../../models/overlay.js';
import type { Ref } from '../../models/scene-types.js';
import { Changed, optional, Unchanged } from '../../models/scene-edit.js';
import { codedError } from '../../reporting/errors.js';
import type { StructFeatureContext } from '../../spec.js';
import { lookLevelOf } from '../look/look-defaults.js';
import type { LookEffect } from '../canvas/look.js';
import { patchLook } from '../canvas/look.js';
import type { CanvasModel } from '../canvas/model.js';
import { clippableCells } from './cuts.js';
import type { CutInfo } from './params.js';

/** How the cuts cut and what they leave: what `clipping.settings` sets and answers. */
export interface ClipSettings {
  /** pixel: through, pixel by pixel; instance: whole copies left out by their center. One for the scene. */
  readonly variant: Clip.Variant;
  /** A cut surface closed by a cap (the look's default; a representation with its own keeps it). */
  readonly solidSurface: boolean;
  /** The handles' arrow fades out as it turns toward the viewer (off: always drawn). */
  readonly fadeNormal: boolean;
  /** What the cuts remove shown as a faint ghost (the canvas look's). */
  readonly ghost: boolean;
  readonly ghostColor: number;
  readonly ghostOpacity: number;
  readonly ghostEdgeOpacity: number;
  readonly ghostResolution: number;
}

export type ClipSettingsPatch = { -readonly [K in keyof ClipSettings]?: ClipSettings[K] };

/**
 * A cut's fields a transaction edits (`cut:<ref>/<field>`, plugin › Models › Overlay): `clipping.update`'s params, and
 * how it is drawn (`drawing`: `clipping.show-cut`'s options, while drawn).
 */
export type CutField = 'invert' | 'position' | 'normal' | 'twist' | 'scale' | 'angle' | 'representations' | 'drawing';

/** A cut field's key (ui commands §4.8): the cut's ref and the field. */
export const cutKey = (ref: Ref, field: CutField) => `cut:${ref}/${field}`;

/** The ports the cuts' read model reads: the engine's writes, the transactions, the commands. */
export interface CutsPorts {
  readonly data: ReadonlyState<unknown>;
  readonly transactions: Transactions;
  readonly commands: () => { run(id: string, args: object, options: object): Promise<TxSent> };
}

/**
 * `models.clipping`: the area's own state (the arrow's fade, the active cut), read by the handles, and the cuts as
 * `clipping.list` reads them, committed ⊕ pending (plugin › Tools › Clipping, Models › Overlay).
 */
export class ClippingModel {
  /** The cuts' engine read (`clipping.list`'s reader, set by the commands). */
  readonly read: EngineRead<readonly CutInfo[]>;
  /** The cuts, committed ⊕ pending: an open edit of a cut's field shows in every reader at once. */
  readonly cuts: ReadonlyState<readonly CutInfo[]>;
  readonly #ports: CutsPorts | undefined;

  constructor(ports?: CutsPorts) {
    this.#ports = ports;
    const empty: readonly CutInfo[] = [];
    this.read = new EngineRead(ports?.data ?? new State(0), empty);
    this.cuts = ports
      ? overlay(this.read.value, ports.transactions, 'cut:', (cuts, key, v) => {
          const [ref, field] = key.slice(4).split('/');
          const i = cuts.findIndex((c) => c.ref === ref);
          if (i < 0 || Object.is((cuts[i] as unknown as Record<string, unknown>)[field], v)) return cuts;
          const out = cuts.slice();
          out[i] = { ...cuts[i], [field]: v } as CutInfo;
          return out;
        })
      : this.read.value;
  }

  /** The cuts as the engine has them, no edit laid over. */
  committed(): readonly CutInfo[] {
    return this.read.value.value;
  }

  /**
   * A cut field's edit (ui commands §4.8): `clipping.update { ref, params: { [field] } }` with the transaction's gesture
   * (it coalesces: a drag is one step). What it cuts is a choice judged at its end (`live: false`, an empty set
   * refused, EC-97); the rest live. `drawing` is `clipping.show-cut`'s options (it coalesces too).
   */
  edit(ref: Ref, field: CutField): Transaction<unknown> {
    const ports = this.#ports;
    if (!ports) throw new Error('The clipping model has no transactions');
    const choice = field === 'representations';
    return ports.transactions.begin<unknown>({
      key: cutKey(ref, field),
      read: derive(
        this.read.value,
        (cuts) => (cuts.find((c) => c.ref === ref) as Record<string, unknown> | undefined)?.[field],
      ),
      equals: (a, b) => a === b || JSON.stringify(a) === JSON.stringify(b),
      live: !choice,
      label: 'Change a cut',
      ...(choice
        ? {
            validate: (v: unknown) =>
              Array.isArray(v) && v.length ? undefined : 'That is all the cut is on: remove the cut instead',
          }
        : {}),
      send: (value, { gesture, signal }) =>
        field === 'drawing'
          ? ports.commands().run('clipping.show-cut', { ref, on: true, options: value }, { gesture, signal })
          : ports.commands().run('clipping.update', { ref, params: { [field]: value } }, { gesture, signal }),
    });
  }

  readonly fadeNormal = new State(false);
  /** The active cut: its handles shown (the clip tool's, `clipping.handles`), by its ref. */
  readonly active = new State<string | undefined>(undefined);
  /** A handle being dragged (Escape cancels it first). */
  readonly dragging = new State(false);
  /** A drag's release, as the handles commit it: one `clipping.update` (set by the feature). */
  commit: (ref: string, params: object) => Promise<boolean> = async () => false;
  /** The drag in progress undone (set by the feature: the handles'). */
  cancelDrag: () => void = () => this.dragging.set(false);
  #revision = 0;
  setFadeNormal(on: boolean) {
    if (this.fadeNormal.value === on) return;
    this.#revision++;
    this.fadeNormal.set(on);
  }
  /** A checkpoint level (plugin › History › Checkpoint): Undo of a settings step keeps the fade as it was. */
  readonly level = {
    id: 'clipping',
    revision: () => this.#revision,
    checkpoint: () => ({ fadeNormal: this.fadeNormal.value }),
    restore: (saved: unknown) =>
      this.setFadeNormal((saved as { fadeNormal?: boolean } | undefined)?.fadeNormal === true),
  };
}

const Ghost = ClipGhostParams;
export const ClipSettingsParams = {
  variant: optional(PD.Select<Clip.Variant>('pixel', PD.arrayToOptions<Clip.Variant>(['pixel', 'instance']))),
  solidSurface: optional(PD.Boolean(true)),
  fadeNormal: optional(PD.Boolean(false)),
  ghost: optional(PD.Boolean(false)),
  ghostColor: optional(PD.Color(Ghost.color.defaultValue)),
  ghostOpacity: optional(PD.Numeric(Ghost.alpha.defaultValue, { min: 0, max: 1, step: 0.01 })),
  ghostEdgeOpacity: optional(PD.Numeric(Ghost.edgeAlpha.defaultValue, { min: 0, max: 1, step: 0.01 })),
  ghostResolution: optional(PD.Numeric(Ghost.resolution.defaultValue, { min: 0.25, max: 1, step: 0.25 })),
};

const GhostKeys = {
  ghostColor: 'color',
  ghostOpacity: 'alpha',
  ghostEdgeOpacity: 'edgeAlpha',
  ghostResolution: 'resolution',
} as const;
/** The settings now: the options', the canvas look's (its ghost, the engine's defaults under it), the model's. */
export function settingsOf(ctx: StructFeatureContext, model: ClippingModel): ClipSettings {
  const options = ctx.engine.managers.structure.component.state.options;
  // the engine's look: what `clipping.set` patches and `clipping.settings` reports, never a value being dragged
  const ghost = (ctx.models as { canvas?: CanvasModel }).canvas?.committedLook().value.clipping.ghost;
  const p = { ...PD.getDefaultValues(Ghost), ...(ghost?.params ?? {}) } as PD.Values<typeof Ghost>;
  return {
    variant: options.clipObjects.variant,
    solidSurface: options.solidSurface,
    fadeNormal: model.fadeNormal.value,
    ghost: ghost?.on ?? false,
    ghostColor: p.color as number,
    ghostOpacity: p.alpha,
    ghostEdgeOpacity: p.edgeAlpha,
    ghostResolution: p.resolution,
  };
}

const said = (s: ClipSettingsPatch) =>
  [
    s.variant !== undefined &&
      (s.variant === 'instance' ? 'cuts leave out whole copies' : 'cuts go through, pixel by pixel'),
    s.solidSurface !== undefined && (s.solidSurface ? 'cut surfaces are solid' : 'cut surfaces are open'),
    s.fadeNormal !== undefined &&
      (s.fadeNormal ? 'the arrow fades out toward the viewer' : 'the arrow is always drawn'),
    s.ghost !== undefined && (s.ghost ? 'what the cuts remove shows as a ghost' : 'what the cuts remove is gone'),
    Object.keys(GhostKeys).some((k) => k in s) && "the ghost's look is set",
  ]
    .filter(Boolean)
    .join('; ');

/** `clipping.get-settings`: the settings now (a read: a view refreshing never closes a gesture). */
export function getSettingsCommand(
  ctx: StructFeatureContext,
  model: ClippingModel,
): StructCommand<object, ClipSettings> {
  return {
    id: 'clipping.get-settings',
    title: 'Read how cuts cut',
    category: 'Clipping',
    effect: 'read',
    safe: true,
    async run() {
      return { data: settingsOf(ctx, model), message: 'How the cuts cut' };
    },
  };
}

/** `clipping.settings`: only what is given; no args (or nothing new) answers the settings, `changed: false`. */
export function settingsCommand(
  ctx: StructFeatureContext,
  model: ClippingModel,
): StructCommand<ClipSettingsPatch, ClipSettings> {
  const { engine } = ctx;
  return {
    id: 'clipping.settings',
    title: 'Set how cuts cut',
    category: 'Clipping',
    effect: 'commit',
    // a slider's drag (a gesture) is one step
    coalesce: 'clipping.settings',
    params: () => ClipSettingsParams,
    async run(args) {
      const now = settingsOf(ctx, model);
      // (the person's, also where a session set them so already)
      const { variant, solidSurface } = args;
      lookLevelOf(engine)?.sets(solidSurface === undefined ? {} : { solidSurface }, variant ? { variant } : {});
      const changed: ClipSettingsPatch = {};
      for (const [k, v] of Object.entries(args)) {
        if (v !== undefined && now[k as keyof ClipSettings] !== v) (changed as Record<string, unknown>)[k] = v;
      }
      // a cut representation whose own variant differs is set too (a clip set by code)
      const differ = clippableCells(engine.state.data).filter((c) => {
        const clip = RepresentationClip.get(c.transform.params)!;
        return args.variant !== undefined && clip.objects.length > 0 && clip.variant !== args.variant;
      });
      if (differ.length && args.variant !== undefined) changed.variant = args.variant;
      if (!Object.keys(changed).length) return { ...Unchanged('The cuts are set so already'), data: now };

      if (changed.fadeNormal !== undefined) model.setFadeNormal(changed.fadeNormal);
      const lookKeys = Object.keys(GhostKeys).filter((k) => k in changed) as (keyof typeof GhostKeys)[];
      if (changed.ghost !== undefined || lookKeys.length) {
        const canvas = (ctx.models as { canvas?: CanvasModel }).canvas;
        if (!canvas)
          throw codedError('struct.clipping.bad-params', 'The ghost is the canvas look’s: no canvas feature');
        const look = canvas.committedLook().value;
        const params: Record<string, unknown> = {
          ...PD.getDefaultValues(Ghost),
          ...(look.clipping.ghost.params ?? {}),
        };
        for (const k of lookKeys) params[GhostKeys[k]] = changed[k];
        const ghost: LookEffect = { on: changed.ghost ?? look.clipping.ghost.on, params };
        canvas.setLook(undefined, patchLook(look, { clipping: { ghost } } as never));
      }
      const manager = engine.managers.structure.component;
      const options = manager.state.options;
      if (
        (changed.variant !== undefined && options.clipObjects.variant !== changed.variant) ||
        changed.solidSurface !== undefined
      ) {
        await manager.setOptions({
          ...options,
          ...(changed.variant !== undefined
            ? { clipObjects: { ...options.clipObjects, variant: changed.variant } }
            : {}),
          ...(changed.solidSurface !== undefined ? { solidSurface: changed.solidSurface } : {}),
        });
      }
      // the cut representations hold their own clip, which the options leave (RepresentationClip.replaceOwned)
      if (differ.length) {
        const b = engine.build();
        for (const c of differ) {
          const clip = RepresentationClip.get(c.transform.params)!;
          b.to(c.transform.ref).update(
            RepresentationClip.set(c.transform.params, { ...clip, variant: args.variant! }) as never,
          );
        }
        await b.commit();
      }
      const text = said(changed);
      return { ...Changed(text.charAt(0).toUpperCase() + text.slice(1)), data: settingsOf(ctx, model) };
    },
  };
}
