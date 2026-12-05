/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The effects' runs (plugin › Effects): each writes its transformer's cell under every representation of the target's
// structures (the box: under the structure), one step. The cells carry the tag `effect:<name>`; the animations' own
// (`animate-*`) are another place, so a played animation never takes a set effect away.

import type { StateObjectCell } from '@molstar/core/state';
import { Color } from '@molstar/core/util/color';
import type { PluginContext } from '@molstar/plugin/context';
import type { StateTransformer } from '@molstar/core/state';
import { StructureBoundingBox3D } from '@molstar/plugin/state/transforms/structure/bounding-box';
import {
  ExplodeStructureRepresentation3D,
  UnwindStructureAssemblyRepresentation3D,
} from '@molstar/plugin/state/transforms/structure/animation';
import { ThemeStrengthRepresentation3D } from '@molstar/plugin/state/transforms/structure/effects/theme-strength';
import type { CommandRuns } from '../../commands/lazy.js';
import type { StructCommand } from '../../commands/types.js';
import { decoratedParent } from '../../engine/decorators.js';
import { Changed, sameValue, Unchanged } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { StructFeatureContext } from '../../spec.js';
import { structuresFor } from '../look/apply.js';
import { representationsUnder, readColor } from '../look/targets.js';
import type { BoundingBoxArgs, ThemeStrengthArgs, TimeEffectArgs } from './index.js';

type Transformer = StateTransformer<any, any, any>;

const tagOf = (name: string) => `effect:${name}`;

/** The cell of `transformer` among `parent`'s children carrying `tag`, if any. */
function childWith(engine: PluginContext, parent: Ref, transformer: Transformer, tag: string) {
  const { tree, cells } = engine.state.data;
  let out: StateObjectCell | undefined;
  tree.children.get(parent)?.forEach((c) => {
    const cell = cells.get(c);
    if (!out && cell?.transform.transformer === transformer && cell.transform.tags?.includes(tag)) out = cell;
  });
  return out;
}

/** What a write to `parents` did: each given its cell's params, or (`undefined`) none; the count of cells it changed. */
async function write(
  engine: PluginContext,
  parents: readonly Ref[],
  transformer: Transformer,
  name: string,
  params: (now: object | undefined) => object | undefined,
): Promise<number> {
  const tag = tagOf(name);
  const b = engine.build();
  let changed = 0;
  for (const parent of parents) {
    const cell = childWith(engine, parent, transformer, tag);
    const next = params(cell?.transform.params as object | undefined);
    if (!cell) {
      if (!next) continue;
      b.to(parent).apply(transformer, next as never, { tags: [tag] });
    } else if (!next) b.delete(cell.transform.ref);
    else if (sameValue(cell.transform.params, next)) continue;
    else b.to(cell.transform.ref).update(next as never);
    changed++;
  }
  if (changed) await b.commit();
  return changed;
}

export function effectRuns(ctx: StructFeatureContext): CommandRuns {
  const { engine } = ctx;

  /** The representations of the target's structures; none is a refusal. */
  const representations = (target: unknown, what: string, off = false): Ref[] => {
    const structures = structuresFor(ctx, (target as string) || undefined);
    const refs = structures.flatMap((s) => representationsUnder(ctx.models.scene, s));
    // taking an effect off what shows nothing is nothing to do, not a refusal
    if (!refs.length && !off)
      throw codedError('struct.effects.no-representation', `Nothing shown to ${what}: no representation`);
    return refs;
  };

  const timed = (name: string, transformer: Transformer, label: string, what: string) => ({
    async run(args: TimeEffectArgs) {
      const t = args.t ?? 1;
      const refs = representations(args.target, what, t === 0);
      const changed = await write(engine, refs, transformer, name, (now) =>
        t === 0 ? undefined : now ? { ...now, t } : { t },
      );
      if (!changed) return Unchanged(t === 0 ? `${label} is off already` : `${label} is at ${t} already`);
      return Changed(t === 0 ? `${label} off` : `${label}: ${t}`);
    },
  });

  const themeStrength = {
    async run(args: ThemeStrengthArgs) {
      const keys = ['overpaint', 'transparency', 'emissive', 'substance', 'wiggle'] as const;
      const refs = representations(
        args.target,
        'set the strength of',
        keys.every((k) => (args[k] ?? 1) === 1),
      );
      const changed = await write(engine, refs, ThemeStrengthRepresentation3D, 'theme-strength', (now) => {
        const next: Record<string, number> = {};
        for (const k of keys)
          next[`${k}Strength`] = args[k] ?? (now as Record<string, number> | undefined)?.[`${k}Strength`] ?? 1;
        return keys.every((k) => next[`${k}Strength`] === 1) ? undefined : next;
      });
      if (!changed) return Unchanged('The theme strength is set so already');
      return Changed('Theme strength set');
    },
  };

  const boundingBox = {
    async run(args: BoundingBoxArgs) {
      const structures = structuresFor(ctx, (args.target as string) || undefined);
      const parents = structures.map((s) => decoratedParent(engine, s));
      let color: Color | undefined;
      if (args.color !== undefined) {
        color = readColor(args.color);
        if (color === undefined) throw codedError('struct.effects.bad-color', `'${String(args.color)}' is no color`);
      }
      const changed = await write(engine, parents, StructureBoundingBox3D, 'bounding-box', (now) => {
        if (args.on === false) return undefined;
        const old = now as { radius: number; color: Color } | undefined;
        return { ...old, radius: args.radius ?? old?.radius ?? 0.05, color: color ?? old?.color ?? Color(0xff0000) };
      });
      if (!changed) return Unchanged(args.on === false ? 'No bounding box' : 'The bounding box is set so already');
      return Changed(args.on === false ? 'Bounding box off' : 'Bounding box');
    },
  };

  const runs: Record<string, { run: StructCommand['run'] }> = {
    'structure.explode': timed('explode', ExplodeStructureRepresentation3D, 'Explode', 'explode'),
    'structure.unwind': timed('unwind', UnwindStructureAssemblyRepresentation3D, 'Unwind assembly', 'unwind'),
    'structure.theme-strength': themeStrength,
    'structure.bounding-box': boundingBox,
  } as never;
  return Object.fromEntries(Object.entries(runs).map(([id, r]) => [id, r.run]));
}
