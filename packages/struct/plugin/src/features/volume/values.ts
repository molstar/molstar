/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The words a map has (plugin › Values): its `isovalue`, by the key its inspector's level has, and its `color`; a
// streamed channel's by `models.density`'s.

import { derive } from '@molstar/core/reactive';
import type { TxSpec } from '@molstar/ui/commands/transactions';
import { updateOf } from '../../models/overlay.js';
import type { SceneNode } from '../../models/scene-types.js';
import type { StructFeatureContext } from '../../spec.js';
import { personRuns } from '../../values/person.js';
import type { ValueLimits, ValueSource, StructValueWord } from '../../values/types.js';
import { colorWord, plainColorWord } from '../scene/color-value.js';
import {
  OpacityWord,
  opacitySource,
  opacityWord,
  shownSource,
  VisibleWord,
  visibleWord,
} from '../scene/picture-values.js';
import type { DensityField } from './density.js';
import type { VolumeStats } from './model.js';
import { absoluteOf, type Iso, type LevelUnit, sigmaOf } from './units.js';

/** What people call a map where there is one. */
const Names = ['density', 'map', 'volume', 'em', 'electron density', 'density map'];
const Channel = 'density-channel';

export function volumeWords(ctx: StructFeatureContext): StructValueWord[] {
  const { scene, volumes, density } = ctx.models;
  const paramsOf = (node: SceneNode) =>
    ctx.engine.state.data.cells.get(node.id)?.transform.params as
      | { channel?: string; type?: { name: string; params?: { isoValue?: Iso } } }
      | undefined;
  const isLevel = (node: SceneNode) =>
    node.kind === Channel || (node.kind === 'volume-representation' && !!paramsOf(node)?.type?.params?.isoValue);
  const channelSpec = (node: SceneNode, field: DensityField) =>
    density.editSpec(scene.structureOf(node.id)!, paramsOf(node)!.channel!, field, () => personRuns(ctx));

  const level = (node: SceneNode, unit: LevelUnit): ValueSource<number, number> => {
    if (node.kind === Channel) {
      const structure = scene.structureOf(node.id)!;
      const name = paramsOf(node)!.channel!;
      const stats = () => density.state.value.get(structure)?.channels.find((c) => c.name === name)?.stats;
      return {
        // (a channel's level is in σ)
        ...inUnit<number>(
          unit,
          stats,
          (now) => ({ kind: 'relative', relativeValue: now }),
          (iso, s) => round(sigmaOf(absoluteOf(iso, s)!, s), 3),
        ),
        spec: channelSpec(node, 'level') as TxSpec<number>,
        follows: density.stream(structure),
      };
    }
    const stats = () => volumes.value.find((v) => v.representations.includes(node.id))?.stats;
    return {
      ...inUnit<Iso>(
        unit,
        stats,
        (now) => now,
        (iso) => iso,
      ),
      spec: scene.paramSpec(node.id, `type:${paramsOf(node)!.type!.name}/isoValue`, updateOf(node)!, () =>
        personRuns(ctx),
      ) as TxSpec<Iso>,
      follows: derive(volumes, stats),
    };
  };

  return [
    {
      id: 'isovalue',
      title: 'an isovalue',
      label: 'Isovalue',
      kind: 'number',
      unit: (o) => ((o as { unit?: LevelUnit }).unit === 'absolute' ? undefined : 'σ'),
      aliases: ['isoValue', 'isoLevel', 'iso-value', 'iso', 'level', 'threshold', 'contour', 'contourLevel', 'sigma'],
      names: Names,
      checkOptions: (o) => {
        const { unit, ...rest } = o as { unit?: unknown };
        const [other] = Object.keys(rest);
        if (other)
          return `An isovalue has no option '${other}': { unit: 'sigma' } (as without it) or { unit: 'absolute' }`;
        return unit === undefined || unit === 'sigma' || unit === 'absolute'
          ? undefined
          : `No unit '${String(unit)}': 'sigma' or 'absolute', the map's own`;
      },
      has: isLevel,
      source: ([node], { unit = 'sigma' }) => level(node, unit as LevelUnit),
    } satisfies StructValueWord<number, number>,
    colorWord(ctx, { names: Names, of: (n) => n.kind === 'volume-representation' }),
    plainColorWord({
      names: Names,
      has: (n) => n.kind === Channel,
      spec: (n) => channelSpec(n, 'color') as TxSpec<number | undefined>,
    }),
    opacityWord(ctx, { names: Names, of: (n) => n.kind === 'volume-representation' }),
    {
      ...OpacityWord,
      names: Names,
      has: (n) => n.kind === Channel,
      source: ([n]) => opacitySource(channelSpec(n, 'opacity') as TxSpec<number | undefined>),
    },
    visibleWord(ctx, ['volume'], { names: Names }),
    {
      ...VisibleWord,
      names: Names,
      has: (n) => n.kind === Channel,
      source: ([n]) => shownSource(channelSpec(n, 'on') as TxSpec<boolean>),
    },
  ];
}

const round = (v: number, decimals: number) => Number(v.toFixed(decimals));

/** A level stored as `S`, read and written as a number in `unit`. */
function inUnit<S>(
  unit: LevelUnit,
  statsOf: () => VolumeStats | undefined,
  iso: (stored: S) => Iso,
  stored: (iso: Iso, stats: VolumeStats) => S,
): Omit<ValueSource<number, number, S>, 'spec'> {
  const limits = (): ValueLimits | undefined => {
    const s = statsOf();
    if (!s) return undefined;
    const [min, max] = unit === 'sigma' ? [sigmaOf(s.min, s), sigmaOf(s.max, s)] : [s.min, s.max];
    // σ by hundredths; the map's own units by a thousandth of their range, to a round number
    const step = unit === 'sigma' ? 0.01 : 10 ** Math.floor(Math.log10((max - min) / 1000 || 1));
    const on = (v: number) => Number((v * step).toPrecision(12));
    return { min: on(Math.ceil(min / step - 1e-9)), max: on(Math.floor(max / step + 1e-9)), step };
  };
  return {
    limits,
    read: (now) => {
      const s = statsOf();
      const at = now === undefined ? undefined : iso(now);
      if (!at) return undefined;
      // (as it was written, where it is in this unit)
      if (unit === 'sigma' && at.kind === 'relative') return at.relativeValue;
      if (unit === 'absolute' && at.kind === 'absolute') return at.absoluteValue;
      if (!s) return undefined;
      const value = absoluteOf(at, s)!;
      return unit === 'sigma' ? round(sigmaOf(value, s), 3) : Number(value.toPrecision(6));
    },
    write: (asked) => {
      const n = typeof asked === 'string' && (asked as string).trim() ? Number(asked) : asked;
      if (typeof n !== 'number' || !Number.isFinite(n)) return { refused: `'${String(asked)}' is no number` };
      const s = statsOf();
      if (!s) return { refused: 'Its values are not read yet' };
      const { min, max } = limits()!;
      const v = Number(Math.min(max, Math.max(min, n)).toPrecision(9));
      const at: Iso =
        unit === 'sigma' ? { kind: 'relative', relativeValue: v } : { kind: 'absolute', absoluteValue: v };
      return { value: stored(at, s) };
    },
  };
}
