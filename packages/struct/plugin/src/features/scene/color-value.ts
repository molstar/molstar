/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The word `color` (plugin › Values, Color): a node's color theme read and written as one color. The key is the
// theme's, whole: a row of the panel inside it edits the same one (`partOf`).

import { nearest } from '@molstar/core/util/nearest';
import { Color } from '@molstar/core/util/color';
import { ColorNames } from '@molstar/core/util/color/names';
import type { TxSpec } from '@molstar/ui/commands/transactions';
import { updateOf } from '../../models/overlay.js';
import type { SceneNode } from '../../models/scene-types.js';
import type { StructFeatureContext } from '../../spec.js';
import { joined } from '../../values/joined.js';
import { personRuns } from '../../values/person.js';
import type { ValueSource, StructValueWord } from '../../values/types.js';
import { readColor } from '../look/targets.js';

/** A mapped param's value: a color theme, a type. */
export interface Theme {
  readonly name: string;
  readonly params?: Readonly<Record<string, unknown>>;
}
const ByElement = 'element-symbol';
const carbonsOf = (t: Theme) => (t.name === ByElement ? (t.params?.carbonColor as Theme | undefined) : undefined);
const uniform = (t: Theme | undefined) =>
  t?.name === 'uniform' && typeof t.params?.value === 'number' ? (t.params.value as Color) : undefined;

/** The one color a theme shows: a uniform one's, by element the carbons'. */
const colorOf = (t: Theme) => uniform(carbonsOf(t) ?? t);

/** The theme in `color`: by element, its carbons (the other atoms keep their colors); any other, uniform. */
function inColor(t: Theme, color: Color): Theme {
  if (t.name === ByElement) {
    const own = carbonsOf(t);
    const params = { saturation: 0, lightness: 0, ...(own?.name === 'uniform' ? own.params : {}), value: color };
    return { ...t, params: { ...t.params, carbonColor: { name: 'uniform', params } } };
  }
  return { name: 'uniform', params: { ...(t.name === 'uniform' ? t.params : {}), value: color } };
}

/** What a color is asked by, read; the sentence for none. */
export function askedColor(asked: unknown): Color | string {
  const color = readColor(asked);
  if (color !== undefined) return color;
  const near = typeof asked === 'string' ? nearest(asked.trim().toLowerCase(), Object.keys(ColorNames)) : undefined;
  return `No color '${String(asked).slice(0, 40)}': a CSS name or '#ff8800'${near ? `; did you mean '${near}'?` : ''}`;
}

const themeOf = (ctx: StructFeatureContext, node: SceneNode): Theme | undefined => {
  const params = ctx.engine.state.data.cells.get(node.id)?.transform.params as { colorTheme?: Theme } | undefined;
  return updateOf(node) && typeof params?.colorTheme?.name === 'string' ? params.colorTheme : undefined;
};

/** Each picture's color theme, whole, as a person's edit. */
export const themeSpecs = (ctx: StructFeatureContext, nodes: readonly SceneNode[]) =>
  nodes.map(
    (n) => ctx.models.scene.paramSpec(n.id, 'colorTheme', updateOf(n)!, () => personRuns(ctx)) as TxSpec<Theme>,
  );

function themeSource(
  ctx: StructFeatureContext,
  nodes: readonly SceneNode[],
): ValueSource<string, string | number, Theme | undefined> {
  const all = joined(
    ctx,
    nodes.map((n) => n.id),
    themeSpecs(ctx, nodes),
    {
      agree: (a, b) => (a && colorOf(a)) === (b && colorOf(b)),
      // (a theme with no one color, asked by another control of this key: each keeps its own)
      spread(theme, before) {
        const color = colorOf(theme);
        return color === undefined ? before : inColor(before, color);
      },
    },
  );
  return {
    spec: all.spec,
    ...(all.keys ? { keys: all.keys } : {}),
    read: (now) => {
      const c = now && colorOf(now);
      return c === undefined ? undefined : Color.toHexStyle(c);
    },
    write: (asked, now) => {
      const color = askedColor(asked);
      if (typeof color === 'string') return { refused: color };
      return { value: inColor(now ?? all.first() ?? { name: 'uniform' }, color) };
    },
    note: (now) => {
      if (!now) return all.mixed() ? 'Its pictures differ in color: a color here is for all of them' : undefined;
      return colorOf(now) === undefined
        ? `Colored by ${labelOf(ctx, now.name)}: a color here takes its place`
        : undefined;
    },
  };
}

function labelOf(ctx: StructFeatureContext, name: string): string {
  const { structure, volume } = ctx.engine.representation;
  for (const { themes } of [structure, volume])
    if (themes.colorThemeRegistry.has(name)) return themes.colorThemeRegistry.get(name).label.toLowerCase();
  return name.replace(/-/g, ' ');
}

const Word = {
  id: 'color',
  title: 'a color',
  label: 'Color',
  kind: 'color',
  aliases: ['colour', 'colors', 'uniformColor', 'fill'],
  checkOptions: (o: object) =>
    Object.keys(o).length ? `A color has no options: plugin.value('ligand', 'color')` : undefined,
} as const;

/** The color of what is drawn by a theme: of a component, all its pictures as one. `names`: `StructValueWord.names`. */
export function colorWord(
  ctx: StructFeatureContext,
  own: Pick<StructValueWord, 'names'> & { of?(node: SceneNode): boolean } = {},
): StructValueWord<string, string | number> {
  return {
    ...Word,
    ...(own.names ? { names: own.names } : {}),
    joins: 'component',
    has: (node) => (!own.of || own.of(node)) && !!themeOf(ctx, node),
    source: (nodes) => themeSource(ctx, nodes),
  };
}

/** A color of a node that has no theme: a number under a key of its own (a streamed channel's). */
export function plainColorWord(own: {
  readonly names?: readonly string[];
  has(node: SceneNode): boolean;
  spec(node: SceneNode): TxSpec<number | undefined>;
}): StructValueWord<string, string | number> {
  return {
    ...Word,
    ...(own.names ? { names: own.names } : {}),
    has: own.has,
    source: ([node]) => ({
      spec: own.spec(node),
      read: (now) => (typeof now === 'number' ? Color.toHexStyle(Color(now)) : undefined),
      write: (asked) => {
        const color = askedColor(asked);
        return typeof color === 'string' ? { refused: color } : { value: color };
      },
    }),
  };
}
