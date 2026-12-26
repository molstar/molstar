/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Parts' colors over a coloring (viewer › Looks › Colors over it): the words and the way out, one for the status line
// (a coloring's answer) and the inspector (beside Color).

import type { StructPlugin, TargetInput } from '@molstar/struct-plugin';
import type { CommandAction } from '@molstar/ui/components/action/action';

/** How many colors lie over what `target` draws; none where it is gone. */
export function colorsOver(plugin: StructPlugin, target: TargetInput): number {
  try {
    return plugin.models.looks?.colorsOver(target) ?? 0;
  } catch {
    return 0;
  }
}

export const overWords = (n: number) =>
  n === 0 ? undefined : n === 1 ? 'A part’s color lies over it' : `${n} parts’ colors lie over it`;

/** Takes the colors off what `target` draws (its representations of `types` alone), its other styles kept: one step. */
export const clearColors = (target: TargetInput, types?: readonly string[]): CommandAction => ({
  command: 'representation.clear-layers',
  label: 'Clear',
  values: { target, kind: 'color', ...(types ? { types } : {}) },
});

/** What a coloring's run colored, by the commands that color by a theme. */
export function coloredBy(id: string, args: unknown): TargetInput | undefined {
  if (id === 'representation.color-by') return (args as { target: TargetInput }).target;
  if (id === 'annotation.apply') return `@${(args as { structure: string }).structure}`;
  return undefined;
}
