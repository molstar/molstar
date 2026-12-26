/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Whether the legends show (viewer › Looks): apart from what draws them, as menus and rows ask it with no legend about.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';

/**
 * `viewerSpec.legends`: whether the corner shows the legends by default (on; the person's `view.legends` is kept in the
 * settings' `layout.legends` over it), and how many at most (3).
 */
export interface StructViewerLegendsSpec {
  readonly show?: boolean;
  readonly max?: number;
}

/** The default of the viewer on a plugin (`viewerSpec.legends.show`), for the views that are not given its spec. */
const Defaults = new WeakMap<object, boolean>();

/** A viewer states its legends' default for its plugin's views (the Scene menu's Show legend); undone with the viewer. */
export function setLegendsDefault(plugin: object, show: boolean): () => void {
  Defaults.set(plugin, show);
  return () => {
    if (Defaults.get(plugin) === show) Defaults.delete(plugin);
  };
}

/**
 * Whether the legends show: the person's choice (`layout.legends`, by `view.legends`), else the spec's default
 * (`viewerSpec.legends.show`, off; the spec given, else the viewer's on that plugin, else off).
 */
export function legendsShown(
  plugin: Pick<StructPlugin, 'models'>,
  spec: StructViewerLegendsSpec = {},
): ReadonlyState<boolean> {
  return derive(plugin.models.settings.group('layout'), (v) =>
    typeof v.legends === 'boolean' ? v.legends : (spec.show ?? Defaults.get(plugin) ?? false),
  );
}

/** Whether any legend is on the canvas: all of them, or one shown by itself (a representation's Show legend). */
export function anyLegendShown(
  plugin: Pick<StructPlugin, 'models'>,
  spec: StructViewerLegendsSpec = {},
): ReadonlyState<boolean> {
  const own = plugin.models.lookMenu?.ownLegends;
  return derive([legendsShown(plugin, spec), ...(own ? [own] : [])], (all, o) => all || (o?.length ?? 0) > 0);
}

/**
 * Keeps the person's choice (a command, so the canvas menu, a key and a host's switch do the same); the ones shown or
 * hidden one by one are forgotten: it speaks for all.
 */
export async function setLegendsShown(plugin: StructPlugin, show: boolean): Promise<void> {
  plugin.models.lookMenu?.resetLegends();
  await plugin.commands.run('settings.set', { area: 'layout', values: { legends: show } }, { origin: 'person' });
}
