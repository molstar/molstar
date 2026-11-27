/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The looks over the canvas (viewer › Looks): the legends of the themes in use in the stage's top-right column (the
// stage's `topRight`, under the hover label's `top-right` place: one stacked column, never overlapping), each on a
// neutral raised surface (the same in both UI themes), at most `viewerSpec.legends.max`; and while a preset's row rests
// in the menu, its chip ("Preview: <title>") first. Shown while `legendsShown` (the person's `view.legends`); a legend
// folds to its title (the ui Legend's own), its fold kept per theme. Only a legend's title takes the pointer.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Legend } from '@molstar/ui/components/legend/legend';
import { For, Show } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { PresetPreview, ThemeLegend } from '@molstar/struct-plugin/default';
import { legendView } from './looks-model.js';
import { legendFold } from './theme-help.js';

/**
 * `viewerSpec.legends`: whether the corner shows the legends by default (on; the person's `view.legends` is kept in the
 * settings' `layout.legends` over it), and how many at most (3).
 */
export interface StructViewerLegendsSpec {
  readonly show?: boolean;
  readonly max?: number;
}

interface LookMenuModels {
  readonly lookMenu?: {
    readonly legends: ReadonlyState<readonly ThemeLegend[]>;
    readonly preview: ReadonlyState<PresetPreview | undefined>;
  };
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

/** Keeps the person's choice (a command, so the canvas menu, a key and a host's switch do the same). */
export async function setLegendsShown(plugin: StructPlugin, show: boolean): Promise<void> {
  await plugin.commands.run('settings.set', { area: 'layout', values: { legends: show } }, { origin: 'person' });
}

/** The corner's legends as the legend draws them: the first `max`, each titled by its theme; none while hidden. */
export function cornerLegends(plugin: StructPlugin, spec: StructViewerLegendsSpec = {}) {
  const looks = (plugin.models as unknown as LookMenuModels).lookMenu;
  if (!looks) return undefined;
  const max = spec.max ?? 3;
  return derive(
    [looks.legends, legendsShown(plugin, spec)],
    (list, shown) =>
      shown
        ? list
            .map((l) => ({ id: l.id, theme: l.theme, title: l.label, ...legendView(l.legend) }))
            // a legend with no entries is never drawn (an empty card says nothing)
            .filter((l) => l.items.length > 0 || l.ramps.length > 0)
            .slice(0, max)
        : [],
    // the same legends again (the engine's data changed, not the colors): nothing is drawn again
    (a, b) => JSON.stringify(a) === JSON.stringify(b),
  );
}

/**
 * Whether the stage's top right is in use (viewer › Over the canvas): legends show there, or the hover label is placed
 * there. A floating pane opens elsewhere then.
 */
export function topRightOccupied(plugin: StructPlugin, spec: StructViewerLegendsSpec = {}, hoverTopRight = false) {
  const legends = cornerLegends(plugin, spec);
  return (): boolean => hoverTopRight || (legends?.value.length ?? 0) > 0;
}

export function StageLooks(props: { plugin: StructPlugin; spec?: StructViewerLegendsSpec }) {
  const looks = (props.plugin.models as unknown as LookMenuModels).lookMenu;
  if (!looks) return null;
  const legends = cornerLegends(props.plugin, props.spec);
  const preview = derive(looks.preview, (p) =>
    p ? (p.skipped ? `${p.title}: ${p.skipped}` : `Preview: ${p.title}`) : undefined,
  );
  return (
    <div data-struct-looks="">
      <Show when={preview}>{(text) => <div data-struct-preview-chip="">{text}</div>}</Show>
      {legends ? (
        <For each={legends} by={(l) => l.id}>
          {(l) => (
            <div data-struct-legend={l.id}>
              <Legend title={l.title} items={l.items} ramps={l.ramps} folded={legendFold(props.plugin, l.theme)} />
            </div>
          )}
        </For>
      ) : null}
    </div>
  );
}
