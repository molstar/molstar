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

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Legend } from '@molstar/ui/components/legend/legend';
import { For, Show } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { PresetPreview, ThemeLegend } from '@molstar/struct-plugin/default';
import { legendView } from './looks-model.js';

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

/** Whether the legends show: the person's choice (`layout.legends`, by `view.legends`), else the spec's default. */
export function legendsShown(plugin: StructPlugin, spec: StructViewerLegendsSpec = {}): ReadonlyState<boolean> {
  return derive(plugin.models.settings.group('layout'), (v) =>
    typeof v.legends === 'boolean' ? v.legends : spec.show !== false,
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
        ? list.slice(0, max).map((l) => ({ id: l.id, theme: l.theme, title: l.label, ...legendView(l.legend) }))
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
  // A legend's fold, per theme: kept while the corner lives, so a theme applied again (a new legend) stays folded.
  const folds = new Map<string, State<boolean>>();
  const fold = (theme: string) => {
    let f = folds.get(theme);
    if (!f) folds.set(theme, (f = new State(false)));
    return f;
  };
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
              <Legend title={l.title} items={l.items} ramps={l.ramps} folded={fold(l.theme)} />
            </div>
          )}
        </For>
      ) : null}
    </div>
  );
}
