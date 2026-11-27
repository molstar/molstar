/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A theme's help where a theme is chosen (viewer › Looks › Theme help, v5's color theme help): its description, then
// its legend (ui's Legend, folding to its title, the fold kept per theme: the canvas corner's too), then "Show on
// canvas" (or "Hide on canvas"): `view.legends`, the corner's own toggle.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Legend, type LegendItem, type LegendRamp } from '@molstar/ui/components/legend/legend';
import { Show } from '@molstar/ui/dom';
import type { Ref, StructPlugin } from '@molstar/struct-plugin';
import { legendView } from './looks-model.js';
import { legendsShown, type StructViewerLegendsSpec } from './stage-looks.js';

/** What the help reads: the themes, the settings and the commands. */
type LooksPlugin = Pick<StructPlugin, 'commands' | 'models'>;

/** What a theme's help says: its label, its description, its legend as the Legend draws it. */
export interface ThemeHelpView {
  readonly theme: string;
  readonly label: string;
  readonly description?: string;
  readonly legend?: { items: LegendItem[]; ramps: LegendRamp[] };
}

/**
 * The help of a theme on a structure, with its params; none for an unknown theme or no structure. Its legend is the
 * plugin's one source (`ThemeInfo.legend`, plugin › Themes › Legends): over what `drawn` draws (a representation), else
 * the structure; never the theme's whole table.
 */
export function themeHelp(
  plugin: LooksPlugin,
  theme: string | undefined,
  structure: Ref | undefined,
  params?: object,
  drawn?: readonly Ref[],
): ThemeHelpView | undefined {
  const info = theme ? plugin.models.themes?.catalog.value.find((t) => t.name === theme) : undefined;
  if (!info || structure === undefined) return undefined;
  const target = { structures: [structure], ...(drawn ? { drawn } : {}) };
  const description = info.description(target, params);
  // one color has no legend worth showing (the corner's rule too)
  const legend = info.name === 'uniform' ? undefined : info.legend(target, params);
  return {
    theme: info.name,
    label: info.label,
    ...(description ? { description } : {}),
    ...(legend && legend.items.length ? { legend: legendView(legend) } : {}),
  };
}

const Folds = new WeakMap<object, Map<string, State<boolean>>>();

/** A theme's legend fold, one per theme and plugin: the corner and every help fold it together. */
export function legendFold(plugin: LooksPlugin, theme: string): State<boolean> {
  let map = Folds.get(plugin);
  if (!map) Folds.set(plugin, (map = new Map()));
  let fold = map.get(theme);
  if (!fold) map.set(theme, (fold = new State(false)));
  return fold;
}

export function ThemeHelp(props: {
  plugin: LooksPlugin;
  help: ReadonlyState<ThemeHelpView | undefined>;
  legends?: StructViewerLegendsSpec;
}) {
  const { plugin } = props;
  const shown = legendsShown(plugin, props.legends);
  const canToggle = plugin.commands.get('view.legends') !== undefined;
  return (
    <Show when={props.help}>
      {(h) => (
        <div data-struct-theme-help={h.theme} style="display: grid; gap: var(--msui-space-1);">
          {h.description ? <p class="msui-muted">{h.description}</p> : null}
          {h.legend ? (
            <Legend
              title={h.label}
              items={h.legend.items}
              ramps={h.legend.ramps}
              folded={legendFold(plugin, h.theme)}
            />
          ) : null}
          {h.legend && canToggle ? (
            <Button
              variant="ghost"
              size="xs"
              onClick={() => void plugin.commands.run('view.legends', { show: !shown.value })}
            >
              {derive(shown, (s) => (s ? 'Hide on canvas' : 'Show on canvas'))}
            </Button>
          ) : null}
        </div>
      )}
    </Show>
  );
}
