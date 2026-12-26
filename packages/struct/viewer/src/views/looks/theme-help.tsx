/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A theme's help where a theme is chosen (viewer › Looks › Theme help, v5's color theme help): its description, then
// its legend over what is drawn (the plugin's one source), then "Show on canvas" (or "Hide on canvas"). In Color by's
// form: ui's Legend, folding to its title (the fold kept per theme: the canvas corner's too), the toggle `view.legends`.
// In a representation's full form: under its Color theme row (ui's param help, `representationThemeHelp`), the toggle
// that representation's legend (`representation.set-legend`).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Legend, type LegendItem, type LegendRamp } from '@molstar/ui/components/legend/legend';
import type { HostHelp, ParamHelp } from '@molstar/ui/forms/params/help';
import type { Legend as MolLegend } from '@molstar/core/util/legend';
import type { Legend as ThemeLegend } from '@molstar/struct-plugin/features/look/themes';
import { Show } from '@molstar/ui/dom';
import type { Ref, StructPlugin } from '@molstar/struct-plugin';
import { legendView } from './looks-model.js';
import { legendsShown, type StructViewerLegendsSpec } from './legends-shown.js';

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
              onClick={() => void plugin.commands.run('view.legends', { show: !shown.value }, { origin: 'person' })}
            >
              {derive(shown, (s) => (s ? 'Hide on canvas' : 'Show on canvas'))}
            </Button>
          ) : null}
        </div>
      )}
    </Show>
  );
}

/** The plugin's legend as a Mol* one (ui's param help draws that): a table's entries, a gradient's colors and ends. */
function molLegend(l: ThemeLegend): MolLegend {
  if (l.kind === 'categorical') return { kind: 'table-legend', table: l.items.map((i) => [i.label, i.color as never]) };
  return {
    kind: 'scale-legend',
    minLabel: l.items[0]?.label ?? '',
    maxLabel: l.items.at(-1)?.label ?? '',
    colors: l.items.map((i) => i.color as never),
  };
}

type Run = (id: string, args?: object) => Promise<unknown>;

/**
 * A representation's legend shown or hidden on the canvas (`representation.set-legend`), by itself: the others stay as
 * they are, off while `view.legends` is off.
 */
export async function showRepresentationLegend(run: Run, ref: Ref, show: boolean): Promise<void> {
  await run('representation.set-legend', { ref, show });
}

/** Whether a representation's legend shows on the canvas: by itself, or with every legend and not hidden. */
export function representationLegendShown(plugin: LooksPlugin, ref: Ref): ReadonlyState<boolean> {
  const menu = plugin.models.lookMenu;
  if (!menu) return legendsShown(plugin);
  return derive(
    [legendsShown(plugin), menu.hiddenLegends, menu.shownLegends],
    (all, hidden, own) => own.has(ref) || (all && !hidden.has(ref)),
  );
}

/**
 * A representation's Color theme help in its full form (ui's param help, under the Color theme row): for the chosen
 * theme, its description, its legend over what the representation draws, and "Show on canvas" or "Hide on canvas"
 * (that representation's legend). None for a theme with neither (uniform has no legend). Read again when the value
 * changes and after each change of the engine's data (`lookMenu.legends` follows it: a component edited, a structure
 * replaced), its structure looked up each time.
 */
export function representationThemeHelp(plugin: LooksPlugin, ref: Ref, run: Run): HostHelp {
  const shown = representationLegendShown(plugin, ref);
  // none where the page shows no legends (its frame's piece left out)
  const canToggle = ['representation.set-legend', 'view.legends'].every((id) => plugin.commands.get(id) !== undefined);
  // one toggle for the row's life: the help's equality keeps it
  const more = () => (
    <div data-struct-legend-toggle="">
      <Button variant="ghost" size="xs" onClick={() => void showRepresentationLegend(run, ref, !shown.value)}>
        {derive(shown, (s) => (s ? 'Hide on canvas' : 'Show on canvas'))}
      </Button>
    </div>
  );
  const data = plugin.models.lookMenu?.legends;
  const help = (value: { name?: string; params?: object } | undefined): ParamHelp | undefined => {
    const info = value?.name ? plugin.models.themes?.catalog.value.find((t) => t.name === value.name) : undefined;
    const structure = plugin.models.scene.structureOf(ref);
    if (!info || structure === undefined) return undefined;
    const target = { structures: [structure], drawn: [ref] };
    const description = info.description(target, value?.params);
    const legend = info.name === 'uniform' ? undefined : info.legend(target, value?.params);
    const has = legend && legend.items.length > 0;
    if (!description && !has) return undefined;
    return {
      ...(description ? { description } : {}),
      ...(has ? { legend: molLegend(legend), ...(canToggle ? { more } : {}) } : {}),
    };
  };
  return (value) => (data ? derive([value, data], (v) => help(v)) : derive(value, help));
}
