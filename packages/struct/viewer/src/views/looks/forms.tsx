/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Styles group's own forms (viewer › Looks): Color by as painted tiles (every theme of the engine, by category,
// "Applies to some" last, the picked theme's help under them (description and legend); its params in the Options fold), and the palette as
// painted tiles with a custom list. Each writes through the invocation, so the run, the preview and `check` see it.
// A style layer (`representation.add-layer`) lists the layers already applied under its sentence, as ui's layer list.

import { derive, State } from '@molstar/core/reactive';
import { LayerList } from '../../parts/layer-row/layer-row.js';
import type { CommandFormView, CommandViewProps } from '@molstar/ui/commands/command-menu/types';
import { Swatches } from '@molstar/ui/components/swatches/swatches';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { For, onCleanup, Show } from '@molstar/ui/dom';
import { type Ref, sceneDisplayLabels, type StructPlugin } from '@molstar/struct-plugin';
import { StructLayerList } from './layer-list.js';
import { carbonParams, Palettes, paletteTile, readPalette, ThemeTilesModel, tileKey } from './looks-model.js';
import { ThemeHelp, themeHelp } from './theme-help.js';

/** The plugin's models and commands, as the menu's manager holds them (its context's models; itself the commands). */
const pluginOf = (props: CommandViewProps): Pick<StructPlugin, 'models' | 'commands'> | undefined => {
  const models = (props.manager.context.value as { models?: StructPlugin['models'] }).models;
  return models && { models, commands: props.manager as unknown as StructPlugin['commands'] };
};

/**
 * Color by (`representation.color-by`): the themes as tiles painted on this structure, then the picked one's help (its
 * description and legend, `ThemeHelp`).
 */
export const ColorByForm: CommandFormView = {
  fields: ['theme'],
  render: (props) => {
    const plugin = pluginOf(props);
    if (!plugin?.models.themes) return null;
    const model = new ThemeTilesModel(plugin);
    void model.loadAll();
    onCleanup(() => model.dispose());
    const theme = derive(props.invocation.state, (s) =>
      typeof s.values.theme === 'string' ? s.values.theme : undefined,
    );
    // the picked tile: the theme's, or a variant's by its params (element symbol's carbon colors)
    const picked = derive(props.invocation.state, (s) =>
      tileKey(typeof s.values.theme === 'string' ? s.values.theme : undefined, s.values.params),
    );
    const pick = (key: string) => {
      const tile = model.groups.value.flatMap((g) => g.tiles).find((t) => t.name === key);
      if (!tile) return;
      props.invocation.set('theme', tile.theme, { stay: true });
      if (tile.params || tile.theme === 'element-symbol')
        props.invocation.set('params', tile.params ?? carbonParams('chain-id'), { stay: true });
    };
    const help = derive(theme, (t) => themeHelp(plugin, t, model.structure));
    return (
      <div class="msui-block" data-theme-tiles="" style="display: grid; gap: var(--msui-space-2);">
        <For each={model.groups} by={(g) => g.title}>
          {(g) => (
            <Swatches
              label={g.title}
              options={g.tiles.map((t) => ({
                value: t.name,
                label: t.needs ? `${t.label} (needs ${t.needs})` : t.label,
                colors: t.colors,
                ...(t.bands ? { bands: true } : {}),
              }))}
              value={picked}
              onChange={pick}
            />
          )}
        </For>
        <ThemeHelp plugin={plugin} help={help} />
      </div>
    );
  },
};

/** Set palette (`representation.set-palette`): the named palettes painted from their colors, and a custom list. */
export const PaletteForm: CommandFormView = {
  fields: ['palette'],
  render: (props) => {
    const value = derive(props.invocation.state, (s) =>
      Array.isArray(s.values.palette) ? 'custom' : s.values.palette,
    );
    const custom = new State('');
    const options = [
      ...Palettes.map((p) => ({ value: p.id as string, label: p.label, colors: paletteTile(p.id) })),
      { value: 'custom', label: 'Custom', colors: ['#ffffff', '#c9cdd3', '#262626'] },
    ];
    const setCustom = (text: string) => {
      custom.set(text);
      const colors = readPalette(text);
      props.invocation.set('palette', colors, { stay: true });
    };
    return (
      <div class="msui-block" data-palette-form="" style="display: grid; gap: var(--msui-space-2);">
        <Swatches
          label="Palette"
          options={options}
          value={value as never}
          onChange={(v: string) =>
            v === 'custom' ? setCustom(custom.value) : props.invocation.set('palette', v, { stay: true })
          }
        />
        <Show when={derive(value, (v) => v === 'custom')}>
          {() => (
            <TextInput
              size="sm"
              aria-label="Custom palette colors"
              placeholder="#4e79a7, #f28e2b, teal…"
              value={custom}
              onInput={setCustom}
            />
          )}
        </Show>
      </div>
    );
  },
};

/**
 * A style layer (`representation.add-layer`): under its sentence, the layers the current structures already have, as
 * ui's layer list (`StructLayerList`: edit in place, drag or the grip's arrows to reorder, Remove, Clear all), each
 * through its layer command. Nothing when none is applied.
 */
export const AddLayerForm: CommandFormView = {
  render: (props) => {
    const plugin = pluginOf(props);
    const scene = plugin?.models.scene;
    if (!plugin?.models.looks || !scene) return null;
    const labels = derive(scene.roots, (roots) => sceneDisplayLabels(roots));
    const label = (ref: Ref) => labels.value.get(ref) ?? scene.get(ref)?.label ?? ref;
    const list = new StructLayerList(plugin, scene.current, label, {
      run: (id, args) => props.manager.run(id, args, { origin: 'person' }),
      clear: (structures) =>
        props.manager.group(
          'Clear the parts’ styles',
          async (scope) => {
            for (const structure of structures) {
              const r = await scope.run('representation.clear-layers', { structure });
              if (!r.ok) throw new Error(r.message);
            }
          },
          undefined,
          { origin: 'person' },
        ),
    });
    onCleanup(() => list.dispose());
    return (
      <Show when={derive(list.layers, (l) => (l.length ? l : undefined))}>
        {() => <LayerList model={list.model} />}
      </Show>
    );
  },
};
