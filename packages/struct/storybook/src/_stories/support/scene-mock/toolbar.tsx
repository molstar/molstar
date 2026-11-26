/** @jsxImportSource @molstar/ui/dom */

// The retired Scene mock's parts that the mocks not yet replaced still use (Particles, Sequence, State tree, Volume,
// Model Archive); they go with the last of them. The built view is `Viewer/Scene`.
//
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Scene toolbar (views.md, Scene; ux-principles.md 3, a family of commands opens the command menu at its group;
// features.md F-LOOK-1): Preset and Styles open `@molstar/ui`'s command menu filtered to their group, Search shows the
// filter field in the toolbar's place, Component options is a popover of the look defaults (`look.set`).

import { State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CommandManager } from '@molstar/ui/commands/manager';
import type { CommandDefinition } from '@molstar/ui/commands/types';
import { Button } from '@molstar/ui/components/button/button';
import { CommandMenu } from '@molstar/ui/components/command-menu/command-menu';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { Popover } from '@molstar/ui/components/popover/popover';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { Show } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ViewToolbar } from '@molstar/ui/shell/view-frame';
import type { CommandResult, FakeStructPlugin } from '../fake-plugin.js';
import type { SceneCtx } from './context.js';

// --- The look defaults (F-LOOK-1): the popover's form ---

const options = <T extends string>(list: readonly (readonly [T, string])[]) => list as [T, string][];

const materials: ['matte' | 'plastic' | 'glossy' | 'metallic', string][] = [
  ['matte', 'Matte'],
  ['plastic', 'Plastic'],
  ['glossy', 'Glossy'],
  ['metallic', 'Metallic'],
];

export const lookParams = {
  hydrogens: PD.Select(
    'all',
    options([
      ['all', 'Show all'],
      ['none', 'Hide all'],
      ['polar', 'Polar only'],
    ]),
  ),
  quality: PD.Select(
    'auto',
    options([
      ['auto', 'Auto'],
      ['highest', 'Highest'],
      ['higher', 'Higher'],
      ['high', 'High'],
      ['medium', 'Medium'],
      ['low', 'Low'],
      ['lower', 'Lower'],
      ['lowest', 'Lowest'],
    ]),
    { label: 'Visual quality' },
  ),
  ignoreLight: PD.Boolean(false, { label: 'Ignore light' }),
  solidSurface: PD.Boolean(false, { label: 'Solid surface' }),
  material: PD.MappedStatic(
    'plastic',
    {
      matte: PD.Group({ roughness: PD.Numeric(1, { min: 0, max: 1, step: 0.01 }) }),
      plastic: PD.Group({
        roughness: PD.Numeric(0.4, { min: 0, max: 1, step: 0.01 }),
        bumpiness: PD.Numeric(0, { min: 0, max: 1, step: 0.01 }),
      }),
      glossy: PD.Group({
        roughness: PD.Numeric(0.15, { min: 0, max: 1, step: 0.01 }),
        reflectivity: PD.Numeric(0.5, { min: 0, max: 1, step: 0.01 }),
      }),
      metallic: PD.Group({
        roughness: PD.Numeric(0.3, { min: 0, max: 1, step: 0.01 }),
        metalness: PD.Numeric(1, { min: 0, max: 1, step: 0.01 }),
      }),
    },
    { label: 'Material style', options: materials },
  ),
  clip: PD.Group(
    {
      shape: PD.Select(
        'sphere',
        options([
          ['sphere', 'Sphere'],
          ['plane', 'Plane'],
          ['box', 'Box'],
        ]),
      ),
      invert: PD.Boolean(false),
      radius: PD.Numeric(40, { min: 1, max: 200, step: 1 }),
    },
    { label: 'Clip objects' },
  ),
  interactions: PD.Group(
    {
      hydrogenBonds: PD.Boolean(true, { label: 'Hydrogen bonds' }),
      saltBridges: PD.Boolean(true, { label: 'Salt bridges' }),
      hydrophobic: PD.Boolean(false),
      distanceCutoff: PD.Numeric(3.5, { min: 2, max: 8, step: 0.1 }, { label: 'Distance cut-off' }),
    },
    { label: 'Non-covalent interactions' },
  ),
  interior: PD.Group(
    {
      color: PD.Color(0x808080 as never),
      substance: PD.Numeric(0, { min: 0, max: 1, step: 0.01 }),
      transparency: PD.Numeric(0.2, { min: 0, max: 1, step: 0.01 }),
    },
    { label: 'Interior' },
  ),
  animation: PD.Group(
    {
      mode: PD.Select(
        'off',
        options([
          ['off', 'Off'],
          ['spin', 'Spin'],
          ['rock', 'Rock'],
        ]),
      ),
      speed: PD.Numeric(1, { min: 0.1, max: 10, step: 0.1 }),
    },
    { label: 'Animation' },
  ),
};

/** The look defaults the popover edits: the plugin's `look` state in the mock (`look.set` merges the changed keys). */
export const lookState = new WeakMap<FakeStructPlugin, State<Record<string, unknown>>>();

/** Registers `look.set` and the toolbar's family commands on the stand-in plugin. */
export function registerLook(plugin: FakeStructPlugin) {
  const look = new State<Record<string, unknown>>(PD.getDefaultValues(lookParams) as never);
  lookState.set(plugin, look);
  plugin.register('look.set', (a: { values: Record<string, unknown> }): CommandResult => {
    look.set({ ...look.value, ...a.values });
    return { ok: true, changed: true };
  });
  // The stage pane's own name (the StagePane mock): a row of an extension opens its view with it.
  plugin.register('stage-pane.open', () => ({ ok: true, changed: true }) as CommandResult);
  plugin.register('structure.apply-style', () => ({ ok: true, changed: true }) as CommandResult);
}

// --- The command menu over the family's commands ---

interface Item {
  id: string;
  /** The engine preset it stands for (the mock's `structure.apply-preset` knows these). */
  preset?: string;
  title: string;
  icon?: IconName;
  group: string;
}

const presetItems: Item[] = [
  { id: 'default', preset: 'auto', title: 'Default', icon: 'sparkles', group: 'preset' },
  { id: 'cartoon-only', preset: 'polymer-cartoon', title: 'Cartoon only', icon: 'cartoon', group: 'preset' },
  { id: 'ligand-focus', preset: 'atomic-detail', title: 'Ligand focus', icon: 'ligand', group: 'preset' },
  { id: 'surfaces', preset: 'molecular-surface', title: 'Surfaces', icon: 'surface', group: 'preset' },
  { id: 'membrane', preset: 'ext:anvil-membrane', title: 'Membrane', icon: 'layers', group: 'preset' },
  { id: 'quality-highest', preset: 'illustrative', title: 'Highest', group: 'preset.quality' },
  { id: 'quality-balanced', preset: 'auto', title: 'Balanced', group: 'preset.quality' },
  { id: 'quality-fastest', preset: 'auto', title: 'Fastest', group: 'preset.quality' },
];
const styleItems: Item[] = ['illustrative', 'glossy', 'plastic', 'flat', 'outline'].map((s) => ({
  id: s,
  title: s.charAt(0).toUpperCase() + s.slice(1),
  group: 'styles',
}));

function familyManager(plugin: FakeStructPlugin) {
  const structure = () => plugin.models.scene.value.find((n) => n.kind === 'structure')?.id;
  const context = new State({});
  const manager = new CommandManager<object>({
    context: context.asReadonly,
    formats: {} as never,
    preview: { set: () => {}, clear: () => {} },
  });
  manager.registerGroups([
    { id: 'preset', title: 'Preset', icon: 'sparkles' },
    { id: 'preset.quality', title: 'Quality', parent: 'preset' },
    { id: 'styles', title: 'Styles', icon: 'paintbrush' },
  ]);
  const run = (id: string, args: Record<string, unknown>) => {
    const r = plugin.commands.run(id, { node: structure(), ...args });
    if (!r.ok) throw Object.assign(new Error(r.message), { hint: r.hint });
    return { message: `${id} done.`, undoable: true };
  };
  const defs: CommandDefinition<object>[] = [
    ...presetItems.map(
      (p): CommandDefinition<object> => ({
        id: `structure.apply-preset:${p.id}`,
        title: p.title,
        category: 'Preset',
        icon: p.icon,
        group: p.group,
        run: () => run('structure.apply-preset', { preset: p.preset, mode: 'replace' }),
      }),
    ),
    ...styleItems.map(
      (s): CommandDefinition<object> => ({
        id: `structure.apply-style:${s.id}`,
        title: s.title,
        category: 'Styles',
        icon: 'paintbrush',
        group: s.group,
        run: () => run('structure.apply-style', { style: s.id }),
      }),
    ),
  ];
  defs.push({
    id: 'stage-pane.open',
    title: 'Open the PAE plot',
    category: 'View',
    icon: 'chart-gantt',
    when: () =>
      plugin.models.scene.value.find((n) => n.id === 'x-pae')?.state === 'ok'
        ? true
        : 'The PAE is still being fetched.',
    run: () => run('stage-pane.open', { id: 'pae' }),
  });
  manager.register(defs);
  return manager;
}

/** The toolbar and what it opens: the command menu (over the panel) and the popover. */
export function SceneToolbar(props: { ctx: SceneCtx }) {
  const { ctx } = props;
  const manager = familyManager(ctx.plugin);
  const menu = new State<string | undefined>(undefined);
  const searching = new State(false);
  const anchor = new State<HTMLElement | undefined>(undefined);
  const look = lookState.get(ctx.plugin)!;
  const form = new ParamsFormModel(lookParams, look.value as never, {
    onChange: (next, changed) =>
      ctx.run('look.set', { values: { [changed]: (next as Record<string, unknown>)[changed] } }),
  });
  const closeSearch = () => {
    ctx.query.set('');
    searching.set(false);
  };
  return (
    <>
      <Show
        when={searching}
        fallback={() => (
          <ViewToolbar label="Scene">
            <Button
              variant="ghost"
              size="sm"
              icon={<Icon name="sparkles" />}
              onClick={() => menu.set('preset')}
              aria-haspopup="dialog"
            >
              Preset
            </Button>
            <Button
              variant="ghost"
              size="sm"
              icon={<Icon name="paintbrush" />}
              onClick={() => menu.set('styles')}
              aria-haspopup="dialog"
            >
              Styles
            </Button>
            <span style="flex: 1;" />
            <Button
              variant="ghost"
              size="sm"
              icon={<Icon name="search" />}
              title="Search"
              onClick={() => searching.set(true)}
            />
            <Button
              variant="ghost"
              size="sm"
              icon={<Icon name="settings" />}
              title="Component options"
              onClick={(e) => {
                const el = e.currentTarget as HTMLElement;
                anchor.set(anchor.value ? undefined : el);
              }}
            />
          </ViewToolbar>
        )}
      >
        {() => {
          // The search is the toolbar's own child (styles §8.2); focus and the empty-field Escape are on the bar.
          const bar = (
            <ViewToolbar label="Search the scene">
              <TextInput
                search
                value={ctx.query}
                onInput={(v) => ctx.query.set(v)}
                placeholder="Search the scene"
                aria-label="Search the scene"
              />
              <Button variant="ghost" size="sm" icon={<Icon name="x" />} title="Close search" onClick={closeSearch} />
            </ViewToolbar>
          ) as HTMLElement;
          bar.addEventListener('keydown', (e) => e.key === 'Escape' && !ctx.query.value && closeSearch());
          queueMicrotask(() => bar.querySelector('input')?.focus());
          return bar;
        }}
      </Show>
      <Show when={anchor}>
        {(a) => (
          <Popover
            anchor={a}
            column={a.closest<HTMLElement>('[data-scene-panel]')}
            onClose={() => anchor.set(undefined)}
            aria-label="Component options"
          >
            <ParamsForm form={form} />
          </Popover>
        )}
      </Show>
      <Show when={menu}>
        {(group) => <CommandMenu manager={manager} group={group} onClose={() => menu.set(undefined)} />}
      </Show>
    </>
  );
}
