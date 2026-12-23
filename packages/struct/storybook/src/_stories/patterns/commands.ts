/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The commands the patterns open the command menu at (a toolbar's labelled button opens it filtered to its group:
// the ux-principles design 3), and the params of the popover the toolbar's options button opens. Stand-ins: they run nothing.

import { State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CommandManager } from '@molstar/ui/commands/manager';
import type { CommandDefinition } from '@molstar/ui/commands/types';
import type { IconName } from '@molstar/ui/components/icon/icon';
import { paramField } from '@molstar/ui/forms/param-fields';

const presets: { id: string; title: string; icon?: IconName; group: string }[] = [
  { id: 'default', title: 'Default', icon: 'sparkles', group: 'preset' },
  { id: 'cartoon-only', title: 'Cartoon only', icon: 'cartoon', group: 'preset' },
  { id: 'ligand-focus', title: 'Ligand focus', icon: 'ligand', group: 'preset' },
  { id: 'surfaces', title: 'Surfaces', icon: 'surface', group: 'preset' },
  { id: 'membrane', title: 'Membrane', icon: 'layers', group: 'preset' },
  { id: 'quality-highest', title: 'Highest', group: 'preset.quality' },
  { id: 'quality-balanced', title: 'Balanced', group: 'preset.quality' },
  { id: 'quality-fastest', title: 'Fastest', group: 'preset.quality' },
];

/** A command manager with a Preset family (and its Quality subgroup) and a few commands outside it. */
export function patternCommands(): CommandManager<object> {
  const manager = new CommandManager<object>({
    readParam: paramField,
    context: new State({}).asReadonly,
    formats: {} as never,
    preview: { set: () => {}, clear: () => {} },
  });
  manager.registerGroups([
    { id: 'preset', title: 'Preset', icon: 'sparkles' },
    { id: 'preset.quality', title: 'Quality', parent: 'preset' },
  ]);
  const done = (title: string) => () => ({ message: `${title} applied.`, undoable: true });
  const defs: CommandDefinition<object>[] = [
    ...presets.map(
      (p): CommandDefinition<object> => ({
        id: `structure.apply-preset:${p.id}`,
        title: p.title,
        category: 'Preset',
        icon: p.icon,
        group: p.group,
        when: p.id === 'membrane' ? () => 'No membrane region in this structure.' : undefined,
        run: done(p.title),
      }),
    ),
    { id: 'focus.set', title: 'Focus the selection', category: 'Camera', icon: 'focus', run: done('Focus') },
    { id: 'camera.reset', title: 'Reset the camera', category: 'Camera', icon: 'rotate-ccw', run: done('Reset') },
  ];
  manager.register(defs);
  return manager;
}

/** The toolbar's options (the popover from its gear): a few look defaults, one group. */
export const optionsParams = {
  hydrogens: PD.Select('all', [
    ['all', 'Show all'],
    ['polar', 'Polar only'],
    ['none', 'Hide all'],
  ] as [string, string][]),
  quality: PD.Select(
    'auto',
    [
      ['auto', 'Auto'],
      ['high', 'High'],
      ['medium', 'Medium'],
      ['low', 'Low'],
    ] as [string, string][],
    { label: 'Visual quality' },
  ),
  ignoreLight: PD.Boolean(false, { label: 'Ignore light' }),
  interior: PD.Group(
    {
      color: PD.Color(0x808080 as never),
      transparency: PD.Numeric(20, { min: 0, max: 100, step: 1 }),
    },
    { label: 'Interior' },
  ),
};

/** The units of the options' numbers (styles §5, numbers by place). */
export const optionsUnits = { transparency: '%' };
