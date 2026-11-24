/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection bar's command menu (ux-principles.md §3, "A family of commands opens the command menu at its group"):
// `@molstar/ui`'s real command manager with the Color and Show as groups, their commands running the mock's own
// (`representation.add-layer`, `representation.set`) with the selection as the target.

import { derive } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CommandManager } from '@molstar/ui/commands/manager';
import type { CommandDefinition, CommandResult } from '@molstar/ui/commands/types';
import type { CommandFormView } from '@molstar/ui/components/command-menu/types';
import { Swatches } from '@molstar/ui/components/swatches/swatches';
import type { SelectionMock } from './selection-mock.js';
import { swatchNames, swatches, themeNames } from './selection-mock.js';

interface Ctx {
  empty: boolean;
}

/** The color field: the eight colors as painted swatches in place of the choices list. */
export const colorForm: CommandFormView = {
  fields: ['color'],
  render: (p) => (
    <div class="msui-block">
      <Swatches
        aria-label="Color"
        options={swatches.map((c, i) => ({ value: c, label: swatchNames[i], colors: [c] }))}
        value={derive(p.invocation.state, (s) => (s.values.color === undefined ? undefined : String(s.values.color)))}
        onChange={(v) => p.invocation.set('color', v)}
      />
    </div>
  ),
};

const kinds = [
  ['cartoon', 'Cartoon'],
  ['ball-and-stick', 'Ball & stick'],
  ['spacefill', 'Spacefill'],
  ['molecular-surface', 'Surface'],
] as const;

export function selectionCommands(m: SelectionMock) {
  const run = (id: string, args: object): CommandResult => {
    const r = m.run(id, m.selArgs(args));
    if (!r.ok) throw new Error(r.message);
    return { message: String(r.value ?? 'Done'), undoable: true };
  };
  const when = (ctx: Ctx): true | string => (ctx.empty ? 'Select something first' : true);
  // The target is the selection, preset and not a field of the sentence.
  const target = () => PD.Text('selection', { isHidden: true, label: 'Target' });
  const defs: CommandDefinition<Ctx>[] = [
    {
      id: 'representation.color',
      title: 'Color',
      category: 'Color',
      icon: 'palette',
      group: 'color',
      when,
      params: () => ({
        target: target(),
        color: PD.Select(
          swatches[0],
          swatches.map((c, i) => [c, swatchNames[i]] as [string, string]),
        ),
      }),
      action: 'Color',
      run: (a) => run('representation.add-layer', { kind: 'color', color: a.color }),
    },
    {
      id: 'representation.color-by',
      title: 'Color by',
      category: 'Color',
      icon: 'palette',
      group: 'color',
      when,
      params: () => ({
        target: target(),
        theme: PD.Select(
          'chain-id',
          Object.entries(themeNames).map(([k, n]) => [k, n] as [string, string]),
        ),
      }),
      fields: { theme: { before: 'by' } },
      action: 'Color',
      run: (a) => run('representation.add-layer', { kind: 'color', theme: a.theme }),
    },
    {
      id: 'representation.set',
      title: 'Show as',
      category: 'Show as',
      icon: 'box',
      group: 'show',
      when,
      params: () => ({
        target: target(),
        type: PD.Select(
          'cartoon',
          kinds.map(([v, l]) => [v, l] as [string, string]),
        ),
      }),
      fields: { type: { before: 'as' } },
      action: 'Show',
      run: (a) => run('representation.set', { type: a.type }),
    },
  ];
  const manager = new CommandManager<Ctx>({
    context: derive(m.summary, (s): Ctx => ({ empty: s.empty })),
    formats: { get: () => undefined },
    preview: { set: () => {}, clear: () => {} },
  });
  manager.registerGroups([
    { id: 'color', title: 'Color', icon: 'palette' },
    { id: 'show', title: 'Show as', icon: 'box' },
  ]);
  manager.register(defs);
  return manager;
}
