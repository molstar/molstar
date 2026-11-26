/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The commands' own forms the viewer brings (viewer › Command menu › Own forms): Show as with its type strip, Color by
// with the themes by category. Each draws its field's choices (the sentence lists none for it while it is active) and
// writes through the invocation, so the run, the preview and `check` see it; every other param of the type or the
// theme (v5's, all of them) stays in the Options fold.

import { derive } from '@molstar/core/reactive';
import type { CommandFormView, CommandViewProps } from '@molstar/ui/components/command-menu/types';
import { type ChoiceColumns, Choices } from '@molstar/ui/components/choices/choices';
import type { IconName } from '@molstar/ui/components/icon/icon';
import { For } from '@molstar/ui/dom';

/** The strip's columns: two when narrow, four from 360 px (the menu's narrow width). */
export const FormColumns: ChoiceColumns = [
  [0, 2],
  [360, 4],
];

/** The common types, as the strip shows them; another registered type is typed into the field. */
const Types: readonly (readonly [id: string, label: string, icon: IconName])[] = [
  ['cartoon', 'Cartoon', 'cartoon'],
  ['ball-and-stick', 'Ball & stick', 'ball-and-stick'],
  ['spacefill', 'Spacefill', 'spacefill'],
  ['molecular-surface', 'Surface', 'surface'],
];

/** The value of a field of the open sentence, as a state (the strip's checked choice). */
const valueOf = (props: CommandViewProps, field: string) =>
  derive(props.invocation.state, (s) => {
    const v = s.values[field];
    return typeof v === 'string' ? v : undefined;
  });

/** Show as (`representation.set`): the type strip. */
export const ShowAsForm: CommandFormView = {
  fields: ['type'],
  render: (props) => (
    <Choices
      label="Type"
      columns={FormColumns}
      choices={Types.map(([id, label, icon]) => ({ id, label, icon }))}
      active={valueOf(props, 'type')}
      onPick={(id) => props.invocation.set('type', id, { stay: true })}
    />
  ),
};

interface ThemeInfo {
  readonly name: string;
  readonly label: string;
  readonly category: string;
}

/** Color by (`representation.color-by`): the plugin's color themes by category, one strip each. */
export const ColorByForm: CommandFormView = {
  fields: ['theme'],
  render: (props) => {
    const themes = (
      props.manager.context.value as { models?: { themes?: { catalog: { value: readonly ThemeInfo[] } } } }
    ).models?.themes?.catalog.value;
    const byCategory = new Map<string, ThemeInfo[]>();
    for (const t of themes ?? []) {
      const list = byCategory.get(t.category) ?? [];
      list.push(t);
      byCategory.set(t.category, list);
    }
    const active = valueOf(props, 'theme');
    return (
      <For each={[...byCategory]}>
        {([category, list]) => (
          <Choices
            label={category || 'Themes'}
            columns={FormColumns}
            choices={list.map((t) => ({ id: t.name, label: t.label }))}
            active={active}
            onPick={(id) => props.invocation.set('theme', id, { stay: true })}
          />
        )}
      </For>
    );
  },
};

/** The viewer's own forms by command id (`viewerSpec.menu.forms`' default). */
export function DefaultMenuForms(): Record<string, CommandFormView> {
  return { 'representation.set': ShowAsForm, 'representation.color-by': ColorByForm };
}
