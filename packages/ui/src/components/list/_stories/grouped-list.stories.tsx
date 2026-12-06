/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The grouped list (list §1–§3): groups that fold under their heads, rows that open a body in place, the selection
// grammar, a long list virtualized with its heads sticking; light and dark.

import { derive } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Note, page, story, ThemePair } from '../../../_stories/support.js';
import { state } from '../../../state.js';
import { GroupedList, type ListGroup } from '../grouped-list.js';

const meta: Meta = { title: 'Components/List/Grouped' };
export default meta;

interface Task {
  readonly id: string;
  readonly title: string;
  readonly owner: string;
}

const Owners = ['Ana', 'Ben', 'Chen', 'Dara', 'Eli'];
const Statuses = ['To do', 'In progress', 'In review', 'Done'];

function tasks(groups: number, per: number): ListGroup<Task>[] {
  return Array.from({ length: groups }, (_, g) => ({
    key: `g${g}`,
    label: groups <= Statuses.length ? Statuses[g] : `Week ${g + 1}`,
    rows: Array.from({ length: per + ((g * 7) % 5) }, (_, i) => ({
      id: `g${g}-${i}`,
      title: `Task ${g * 1000 + i + 1}`,
      owner: Owners[(g + i) % Owners.length],
    })),
  }));
}

function Demo(props: { groups: number; per: number; height: number }) {
  const groups = state<readonly ListGroup<Task>[]>(tasks(props.groups, props.per));
  const selected = state<ReadonlySet<string>>(new Set());
  const hovered = state<string | undefined>(undefined);
  return (
    <div class="msui-surface" style={`width: 320px; height: ${props.height}px; display: flex; flex-direction: column;`}>
      <GroupedList
        groups={groups}
        rowKey={(t) => t.id}
        render={(t) => ({ icon: 'circle', label: t.title, description: t.owner })}
        detail={(t) => (
          <div class="msui-muted">
            {derive(t, (x) => `${x.title}, owned by ${x.owner}`)}. A body opened in place: its own height, measured.
          </div>
        )}
        selection={{
          value: selected,
          set: (keys) => selected.set(new Set(keys)),
          clear: () => selected.set(new Set()),
        }}
        hovered={hovered}
        aria-label="Tasks"
        edge
      />
    </div>
  );
}

/**
 * Four groups: press a head (or ← → on it) to fold it, a row's chevron (or → ←) to open its body, one at a time; click,
 * Shift (a range over the rows shown), Cmd or Ctrl (toggle), Cmd or Ctrl+A, Escape.
 */
export const Grouped: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>Fold a group, open a row, select across groups; light and dark, each its own list.</Note>
        <ThemePair children={() => <Demo groups={4} per={6} height={420} />} />
      </div>
    )),
};

/** Forty groups of two hundred and more: only the window's rows are made; a head sticks while its group scrolls. */
export const Long: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>About 8,000 rows: scroll, fold a group whose head sticks, End and Home from a row.</Note>
        <ThemePair children={() => <Demo groups={40} per={200} height={480} />} />
      </div>
    )),
};
