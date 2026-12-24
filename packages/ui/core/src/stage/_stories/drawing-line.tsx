/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { MenuItem } from '../../components/context-menu/context-menu.js';
import type { LineBlock, LineItem } from '../../components/item-line/item-line.js';
import type { ToolbarItem } from '../../components/toolbar/toolbar.js';
import { type Items, itemsOf } from '../../contribution-list.js';
import type { ToolChipProps } from '../stage.js';
import type { StageModel } from '../stage-model.js';
import { chipItem, type LineSubject, subjectItem, ToolbarLine } from '../toolbar-line.js';

// A drawing app's line (stage §3.2), for the stories and the tests: what the app has (its tools, what a tool left the
// person in, the selection, the tool's fields, its view) written as one list of items. The order in which they yield is
// their priorities: the fields, the view, the selection, the tools, at last the activity's words.

export const Priority = { field: 10, view: 20, selection: 25, tools: 30, activity: 40 } as const;

/** A tool: the action's words; what it does is the app's `onTool`. */
export type Tool = Pick<ToolbarItem, 'id' | 'icon' | 'menu' | 'badge' | 'caption'> & {
  readonly label: string | ReadonlyState<string>;
  readonly reason?: string;
};
export interface ToolGroup {
  readonly id: string;
  readonly label: string;
  readonly tools: readonly Tool[];
}
export interface Field {
  readonly id: string;
  readonly width: number;
  view(): Node;
  row(): MenuItem;
}
export type ViewButton = ToolbarItem & { readonly priority?: number };

export interface DrawingLineProps {
  stage: StageModel;
  tools?: Items<Tool | ToolGroup>;
  tool?: ReadonlyState<string | undefined>;
  onTool?(id: string): void;
  activity?: { readonly when: ReadonlyState<boolean>; readonly items: readonly ToolbarItem[]; readonly label?: string };
  subject?: LineSubject;
  subjectPriority?: number;
  fields?: Items<Field>;
  view?: Items<ViewButton>;
  /** Rows of the View menu alone. */
  viewRows?: Items<MenuItem>;
  chip?: ToolChipProps;
  /** Below this width the view is one menu. */
  viewMenuBelow?: number;
  width?: ReadonlyState<number>;
}

export const DrawingBlocks: readonly LineBlock[] = [
  { id: 'tools', label: 'Tools' },
  { id: 'activity', label: 'Activity' },
  {
    id: 'options',
    label: 'Options',
    menu: { label: (n) => (n === 1 ? '1 more option' : `${n} more options`) },
  },
  { id: 'chip' },
  { id: 'view', label: 'View', menu: { icon: 'eye', label: 'View', caption: 'View' }, rest: true, end: true },
];

/** `make` once an object: an item that stays is the same item, so its button is. */
function once<T extends object>(make: (from: T, group?: ToolGroup) => LineItem) {
  const made = new WeakMap<T, LineItem>();
  return (from: T, group?: ToolGroup) => {
    let item = made.get(from);
    if (!item) made.set(from, (item = make(from, group)));
    return item;
  };
}

/** The app's line as one list. */
export function drawingItems(p: Omit<DrawingLineProps, 'stage' | 'width'>): ReadonlyState<readonly LineItem[]> {
  const on = p.tool ?? new State<string | undefined>(undefined);
  const below = p.viewMenuBelow ?? 800;
  const tool = once<Tool>((t, group) => ({
    ...t,
    block: 'tools',
    ...(group ? { group: { id: group.id, label: group.label } } : {}),
    priority: Priority.tools,
    forms: ['full', 'menu'],
    together: 'tools',
    keep: 'on',
    choice: true,
    on: derive(on, (id) => id === t.id),
    run: () => p.onTool?.(t.id),
  }));
  const field = once<Field>((f) => ({ ...f, block: 'options', priority: Priority.field }));
  const view = once<ViewButton>((v) => ({
    ...v,
    block: 'view',
    priority: v.priority ?? Priority.view,
    // one with a priority of its own is placed by that alone
    ...(v.priority === undefined ? { menuBelow: below } : {}),
  }));
  const row = once<MenuItem>((r) => ({ id: r.id, block: 'view', group: { id: 'rows' }, row: () => r }));
  const activity = (p.activity?.items ?? []).map(
    (a): LineItem => ({
      ...a,
      block: 'activity',
      priority: Priority.activity,
      forms: ['full', 'icon'],
      together: 'activity',
      keep: true,
      visible: p.activity!.when,
    }),
  );
  const subject = p.subject
    ? [subjectItem(p.subject, { block: 'options', priority: p.subjectPriority ?? Priority.selection })]
    : [];
  const chip = p.chip ? [chipItem(p.chip)] : [];
  return derive(
    [itemsOf(p.tools), itemsOf(p.fields), itemsOf(p.view), itemsOf(p.viewRows)],
    (tools, fields, views, rows) => [
      ...tools.flatMap((t, i) => {
        if ('tools' in t) return t.tools.map((x) => tool(x, t));
        // loose tools between groups are a group of their own
        const before = tools[i - 1];
        const mixed = tools.some((x) => 'tools' in x);
        return [
          tool(t, mixed && (!before || 'tools' in before) ? { id: `loose${i}`, label: 'Tools', tools: [] } : undefined),
        ];
      }),
      ...activity,
      ...subject,
      ...fields.map((f) => field(f)),
      ...chip,
      ...views.map((v) => view(v)),
      ...rows.map((r) => row(r)),
    ],
  );
}

export function DrawingLine(props: DrawingLineProps) {
  const label = props.activity?.label;
  return (
    <ToolbarLine
      stage={props.stage}
      items={drawingItems(props)}
      blocks={label ? DrawingBlocks.map((b) => (b.id === 'activity' ? { ...b, label } : b)) : DrawingBlocks}
      menu={{ icon: 'sliders-horizontal', label: 'Tools and options', at: 'start' }}
      {...(props.width ? { width: props.width } : {})}
    />
  );
}
