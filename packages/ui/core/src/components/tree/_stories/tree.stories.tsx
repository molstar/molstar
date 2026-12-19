/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Note, page, story, ThemePair } from '../../../_stories/support.js';
import { ListSelection } from '../../../selection/list-selection.js';
import { state } from '../../../state.js';
import { Button } from '../../button/button.js';
import { openContextMenu } from '../../context-menu/context-menu.js';
import { Icon } from '../../icon/icon.js';
import { flattenTree, keepRows } from '../../virtual-list/virtual-list.js';
import { cascadeShown, paintToggles, Tree, type TreeDropWhere } from '../tree.js';

const meta: Meta = { title: 'Components/Tree' };
export default meta;

interface Node {
  readonly id: string;
  readonly label: string;
  readonly kids?: readonly Node[];
}

interface Row {
  readonly id: string;
  readonly node: Node;
  readonly depth: number;
  readonly place: readonly [number, number];
}

const strands = (prefix: string, n: number): Node[] =>
  Array.from({ length: n }, (_, i) => ({
    id: `${prefix}-${i}`,
    label: `Strand ${String.fromCharCode(65 + i)}`,
    kids: [
      { id: `${prefix}-${i}-poly`, label: 'Body' },
      { id: `${prefix}-${i}-lig`, label: 'Clusters' },
      { id: `${prefix}-${i}-wat`, label: 'Haze' },
    ],
  }));

const roots: readonly Node[] = [
  { id: 's-102', label: 'S-102', kids: [{ id: 's-102-model', label: 'Model 1', kids: strands('s-102', 3) }] },
  {
    id: 's-103',
    label: 'S-103',
    kids: [{ id: 's-103-model', label: 'Model 1', kids: strands('s-103', 4) }],
  },
  { id: 'big', label: 'Many beads', kids: strands('big', 26) },
  { id: 'note', label: 'A measurement' },
];

function Demo() {
  const expanded = state<ReadonlySet<string>>(new Set(['s-102', 's-102-model']));
  const picked = state<ReadonlySet<string>>(new Set());
  const selection = new ListSelection<string>({
    port: { value: picked, set: (keys) => picked.set(new Set(keys)), clear: () => picked.set(new Set()) },
    rows: () => rows.value.map((r) => r.id),
  });
  const hidden = state<ReadonlySet<string>>(new Set());
  const keep = keepRows<Row>(
    (r) => r.id,
    (a, b) => a.depth === b.depth && a.place[0] === b.place[0] && a.place[1] === b.place[1],
  );
  const rows = derive(expanded, (open) =>
    keep(
      flattenTree(
        roots,
        (n) => n.kids,
        (n) => open.has(n.id),
      ).map((f) => ({ id: f.node.id, node: f.node, depth: f.depth, place: [f.posinset, f.setsize] as const })),
    ),
  );
  const all = () => {
    const ids = new Set<string>();
    const walk = (ns: readonly Node[]) => {
      for (const n of ns) if (n.kids) ids.add(n.id), walk(n.kids);
    };
    walk(roots);
    return ids;
  };
  return (
    <div style="display: grid; gap: var(--msui-space-2);">
      <div style="display: flex; gap: var(--msui-space-1);">
        <Button size="xs" onClick={() => expanded.set(all())}>
          Expand all
        </Button>
        <Button size="xs" onClick={() => expanded.set(new Set())}>
          Collapse all
        </Button>
      </div>
      <div class="msui-surface" style="display: flex; width: 300px; height: 360px; padding: var(--msui-space-1);">
        <Tree
          rows={rows}
          rowKey={(r) => r.id}
          level={(r) => r.depth}
          place={(r) => r.place}
          expandable={(r) => !!r.node.kids}
          expanded={expanded}
          onToggle={(r, open) => {
            const next = new Set(expanded.value);
            if (open) next.add(r.id);
            else next.delete(r.id);
            expanded.set(next);
          }}
          selection={selection}
          aria-label="Samples"
          render={(r) => {
            const isHidden = derive(hidden, (h) => h.has(r.id));
            return {
              icon: r.node.kids ? 'box' : 'ruler',
              label: r.node.label,
              description: r.node.kids ? `${r.node.kids.length}` : undefined,
              muted: isHidden,
              trailing: (
                <Button
                  variant="ghost"
                  size="xs"
                  title={`Visibility of ${r.node.label}`}
                  pressed={derive(isHidden, (h) => !h)}
                  data-eye=""
                  icon={derive(isHidden, (h) => <Icon name={h ? 'eye-off' : 'eye'} />)}
                  onClick={(e) => {
                    e.stopPropagation();
                    const next = new Set(hidden.value);
                    if (next.has(r.id)) next.delete(r.id);
                    else next.add(r.id);
                    hidden.set(next);
                  }}
                />
              ),
            };
          }}
        />
      </div>
    </div>
  );
}

// A tree (tree §1–§3): press a chevron (or Right, Left on a row) and its rows come out from under it as one block, the
// rows below moving with them; close it and they go back under it, faster. Expand all, Collapse all, a scroll: instant.
export const Animated: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>
          Open and close nodes: the chevron turns, the rows fold. "Many beads" is taller than the tree: only what shows
          moves. Expand all and Collapse all are instant, as is everything under reduced motion.
        </Note>
        <ThemePair>{() => <Demo />}</ThemePair>
      </div>
    )),
};

interface Layer {
  readonly id: string;
  readonly label: string;
  readonly kids?: readonly Layer[];
}

const layers: readonly Layer[] = [
  {
    id: 'shapes',
    label: 'Shapes',
    kids: [
      {
        id: 'circles',
        label: 'Circles',
        kids: [
          { id: 'small', label: 'Small' },
          { id: 'large', label: 'Large' },
        ],
      },
      { id: 'squares', label: 'Squares' },
    ],
  },
  {
    id: 'labels',
    label: 'Labels',
    kids: [
      { id: 'titles', label: 'Titles' },
      { id: 'notes', label: 'Notes' },
    ],
  },
  { id: 'empty', label: 'An empty group', kids: [] },
  { id: 'grid', label: 'Grid' },
];

function CascadeDemo() {
  const ids = (ls: readonly Layer[]): string[] => ls.flatMap((l) => [l.id, ...ids(l.kids ?? [])]);
  const all = ids(layers);
  const expanded = state<ReadonlySet<string>>(new Set(all));
  // `small` starts hidden: Circles and Shapes read hidden with it
  const shown = state<ReadonlySet<string>>(new Set(all.filter((k) => k !== 'small')));
  const eyes = cascadeShown(
    layers,
    shown,
    (l) => l.id,
    (l) => l.kids,
  );
  const presses = state(0);
  const rows = derive(expanded, (open) =>
    flattenTree(
      layers,
      (l) => l.kids,
      (l) => open.has(l.id),
    ).map((f) => ({ id: f.node.id, node: f.node, depth: f.depth })),
  );
  return (
    <div style="display: grid; gap: var(--msui-space-2);">
      {/* as tall as every row open (the tree's rows, its padding under the last, the box's own): no row cut */}
      <div
        class="msui-surface"
        style={`display: flex; width: 280px; height: calc(${all.length} * var(--msui-row) + var(--msui-space-2) + 2 * var(--msui-space-1)); padding: var(--msui-space-1);`}
      >
        <Tree
          rows={rows}
          rowKey={(r) => r.id}
          level={(r) => r.depth}
          expandable={(r) => !!r.node.kids?.length}
          expanded={expanded}
          onToggle={(r, open) => {
            const next = new Set(expanded.value);
            if (open) next.add(r.id);
            else next.delete(r.id);
            expanded.set(next);
          }}
          aria-label="Layers"
          render={(r) => {
            const on = eyes.isShown(r.node);
            const label = r.node.label;
            return {
              icon: 'box',
              label,
              muted: derive(on, (v) => !v),
              trailing: (
                <Button
                  variant="ghost"
                  size="xs"
                  pressed={on}
                  data-eye=""
                  title={`Visibility of ${label}`}
                  icon={derive(on, (v) => <Icon name={v ? 'eye' : 'eye-off'} />)}
                  onClick={(e) => {
                    e.stopPropagation();
                    // one call to the app: show or hide every key the press names
                    const { keys, show } = eyes.press(r.node);
                    const next = new Set(shown.value);
                    for (const k of keys) show ? next.add(k) : next.delete(k);
                    shown.set(next);
                    presses.set(presses.value + 1);
                  }}
                />
              ),
            };
          }}
        />
      </div>
      <p style="margin: 0; color: var(--msui-text-muted);">
        {derive(presses, (n) => `The app was called ${n} time${n === 1 ? '' : 's'}.`)}
      </p>
    </div>
  );
}

// A cascading eye (tree §2, `cascadeShown`): a parent's eye reads hidden while it or anything under it is hidden; its
// press shows all of them when any is hidden, else hides all, one call to the app either way.
export const CascadingEye: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>
          Small starts hidden, so Circles and Shapes read hidden. Press Shapes' eye: everything under it shows, in one
          call. Press it again: all hide. An empty group and a leaf read their own eye.
        </Note>
        <ThemePair>{() => <CascadeDemo />}</ThemePair>
      </div>
    )),
};

// An empty row (tree §2): "Empty group" can open and holds nothing: it opens and closes as any group (its chevron
// dimmed and turning, Right and Left), and open it shows nothing under it.
export const EmptyRow: StoryObj = {
  render: () =>
    story(() => {
      const expanded = state<ReadonlySet<string>>(new Set());
      // Group's two rows under it while it is open
      const rows = derive(expanded, (open): readonly Row[] => [
        { id: 'a', node: { id: 'a', label: 'Group' }, depth: 0, place: [1, 3] },
        ...(open.has('a')
          ? [
              { id: 'a1', node: { id: 'a1', label: 'First' }, depth: 1, place: [1, 2] as const },
              { id: 'a2', node: { id: 'a2', label: 'Second' }, depth: 1, place: [2, 2] as const },
            ]
          : []),
        { id: 'b', node: { id: 'b', label: 'Empty group' }, depth: 0, place: [2, 3] },
        { id: 'c', node: { id: 'c', label: 'Leaf' }, depth: 0, place: [3, 3] },
      ]);
      return (
        <div style={page}>
          <Note>
            Group opens; Empty group opens and closes as a group and holds nothing, its chevron dimmed; Leaf has no
            chevron. The three labels stay on one column.
          </Note>
          <ThemePair>
            {() => (
              <div
                class="msui-surface"
                style="display: flex; width: 240px; height: 160px; padding: var(--msui-space-1);"
              >
                <Tree
                  rows={rows}
                  rowKey={(r) => r.id}
                  level={(r) => r.depth}
                  expandable={(r) => (r.id === 'a' ? true : r.id === 'b' ? 'empty' : false)}
                  expanded={expanded}
                  onToggle={(r, open) => {
                    const next = new Set(expanded.value);
                    if (open) next.add(r.id);
                    else next.delete(r.id);
                    expanded.set(next);
                  }}
                  aria-label="Groups"
                  render={(r) => ({ label: r.node.label })}
                />
              </div>
            )}
          </ThemePair>
        </div>
      );
    }),
};

interface Item {
  readonly id: string;
  readonly label: string;
  /** A group (an empty one holds nothing); none: a leaf. */
  readonly kids?: readonly Item[];
  /** Nothing goes next to it or into it. */
  readonly locked?: boolean;
}

const items: readonly Item[] = [
  {
    id: 'g1',
    label: 'Drafts',
    kids: [
      { id: 'n1', label: 'Outline' },
      { id: 'n2', label: 'Sketch' },
      { id: 'n3', label: 'Notes' },
    ],
  },
  { id: 'g2', label: 'Archive', kids: [{ id: 'n4', label: 'Old sketch' }] },
  { id: 'g3', label: 'Empty group', kids: [] },
  { id: 'n5', label: 'Pinned (locked)', locked: true },
  ...Array.from({ length: 12 }, (_, i) => ({ id: `m${i}`, label: `Page ${i + 1}` })),
];

/** The items with `ids` taken out and put before, after or into `target`. */
function moveItems(list: readonly Item[], ids: ReadonlySet<string>, target: string, where: TreeDropWhere): Item[] {
  const taken: Item[] = [];
  const take = (ns: readonly Item[]): Item[] =>
    ns.flatMap((n) => {
      if (ids.has(n.id)) {
        taken.push(n);
        return [];
      }
      return [n.kids ? { ...n, kids: take(n.kids) } : n];
    });
  const put = (ns: readonly Item[]): Item[] =>
    ns.flatMap((n) => {
      const self = n.kids ? { ...n, kids: put(n.kids) } : n;
      if (n.id !== target) return [self];
      if (where === 'into') return [{ ...self, kids: [...taken, ...(self.kids ?? [])] }];
      return where === 'before' ? [...taken, self] : [self, ...taken];
    });
  return put(take(list));
}

function MoveDemo() {
  const tree = state<readonly Item[]>(items);
  const expanded = state<ReadonlySet<string>>(new Set(['g1']));
  const picked = state<ReadonlySet<string>>(new Set());
  const shown = state<ReadonlySet<string>>(new Set(['g1', 'n1', 'n2', 'g2', 'n4', 'g3', 'n5', 'm0', 'm1', 'm2']));
  const said = state('Drag a row onto another, or down the eyes.');
  const keep = keepRows<{ id: string; item: Item; depth: number }>(
    (r) => r.id,
    (a, b) => a.item === b.item && a.depth === b.depth,
  );
  const rows = derive([tree, expanded], (t, open) =>
    keep(
      flattenTree(
        t,
        (n) => n.kids,
        (n) => open.has(n.id),
      ).map((f) => ({ id: f.node.id, item: f.node, depth: f.depth })),
    ),
  );
  const selection = new ListSelection<string>({
    port: { value: picked, set: (keys) => picked.set(new Set(keys)), clear: () => picked.set(new Set()) },
    rows: () => rows.value.map((r) => r.id),
  });
  return (
    <div style="display: grid; gap: var(--msui-space-2);">
      <div
        class="msui-surface"
        style="display: flex; width: 300px; height: 300px; padding: var(--msui-space-1);"
        ref={(el: HTMLElement) =>
          paintToggles(el, {
            cell: '[data-eye]',
            valueOf: (k) => shown.value.has(k),
            set: (keys, on) => {
              const next = new Set(shown.value);
              for (const k of keys) on ? next.add(k) : next.delete(k);
              shown.set(next);
              said.set(`${on ? 'Shown' : 'Hidden'}: ${keys.length}, in one call.`);
            },
            labels: { painted: (n, on) => `${on ? 'Shown' : 'Hidden'}: ${n}` },
          })
        }
      >
        <Tree
          rows={rows}
          rowKey={(r) => r.id}
          level={(r) => r.depth}
          expandable={(r) => (r.item.kids ? (r.item.kids.length ? true : 'empty') : false)}
          expanded={expanded}
          onToggle={(r, open) => {
            const next = new Set(expanded.value);
            if (open) next.add(r.id);
            else next.delete(r.id);
            expanded.set(next);
          }}
          selection={selection}
          aria-label="Pages"
          move={{
            can: (_moving, target, where) =>
              target.item.locked
                ? 'Nothing goes beside or into a locked row'
                : where === 'into' && !target.item.kids
                  ? 'A page holds no rows'
                  : undefined,
            move: (moving, target, where) => {
              tree.set(moveItems(tree.value, new Set(moving.map((m) => m.id)), target.id, where));
              said.set(`Moved ${moving.map((m) => m.item.label).join(', ')} ${where} ${target.item.label}.`);
            },
          }}
          onMenu={(r, at, anchor, more) => {
            const root = anchor.closest<HTMLElement>('msui-story-root') ?? document.body;
            openContextMenu(root, at, [
              { id: 'open', label: `Open ${r.item.label}`, run: () => {} },
              ...(more?.move ? [more.move] : []),
            ]);
          }}
          render={(r) => {
            const on = derive(shown, (s) => s.has(r.id));
            return {
              icon: r.item.kids ? 'folder' : 'file',
              label: r.item.label,
              muted: derive(on, (v) => !v),
              trailing: (
                <Button
                  variant="ghost"
                  size="xs"
                  pressed={on}
                  data-eye=""
                  title={`Visibility of ${r.item.label}`}
                  icon={derive(on, (v) => <Icon name={v ? 'eye' : 'eye-off'} />)}
                  onClick={(e) => {
                    e.stopPropagation();
                    const next = new Set(shown.value);
                    next.has(r.id) ? next.delete(r.id) : next.add(r.id);
                    shown.set(next);
                  }}
                />
              ),
            };
          }}
        />
      </div>
      <p style="margin: 0; color: var(--msui-text-muted);">{said}</p>
    </div>
  );
}

// Rows moved and eyes painted (tree §5, §6): drag a row (or the selection) onto another: a line before or after it, a
// box into a group; the locked row refuses, its reason at the pointer. Rest on Archive: it opens. Drag down the eyes:
// every row crossed takes the pressed row's new value, set in one call at the release; Escape puts them back. A
// keyboard move is said once it lands.
export const MoveAndPaint: StoryObj = {
  name: 'Move and paint',
  render: () =>
    story(() => (
      <div style={page}>
        <Note>
          Drag a row onto another: a line before or after it, a box into a group (Empty group too). The locked row
          refuses, its reason beside the pointer, the mark dashed. Rest on Archive for a moment: it opens. Near the top
          or bottom edge the list scrolls. Escape cancels. From the keyboard: Alt+↑ and Alt+↓, or the row's menu
          (right-click, Shift+F10) › Move to…; a keyboard move is said to a screen reader once it lands ("Moved Page 2
          after Page 3"; several: "Moved 3 rows before Notes"). Drag down the eyes to show or hide a run of rows in one
          step.
        </Note>
        <ThemePair>{() => <MoveDemo />}</ThemePair>
      </div>
    )),
};
