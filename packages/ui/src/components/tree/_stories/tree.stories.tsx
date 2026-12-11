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
import { Icon } from '../../icon/icon.js';
import { flattenTree, keepRows } from '../../virtual-list/virtual-list.js';
import { cascadeShown, Tree } from '../tree.js';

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

// An empty row (tree §2): "Empty group" can open and holds nothing, so its chevron's slot is kept (its label on its
// siblings' column), dimmed and inert; Right on it does nothing.
export const EmptyRow: StoryObj = {
  render: () =>
    story(() => {
      const rows = state<readonly Row[]>([
        { id: 'a', node: { id: 'a', label: 'Group' }, depth: 0, place: [1, 3] },
        { id: 'b', node: { id: 'b', label: 'Empty group' }, depth: 0, place: [2, 3] },
        { id: 'c', node: { id: 'c', label: 'Leaf' }, depth: 0, place: [3, 3] },
      ]);
      const expanded = state<ReadonlySet<string>>(new Set());
      return (
        <div style={page}>
          <Note>
            Group opens; Empty group can open and holds nothing, so its chevron is dimmed and does nothing; Leaf has no
            chevron. The three labels stay on one column.
          </Note>
          <ThemePair>
            {() => (
              <div
                class="msui-surface"
                style="display: flex; width: 240px; height: 120px; padding: var(--msui-space-1);"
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
