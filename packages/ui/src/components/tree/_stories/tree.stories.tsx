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
import { Tree } from '../tree.js';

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

const chains = (prefix: string, n: number): Node[] =>
  Array.from({ length: n }, (_, i) => ({
    id: `${prefix}-${i}`,
    label: `Chain ${String.fromCharCode(65 + i)}`,
    kids: [
      { id: `${prefix}-${i}-poly`, label: 'Polymer' },
      { id: `${prefix}-${i}-lig`, label: 'Ligands' },
      { id: `${prefix}-${i}-wat`, label: 'Water' },
    ],
  }));

const roots: readonly Node[] = [
  { id: '1cbs', label: '1CBS', kids: [{ id: '1cbs-model', label: 'Model 1', kids: chains('1cbs', 3) }] },
  {
    id: '4hhb',
    label: '4HHB',
    kids: [{ id: '4hhb-model', label: 'Model 1', kids: chains('4hhb', 4) }],
  },
  { id: 'big', label: 'Many residues', kids: chains('big', 26) },
  { id: 'note', label: 'A measurement' },
];

function Demo() {
  const expanded = state<ReadonlySet<string>>(new Set(['1cbs', '1cbs-model']));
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
          aria-label="Structures"
          render={(r) => {
            const isHidden = derive(hidden, (h) => h.has(r.id));
            return {
              icon: r.node.kids ? 'structure' : 'measure-distance',
              label: r.node.label,
              description: r.node.kids ? `${r.node.kids.length}` : undefined,
              muted: isHidden,
              trailing: (
                <Button
                  variant="ghost"
                  size="xs"
                  title={`Show or hide ${r.node.label}`}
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
          Open and close nodes: the chevron turns, the rows fold. "Many residues" is taller than the tree: only what
          shows moves. Expand all and Collapse all are instant, as is everything under reduced motion.
        </Note>
        <ThemePair>{() => <Demo />}</ThemePair>
      </div>
    )),
};
