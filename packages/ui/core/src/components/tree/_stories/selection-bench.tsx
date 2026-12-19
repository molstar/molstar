/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The built twin of the selection mock's workbench (Design/Mocks/Selection): a tree and a list sharing one selection
// and one hovered row with a stand-in canvas, every part `@molstar/ui`'s (`Tree`, `VirtualList`, `ListSelection`).
// Stand-ins are neutral (folders, files, shapes); no app's words.

import { derive } from '@molstar/core/reactive';
import { isMac } from '../../../commands/keys.js';
import { ListSelection, type SelectionPort } from '../../../selection/list-selection.js';
import { ViewRow } from '../../../shell/view-frame.js';
import { state } from '../../../state.js';
import { flattenTree } from '../../virtual-list/virtual-list.js';
import { VirtualList } from '../../virtual-list/virtual-list.js';
import { Tree } from '../tree.js';

interface Item {
  readonly id: string;
  readonly name: string;
  readonly parent?: string;
  readonly kids?: readonly Item[];
}

const folders: readonly [string, string, readonly string[]][] = [
  ['docs', 'Docs', ['notes.txt', 'plan.txt', 'todo.txt']],
  ['pictures', 'Pictures', ['cover.png', 'logo.png', 'map.png']],
  ['source', 'Source', ['main.ts', 'util.ts', 'view.ts']],
];

const roots: readonly Item[] = folders.map(([id, name, files]) => ({
  id: `f:${id}`,
  name,
  kids: files.map((f) => ({ id: `${id}/${f}`, name: f, parent: `f:${id}` })),
}));
const files: readonly Item[] = roots.flatMap((r) => r.kids ?? []);

/** One selection and one hovered row, shared by every view of the bench: the app's state. */
export class BenchModel {
  readonly selected = state<ReadonlySet<string>>(new Set());
  readonly hovered = state<string | undefined>(undefined);
  readonly expanded = state<ReadonlySet<string>>(new Set(roots.map((r) => r.id)));
  readonly port: SelectionPort<string> = {
    value: this.selected.asReadonly,
    set: (keys) => this.selected.set(new Set(keys)),
    clear: () => this.selected.set(new Set()),
  };
  readonly treeRows = derive(this.expanded, (open) =>
    flattenTree(
      roots,
      (n) => n.kids,
      (n) => open.has(n.id),
    ).map((f) => ({ item: f.node, depth: f.depth })),
  );
  /** The tree's grammar over its rows as shown; the list's over its own (`selection §1`: one port, a list each). */
  readonly tree = new ListSelection({ port: this.port, rows: () => this.treeRows.value.map((r) => r.item.id) });
  readonly list = new ListSelection({ port: this.port, rows: () => files.map((f) => f.id) });

  /** A file of a selected folder (not itself selected): lit, the hover step (tree §1's `lit`). */
  litOf(id: string) {
    const parent = files.find((f) => f.id === id)?.parent;
    return derive(this.selected, (s) => !!parent && s.has(parent) && !s.has(id));
  }

  /** The canvas's own grammar (it has no order, so no range): Shift adds, Mod toggles, else selects it alone. */
  press(id: string, e: MouseEvent) {
    const now = this.selected.value;
    if (e.shiftKey) this.selected.set(new Set([...now, id]));
    else if (isMac() ? e.metaKey : e.ctrlKey) {
      const next = new Set(now);
      if (!next.delete(id)) next.add(id);
      this.selected.set(next);
    } else this.selected.set(new Set([id]));
  }
}

/** The stand-in canvas: a shape a file; the app marks a member its own way (an outline), a hover lights its row. */
function Canvas(props: { model: BenchModel }) {
  const { model } = props;
  return (
    <div
      data-bench-canvas=""
      role="group"
      aria-label="Canvas"
      style="display: grid; grid-template-columns: repeat(3, 40px); gap: var(--msui-space-2); padding: var(--msui-space-2); background: var(--msui-surface-sunken); border-radius: var(--msui-radius-md); align-content: start;"
      onPointerLeave={() => model.hovered.set(undefined)}
      onClick={(e: MouseEvent) => {
        if (e.target === e.currentTarget) model.selected.set(new Set());
      }}
    >
      {files.map((f) => (
        <button
          type="button"
          data-shape={f.id}
          aria-label={f.name}
          aria-pressed={derive(model.selected, (s) => String(s.has(f.id)))}
          style={{
            height: '40px',
            borderRadius: '50%',
            background: 'var(--msui-control-hover)',
            outline: derive([model.selected, model.hovered], (s, h) =>
              s.has(f.id) ? '2px solid var(--msui-focus)' : h === f.id ? '2px solid var(--msui-text-muted)' : 'none',
            ),
          }}
          onPointerOver={() => {
            if (model.hovered.value !== f.id) model.hovered.set(f.id);
          }}
          onClick={(e: MouseEvent) => model.press(f.id, e)}
        />
      ))}
    </div>
  );
}

/** The bench: the tree, the list and the canvas side by side, one selection and one hover among them. */
export function SelectionBench(props: { model?: BenchModel }) {
  const model = props.model ?? new BenchModel();
  const pane = 'display: flex; width: 200px; height: 288px;';
  return (
    <div style="display: flex; flex-wrap: wrap; gap: var(--msui-space-3); align-items: start;">
      <div class="msui-surface" style={pane} data-bench-tree="">
        <Tree
          rows={model.treeRows}
          rowKey={(r) => r.item.id}
          level={(r) => r.depth}
          expandable={(r) => !!r.item.kids}
          expanded={model.expanded}
          onToggle={(r, open) => {
            const next = new Set(model.expanded.value);
            if (open) next.add(r.item.id);
            else next.delete(r.item.id);
            model.expanded.set(next);
          }}
          selection={model.tree}
          hovered={model.hovered}
          aria-label="Files"
          render={(r) => ({
            icon: r.item.kids ? 'folder-open' : 'file',
            label: r.item.name,
            lit: r.item.kids ? undefined : model.litOf(r.item.id),
          })}
        />
      </div>
      <div class="msui-surface" style={pane} data-bench-list="">
        <VirtualList
          items={state(files).asReadonly}
          itemKey={(f) => f.id}
          selection={model.list}
          role="listbox"
          aria-label="All files"
        >
          {(f) => (
            <ViewRow
              role="option"
              tabIndex={-1}
              icon="file"
              label={f.name}
              data-lit={derive([model.litOf(f.id), model.hovered], (l, h) => (l || h === f.id ? '' : undefined))}
              onPointerOver={() => {
                if (model.hovered.value !== f.id) model.hovered.set(f.id);
              }}
            />
          )}
        </VirtualList>
      </div>
      <Canvas model={model} />
    </div>
  );
}
