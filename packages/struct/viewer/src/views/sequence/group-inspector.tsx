/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's group inspectors (viewer › Sequence, Trajectory): the Sequence node's and the frame row's, their chunk
// (`inspectors.ts`) loaded at the first pick of either row.

import { derive } from '@molstar/core/reactive';
import { LazyPart } from '@molstar/ui/components/content/lazy-part';
import { type Child, For } from '@molstar/ui/dom';
import { LoadOnce } from '@molstar/ui/load-once';
import type { StructResult } from '@molstar/struct-plugin';
import type { StructPanelContext } from '../../spec.js';
import { pickedGroup } from '../trajectory/frame-rows.js';
import { CloseInspector, RowEye, RowHeader } from '../scene/scene-header.js';
import { GroupView } from '../scene/scene-group-view.js';
import { sectionOf } from '../scene/scene-pick.js';
import type { SceneRow } from '../scene/scene-row.js';
import type { SceneTreeModel } from '../scene/scene-tree.js';
import { loadGroupInspectors } from './sequence-band.js';

/** The group inspectors' chunk, asked for at the first pick of a Sequence or frame row. */
const GroupCode = new LoadOnce(loadGroupInspectors);

/** A Sequence or frame row's inspector (viewer › Sequence, Trajectory): its chunk loaded at the first pick. */
export function GroupInspector(props: {
  ctx: StructPanelContext;
  tree: SceneTreeModel;
  row: SceneRow;
  run(id: string, args?: object): Promise<StructResult>;
}) {
  const run = (id: string, args: object = {}) => props.run(id, args);
  const { tree, row } = props;
  const of = { plugin: props.ctx.plugin, structure: row.structure!, run };
  return (
    <LazyPart code={GroupCode} what="Its settings">
      {(m) =>
        row.group === 'sequence' ? (
          <m.SequenceInspector
            {...of}
            header={<RowHeader tree={tree} row={row} eye={<RowEye tree={tree} row={row} name="the sequence band" />} />}
          />
        ) : (
          <m.FramesInspector {...of} trailing={<CloseInspector tree={tree} />} />
        )
      }
    </LazyPart>
  );
}

/** The inspector of a picked group or section, else `fallback` (a node's). */
export function GroupInspectorOr(props: {
  tree: SceneTreeModel;
  ctx: StructPanelContext;
  run(id: string, args?: object): Promise<StructResult>;
  fallback: () => Child;
}) {
  const { tree } = props;
  const keys = derive(tree.picked, (p) => (p && (pickedGroup(p) || sectionOf(p)) ? [p] : []));
  return (
    <For each={keys} by={(k) => k} fallback={props.fallback}>
      {(key) => {
        const row = groupRow(tree, key);
        return row.group === 'sequence' || row.group === 'trajectory' ? (
          <GroupInspector ctx={props.ctx} tree={tree} row={row} run={props.run} />
        ) : (
          <GroupView tree={tree} row={row} />
        );
      }}
    </For>
  );
}

/** The picked group's or section's row: the tree's, else (folded away, filtered out) as its key says. */
function groupRow(tree: SceneTreeModel, key: string): SceneRow {
  const row = tree.rowOf(key);
  if (row) return row;
  const section = sectionOf(key);
  if (section) return { type: 'section', key, level: 0, expandable: true, section };
  return { type: 'group', key, level: 1, expandable: true, ...pickedGroup(key)! };
}
