/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The inspector of a group or a section of Scene's tree (viewer › Scene › Inspector): what it holds, counted, its eye
// where it has one, and its adding action.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { PinnedHeader } from '@molstar/ui/components/view/pinned-header';
import { ViewEmpty } from '@molstar/ui/components/view/blocks';
import type { StructPlugin } from '@molstar/struct-plugin';
import { RowHeader } from './scene-header.js';
import type { SceneRow } from './scene-row.js';
import type { SceneTreeModel } from './scene-tree.js';

const plural = (n: number, one: string, many = `${one}s`) => `${n.toLocaleString('en-US')} ${n === 1 ? one : many}`;

/** What the row holds in words, where its tree row says less; none: as its row says (a count). */
function held(tree: SceneTreeModel, row: SceneRow): ReadonlyState<string> | string | undefined {
  if (row.group === 'entities')
    return derive(tree.factsOf(row.structure!), (f) =>
      f === 'pending' ? '' : `${plural(f.entities.length, 'entity', 'entities')} · ${plural(f.chains.length, 'chain')}`,
    );
  return row.group === 'other' ? 'What this structure can show beside itself' : undefined;
}

const Hints: Readonly<Record<string, string>> = {
  components: 'Pick a component to color it, or to add a representation.',
  other: 'Pick a row to turn it on or to set it up.',
};

/** What an entity's row does here: what the plugin has no command for is not said. */
function entitiesHint({ commands }: StructPlugin): string {
  const verbs = [...(commands.get('focus.set') ? ['focus'] : []), ...(commands.get('selection.set') ? ['select'] : [])];
  return `Pick an entity, a chain or a residue to ${verbs.length ? `${verbs.join(', ')} or hide` : 'hide'} it.`;
}

export function GroupView(props: { tree: SceneTreeModel; row: SceneRow }) {
  const { tree, row } = props;
  return (
    <PinnedHeader header={<RowHeader tree={tree} row={row} description={held(tree, row)} />}>
      <ViewEmpty>
        {(row.group === 'entities' ? entitiesHint(tree.host.plugin) : Hints[row.group ?? '']) ??
          'Pick one to see its settings.'}
      </ViewEmpty>
    </PinnedHeader>
  );
}
