/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The header of every inspector of Scene (viewer › Scene › Inspector): what is picked, its eye, its "…", the close of a
// touch, and its common actions in one bar, both from the row's one list of actions; and the "…" itself, the tree's too.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { ActionBar } from '@molstar/ui/components/action-bar/action-bar';
import { Button } from '@molstar/ui/components/button/button';
import { type MenuAt, openMenu } from '@molstar/ui/components/context-menu/context-menu';
import type { IconOrNode } from '@molstar/ui/components/icon/icon';
import { RowMore } from '@molstar/ui/components/view/row-more';
import { ViewError, ViewStack } from '@molstar/ui/components/view/blocks';
import { ViewRow } from '@molstar/ui/components/view/row';
import { type Child, Show } from '@molstar/ui/dom';
import { RowBarMax } from './row-actions.js';
import { Eye } from './scene-eye.js';
import type { SceneRow } from './scene-row.js';
import { someHidden, withSomeHidden } from './scene-shared.js';
import type { SceneTreeModel } from './scene-tree.js';

/** The row's menu at a point (its "…", a right-click), over the viewer's root. */
export function openRowMenu(tree: SceneTreeModel, row: SceneRow, anchor: HTMLElement, at: MenuAt): void {
  const items = tree.menu(row);
  if (!items.length) return;
  const { commands, models } = tree.host.plugin;
  let off = () => {};
  const close = openMenu(at, items, { from: anchor, source: commands, onClose: () => off() });
  // what it is about goes: the menu too, opened at the pointer (a row drawn anew keeps it)
  const ref = row.id ?? row.structure;
  if (close.closed || ref === undefined || !models.scene.get(ref)) return;
  const sub = models.scene.node(ref).subscribe((n) => {
    if (!n) close();
  });
  off = () => sub.unsubscribe();
}

/** The row's "…" (ui's `RowMore`): its slot kept where it has no action, so every row's eye is in one column. */
export function MoreOf(props: { tree: SceneTreeModel; row: SceneRow }) {
  const { tree, row } = props;
  return (
    <RowMore
      label={derive(tree.label(row), (l) => `More for ${l}`)}
      when={tree.menuShown(row)}
      open={(el, at) => openRowMenu(tree, row, el, at)}
    />
  );
}

/** The row's common actions as buttons with words (ui's `ActionBar`); none, no line. */
export function RowBar(props: { tree: SceneTreeModel; row: SceneRow }) {
  const { tree, row } = props;
  const actions = tree.bar(row);
  return (
    <Show when={derive(actions, (a) => a.length > 0)}>
      {() => (
        <div class="msui-block" data-scene-actions="">
          <ActionBar
            label={`Actions on ${tree.label(row).value}`}
            actions={actions}
            max={RowBarMax}
            source={tree.host.plugin.commands}
          />
        </div>
      )}
    </Show>
  );
}

/** The row's eye in its inspector: the tree's, the same key. */
export function RowEye(props: { tree: SceneTreeModel; row: SceneRow; name?: ReadonlyState<string> | string }) {
  const { tree, row } = props;
  const eye = tree.eye(row);
  return eye ? <Eye action={eye} name={props.name ?? tree.eyeName(row)} /> : null;
}

/** What is left out is the tree row's own (its icon, label, line and eye). */
export function RowHeader(props: {
  tree: SceneTreeModel;
  row: SceneRow;
  icon?: IconOrNode;
  label?: ReadonlyState<string> | string;
  description?: ReadonlyState<string> | string;
  /** Why the row has nothing to show, above its actions (its line then says it not again). */
  said?: ReadonlyState<string | undefined>;
  /** Before the eye: the inspector's own (a rename, a reset). */
  trailing?: Child;
  eye?: Child;
}) {
  const { tree, row, said } = props;
  const facts = said ? derive([tree.facts(row), said], (f, why) => (why === undefined ? f : '')) : tree.facts(row);
  return (
    <ViewStack gap="blocks">
      <div>
        <ViewRow
          icon={props.icon ?? tree.icon(row)}
          label={props.label ?? tree.label(row)}
          description={props.description ?? withSomeHidden(facts, someHidden(tree, row, tree.visible(row)))}
          trailing={
            <>
              {props.trailing ?? null}
              {props.eye ?? <RowEye tree={tree} row={row} />}
              <MoreOf tree={tree} row={row} />
              <CloseInspector tree={tree} />
            </>
          }
        />
      </div>
      {said ? <Show when={said}>{() => <ViewError quiet>{derive(said, (why) => why ?? '')}</ViewError>}</Show> : null}
      <RowBar tree={tree} row={row} />
    </ViewStack>
  );
}

/** By touch there is no Escape: the inspector's own close unpicks (drawn for a coarse pointer only, `theme.ts`). */
export function CloseInspector(props: { tree: SceneTreeModel }) {
  return (
    <span data-scene-close="">
      <Button variant="ghost" size="xs" icon="x" title="Close the inspector" onClick={() => props.tree.unpick()} />
    </span>
  );
}
