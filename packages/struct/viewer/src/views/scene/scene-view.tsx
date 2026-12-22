/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene as a rail tab (viewer › Scene): the toolbar (Preset and Styles open the command menu at their group; Search in
// the toolbar's place; Component options, the look's defaults in a popover), the tree, the inspector of the picked row
// in the room under it. All state is `SceneTreeModel`'s and `SceneInspectorModel`'s; this only draws it, and every action
// is a command.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Button } from '@molstar/ui/components/button/button';
import { openContextMenu } from '@molstar/ui/components/context-menu/context-menu';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { ParamsForm } from '@molstar/ui/forms/params/params-form';
import { Popover } from '@molstar/ui/components/popover/popover';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { selectionOfOne, Tree, type TreeRowView } from '@molstar/ui/components/tree/tree';
import { domView, onCleanup, Show } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { parsePath, valueAt, withValueAt } from '@molstar/ui/forms/params-paths';
import { RowMore } from '@molstar/ui/components/view/row-more';
import { ViewEmpty, viewPart, ViewToolbar } from '@molstar/ui/components/view/blocks';
import { ViewSplit } from '@molstar/ui/components/view/view-split';
import { LookParams, type LookValues, type StructResult } from '@molstar/struct-plugin';
import type { StructViewContext } from '../../spec.js';
import { SceneInspectorModel } from './scene-inspector.js';
import { DoubleClickMs } from './scene-pick.js';
import { type SceneRow, SceneTreeModel, shareScenePicked } from './scene-tree.js';
import { Eye } from './scene-eye.js';
import { frameRowContent } from '../trajectory/frame-row.js';
import { particleFrameRowContent } from '../particles/particle-frames.js';
import { RowColor } from './scene-density-view.js';
import { menuRows } from '../../places.js';
import { sequenceOf } from '../sequence/sequence-band.js';
import { rowParts } from './scene-places.js';
import { through, topName } from '../edit-through.js';
import { keptSplit } from '../kept-split.js';
import { SnfgGlyph } from './snfg.js';
import { Inspector } from './scene-inspector-view.js';
import { LiveIcon, someHidden, withSomeHidden } from './scene-shared.js';

/** A mark that is a state, not a button (its own look, loading): always shown, its meaning in its tooltip. */
function Mark(props: { icon: IconName; tip: string }) {
  return (
    <span data-tip={props.tip}>
      <Icon name={props.icon} size={12} label={props.tip} />
    </span>
  );
}

/** A row with no menu: its "…" slot kept empty. */
const NoMenu = new State(false).asReadonly;

/** Where each tree's last menu opened: its row (a rename from it opens over that row). */
const MenuRows = new WeakMap<SceneTreeModel, HTMLElement>();

/** The menu at a point, over the viewer's root (the row's "…" and its right-click). */
function menuAt(model: SceneTreeModel, row: SceneRow, anchor: HTMLElement, at: { x: number; y: number }) {
  const items = model.menu(row);
  if (!items.length) return;
  MenuRows.set(model, anchor.closest<HTMLElement>('[role="treeitem"]') ?? anchor);
  openContextMenu(anchor.closest<HTMLElement>('.msui-root') ?? document.body, at, items);
}

/** What a row shows: its icon, label, facts, the marks, the eye and "…" (its key marked for the one pointer listener). */
function rowView(model: SceneTreeModel, row: SceneRow): TreeRowView {
  if (row.type === 'loading') return { icon: 'loader-circle', label: 'Loading…', busy: true };
  // the one row that is not data: it pages the tree (a link: no eye, no menu; viewer › Scene › Other rows)
  if (row.type === 'show-all') return { label: model.label(row), link: true };
  if (row.type === 'place') return model.other.rows!.view(row, model.eyeName(row));
  const node = row.id ? model.node(row.id) : undefined;
  const visible = model.visible(row);
  const label = model.label(row);
  const pending = node ? derive(node, (n) => n?.state === 'pending') : undefined;
  const own = model.ownLook(row);
  const warning = model.warning(row);
  const trailing = (
    <span style="display: contents;" data-scene-key={row.key}>
      <RowColor color={model.color(row)} label={label} />
      {pending ? <Show when={pending}>{() => <Mark icon="loader-circle" tip="Loading" />}</Show> : null}
      {warning ? <Show when={warning}>{(why) => <Mark icon="triangle-alert" tip={why} />}</Show> : null}
      <Show when={own}>{() => <Mark icon="palette" tip="Has its own look" />}</Show>
      {row.type === 'node' && node?.value ? (model.host.parts?.(node.value) ?? null) : null}
      {visible ? (
        <Eye
          visible={visible}
          name={model.eyeName(row)}
          onClick={() => void model.toggleVisible(row)}
          busy={model.pending.busy(row.key)}
        />
      ) : null}
      {row.type === 'focus' && row.focus === 'current'
        ? model
            .focus!.actions()
            .filter((a) => a.id !== 'frame' && a.id !== 'reset')
            .map((a) => (
              <Button
                variant="ghost"
                size="xs"
                title={a.label}
                aria-label={a.label}
                icon={<Icon name={a.icon!} />}
                onClick={(e: MouseEvent) => {
                  e.stopPropagation();
                  a.run();
                }}
              />
            ))
        : null}
      {/* the "…" (ui's RowMore): its slot kept on a row without a menu, so every row's eye is in one column */}
      <RowMore
        label={derive(label, (l) => `More for ${l}`)}
        when={model.hasMenu(row) ? undefined : NoMenu}
        open={(el) => {
          const r = el.getBoundingClientRect();
          menuAt(model, row, el, { x: r.left, y: r.bottom });
        }}
      />
    </span>
  );
  // the frame row (viewer › Trajectory): the frames' row in place of its label, its name still the row's
  const run = (id: string, args?: object) => model.host.run(id, args);
  const frame =
    row.type === 'group' && row.group === 'trajectory'
      ? frameRowContent(model.host.plugin, row.structure!, run)
      : row.type === 'group' && row.group === 'frames'
        ? particleFrameRowContent(model.host.plugin, row.structure!, run)
        : undefined;
  if (frame) return { icon: <LiveIcon name={model.icon(row)} />, label, content: frame, trailing };
  // a saccharide's SNFG symbol for its icon, its name in the tooltip (viewer › Scene › Tree)
  const sugar = node?.value?.saccharide;
  return {
    icon: sugar ? (
      <span data-tip={sugar.name} style="display: contents;">
        {SnfgGlyph({ shape: sugar.shape, colors: sugar.colors, label: sugar.name })}
      </span>
    ) : (
      <LiveIcon name={model.icon(row)} />
    ),
    label,
    description: rowLine(model, row, visible),
    muted: visible ? derive(model.own(row)!, (v) => !v) : undefined,
    trailing,
    // its eye's run under way: the row says so (`aria-busy`), the eye shows the spinner (styles §8.5)
    working: visible ? model.pending.busy(row.key) : undefined,
  };
}

/**
 * A row's line: its facts, and "some hidden" while a parent's row draws but something under it is hidden (its eye then
 * reads hidden: the cascade's two states, viewer › Scene › Tree, ui tree §2), so the row says why its eye is off.
 */
function rowLine(
  model: SceneTreeModel,
  row: SceneRow,
  visible: ReadonlyState<boolean> | undefined,
): ReadonlyState<string> {
  return withSomeHidden(model.facts(row), someHidden(model, row, visible));
}

/** Rename a component in place: a field over its row, Enter keeps, Escape leaves it. */
function Rename(props: { model: SceneTreeModel; id: string; anchor: HTMLElement }) {
  const { model, id } = props;
  const text = new State(model.node(id).value?.label ?? '');
  const field = (
    <ViewToolbar label="Rename">
      <TextInput value={text} onInput={(v) => text.set(v)} aria-label="Component name" />
    </ViewToolbar>
  ) as HTMLElement;
  field.addEventListener('keydown', (e) => {
    if (e.key === 'Enter') void model.rename(id, text.value);
  });
  return (
    <Popover anchor={props.anchor} onClose={() => model.renaming.set(undefined)} aria-label="Rename the component">
      {field}
    </Popover>
  );
}

function SceneTree(props: { model: SceneTreeModel; ctx: StructViewContext }) {
  const { model, ctx } = props;
  let host!: HTMLElement;
  const anchor = derive(model.renaming, (id) => (id ? (MenuRows.get(model) ?? host) : undefined));
  let unpicking: ReturnType<typeof setTimeout> | undefined;
  onCleanup(() => clearTimeout(unpicking));
  const tree = () => (
    <Tree
      rows={model.rows}
      rowKey={(r) => r.key}
      level={(r) => r.level}
      expandable={(r) => r.expandable}
      expanded={model.expanded}
      onToggle={(r, open) => model.setOpen(r, open)}
      selection={selectionOfOne(model.picked, {
        rows: () => model.rows.value.map((r) => r.key),
        pick: (key) => model.pickNode(key),
        unpick: () => model.unpick(),
      })}
      // a second click on the picked row unpicks it once no double-click follows (a pointer's click, detail 1); the
      // second click of a double-click is the activation's, a no-op here; Space (a row without an eye) toggles at once
      onPick={(r, e) => {
        clearTimeout(unpicking);
        unpicking = undefined;
        if (e instanceof MouseEvent && e.detail > 1) return;
        if (e instanceof MouseEvent && e.detail === 1 && model.unpicks(r)) {
          unpicking = setTimeout(() => {
            unpicking = undefined;
            model.pick(r, e.shiftKey);
          }, DoubleClickMs);
          return;
        }
        model.pick(r, e.shiftKey);
      }}
      onActivate={(r) => model.activate(r)}
      // Space shows or hides a row with an eye (ui tree §1); a row without one is picked
      onShowHide={(r) => {
        if (!model.visible(r)) return false;
        void model.toggleVisible(r);
      }}
      onMenu={(r, at, el) => menuAt(model, r, el, at)}
      aria-label="Scene"
      edge
      render={(r) => rowView(model, r)}
    />
  );
  // one pointer listener for the whole window of rows: the row under the pointer lights its target (no listener a row)
  let hovered: string | undefined;
  const over = (e: PointerEvent) => {
    const item = (e.target as HTMLElement).closest?.('[role="treeitem"]');
    const key = item?.querySelector<HTMLElement>('[data-scene-key]')?.dataset.sceneKey;
    if (key === hovered) return;
    hovered = key;
    model.hover(key === undefined ? undefined : model.rowOf(key));
  };
  const leave = () => {
    if (hovered === undefined) return;
    hovered = undefined;
    model.hover(undefined);
  };
  // the keys of the tree (viewer › Scene › Tree): Escape unpicks, F2 renames the picked component
  const keys = (e: KeyboardEvent) => {
    if ((e.target as HTMLElement).closest?.('input, textarea')) return;
    if (e.key === 'Escape' && model.picked.value !== undefined) {
      model.unpick();
      e.stopPropagation();
    } else if (e.key === 'F2') {
      const id = model.picked.value;
      if (!id || model.node(id).value?.kind !== 'component') return;
      e.preventDefault();
      const row = host.querySelector<HTMLElement>('[role="treeitem"][aria-selected="true"]');
      if (row) MenuRows.set(model, row);
      model.renaming.set(id);
    }
  };
  return (
    <div
      {...viewPart(true)}
      ref={(el: HTMLElement) => (host = el)}
      onPointerOver={over}
      onPointerLeave={leave}
      onKeyDown={keys}
    >
      <Show when={derive(model.empty, (e) => e ?? 'tree')}>
        {(what) =>
          what === 'tree' ? (
            tree()
          ) : what === 'no-match' ? (
            <ViewEmpty action={<Button onClick={() => model.search('')}>Clear</Button>}>
              Nothing matches '{model.query.value}'.
            </ViewEmpty>
          ) : (
            <ViewEmpty
              action={
                <Button variant="primary" onClick={() => void ctx.viewer.run('view.open', { view: 'home' })}>
                  Open Home
                </Button>
              }
            >
              Nothing loaded. Open Home or drop a file here.
            </ViewEmpty>
          )
        }
      </Show>
      <Show when={derive([model.renaming, anchor], (id, a) => (id && a ? { id, a } : undefined))}>
        {({ id, a }) => <Rename model={model} id={id} anchor={a} />}
      </Show>
    </div>
  );
}

/** The look's defaults (F-LOOK-1) as the one form; each edit is a transaction that runs `look.set` with that key. */
function ComponentOptions(props: { ctx: StructViewContext; anchor: HTMLElement; onClose(): void }) {
  const { ctx } = props;
  const look = new State<object>(PD.getDefaultValues(LookParams));
  const form: ParamsFormModel = new ParamsFormModel(
    LookParams as unknown as PD.Params,
    PD.getDefaultValues(LookParams) as never,
    {
      transactions: {
        begin: (path) => {
          const key = topName(path);
          const steps = parsePath(path);
          const top = parsePath(key);
          return through<unknown, unknown>(
            ctx.plugin.commands.transactions.begin<unknown>({
              key: `look:${key}`,
              read: derive(look, (l) => (l as Record<string, unknown>)[key]),
              equals: (a, b) => a === b || JSON.stringify(a) === JSON.stringify(b),
              label: 'Component options',
              send: (value, { gesture }) => ctx.viewer.run('look.set', { values: { [key]: value } }, { gesture }),
            }),
            (v) => valueAt(withValueAt(form.values.value, steps, v), top),
            (v) => valueAt(withValueAt(form.values.value, top, v), steps),
          );
        },
      },
    },
  );
  // the look as it is now (the defaults until read), and again after any other run while open (an undo)
  const read = () =>
    void ctx.plugin.api.look?.get().then((r) => {
      if (!r.ok || !r.value) return;
      look.set(r.value);
      form.load(r.value as LookValues as never);
    });
  read();
  const sub = ctx.plugin.events.command.subscribe((e) => {
    if (e.id !== 'look.get') read();
  });
  onCleanup(() => sub.unsubscribe());
  return (
    <Popover
      anchor={props.anchor}
      column={props.anchor.closest<HTMLElement>('[data-scene-panel]')}
      onClose={props.onClose}
      title="Component options"
    >
      <ParamsForm form={form} />
    </Popover>
  );
}

/** The toolbar: Preset and Styles, then Search and Component options; Search takes its place while it is open. */
function SceneToolbar(props: { model: SceneTreeModel; ctx: StructViewContext }) {
  const { model, ctx } = props;
  const options = new State<HTMLElement | undefined>(undefined);
  // the command menu at a family's group (`view.open-commands`, viewer › Command menu), its sentences on the picked
  // structure, or all when none is picked (viewer › Scene › Toolbar)
  const menu = (group: string) => {
    const target = model.familyTarget();
    void ctx.viewer.run('view.open-commands', target ? { group, values: { target } } : { group });
  };
  return (
    <>
      <Show
        when={model.searching}
        fallback={() => (
          <ViewToolbar label="Scene">
            <Button variant="ghost" size="sm" icon={<Icon name="sparkles" />} onClick={() => menu('preset')}>
              Preset
            </Button>
            <Button variant="ghost" size="sm" icon={<Icon name="paintbrush" />} onClick={() => menu('styles')}>
              Styles
            </Button>
            <span style="flex: 1;" />
            <Button
              variant="ghost"
              size="sm"
              icon={<Icon name="search" />}
              title="Search the scene"
              onClick={() => model.searching.set(true)}
            />
            <Button
              variant="ghost"
              size="sm"
              icon={<Icon name="settings" />}
              title="Component options"
              aria-expanded={derive(options, (o) => !!o)}
              onClick={(e: MouseEvent) => options.set(options.value ? undefined : (e.currentTarget as HTMLElement))}
            />
          </ViewToolbar>
        )}
      >
        {() => {
          const bar = (
            <ViewToolbar label="Search the scene">
              <TextInput
                search
                value={model.query}
                onInput={(v) => model.search(v)}
                placeholder="Search the scene"
                aria-label="Search the scene"
              />
              <Button
                variant="ghost"
                size="sm"
                icon={<Icon name="x" />}
                title="Close the search"
                onClick={() => model.closeSearch()}
              />
            </ViewToolbar>
          ) as HTMLElement;
          bar.addEventListener('keydown', (e) => e.key === 'Escape' && !model.query.value && model.closeSearch());
          queueMicrotask(() => bar.querySelector('input')?.focus());
          return bar;
        }}
      </Show>
      <Show when={options}>
        {(a) => <ComponentOptions ctx={ctx} anchor={a} onClose={() => options.set(undefined)} />}
      </Show>
    </>
  );
}

/** `plugin.commands.run` by an id held as text, with the run's options. */
interface PersonRun {
  run(id: string, args: object, options: { origin: 'person'; gesture?: string }): Promise<StructResult>;
}

/** The Sequence row of `structure` picked (its inspector below), else the first shown one; none shown: nothing. */
export function pickSequenceRow(tree: SceneTreeModel, structure: string | undefined): void {
  const rows = tree.rows.value.filter((r) => r.type === 'group' && r.group === 'sequence');
  const row = rows.find((r) => r.structure === structure) ?? rows[0];
  if (row) tree.pickNode(row.key);
}

/**
 * The default Scene (a `rail-tab` part's view, `fill`): the toolbar, then the tree and the inspector on one ratio of the
 * pane (ui's `ViewSplit`, the inspector's share kept: `keptSplit`), each scrolling inside its part.
 */
export const SceneView = domView<StructViewContext>(({ ctx }) => {
  // as the person's, a drag's runs one gesture (one undo step, `coalesce`)
  const run = (id: string, args: object = {}, options?: { gesture?: string }) =>
    (ctx.plugin.commands as unknown as PersonRun).run(id, args, { origin: 'person', ...options });
  const tree = new SceneTreeModel({
    plugin: ctx.plugin,
    places: ctx.viewer.places.model,
    run,
    say: (text) => ctx.viewer.status.post(text),
    rows: (node) => menuRows(ctx.viewer, 'node-menu', { node }),
    parts: (node) => rowParts(ctx, node),
    // a row's "loading" waits as the busy overlay does (`viewerSpec.busy.showAfterMs`)
    ...(ctx.viewer.spec.busy?.showAfterMs !== undefined ? { pendingAfterMs: ctx.viewer.spec.busy.showAfterMs } : {}),
  });
  const inspector = new SceneInspectorModel({ plugin: ctx.plugin, run }, tree.picked, (id) => tree.node(id));
  shareScenePicked(ctx.viewer, tree.picked); // the state tree opens at its cell (viewer › State tree)
  // opened at `sequence` (the view menu's Sequence, viewer › Sequence): the band's structure's Sequence row picked
  const focus = ctx.focus.subscribe((section) => {
    if (section === 'sequence') pickSequenceRow(tree, sequenceOf(ctx.plugin)?.structure.value);
  });
  onCleanup(() => {
    focus.unsubscribe();
    tree.dispose();
    inspector.dispose();
  });
  return (
    <div style="display: flex; flex-direction: column; height: 100%; min-height: 0;" data-scene-panel="">
      <SceneToolbar model={tree} ctx={ctx} />
      {/* the tree and the inspector on one ratio of the pane (viewer › Scene › Inspector): folding or opening rows, or
          what the inspector shows, never moves the divider (the author: "i would like to ratio between the tree and
          inspect to stay the same so it the ui doesn't move") */}
      {ViewSplit({
        top: (<SceneTree model={tree} ctx={ctx} />) as HTMLElement,
        bottom: (<Inspector model={inspector} tree={tree} ctx={ctx} run={run} />) as HTMLElement,
        ...keptSplit(ctx, 'scene'),
        label: 'Resize the inspector',
      })}
    </div>
  );
});
