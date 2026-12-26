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

import { derive, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Button } from '@molstar/ui/components/button/button';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { fitCompact, isCut } from '@molstar/ui/components/action-bar/fit-compact';
import { ParamsForm } from '@molstar/ui/forms/params/params-form';
import type { ActionSource } from '@molstar/ui/components/action/action';
import { openMenu } from '@molstar/ui/components/context-menu/context-menu';
import { Popover } from '@molstar/ui/components/popover/popover';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { selectionOfOne, Tree, type TreeRowView } from '@molstar/ui/components/tree/tree';
import { activity, domView, flush, onActive, onCleanup, Show, watch } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { parsePath, valueAt, withValueAt } from '@molstar/ui/forms/params-paths';
import { LazyPart } from '@molstar/ui/components/content/lazy-part';
import { ViewContent } from '@molstar/ui/components/content/view-content';
import { ViewEmpty, viewPart, ViewToolbar } from '@molstar/ui/components/view/blocks';
import { ViewSplit } from '@molstar/ui/components/view/view-split';
import { LookParams, type LookValues } from '@molstar/struct-plugin';
import { loadingWords } from '../../loading-words.js';
import { type SceneRow, SceneTreeModel } from './scene-tree.js';
import { type SceneContext, sceneContext } from './scene-host.js';
import { closesAnimation, lowerHalf, pickedHalf, sceneModels } from './scene-lower.js';
import { StateTreeButton } from './scene-state-tree.js';
import { AnimationButton } from './scene-animation.js';
import type { PanelContext } from '../../panels/panel.js';
import type { ActionOverride, StructPieceId } from '../../pieces.js';
import { StateTreeCode } from '../state-tree/state-tree-view.js';
import { focusedIn } from '../../root.js';
import { revealRow } from '../reveal-row.js';
import { Eye } from './scene-eye.js';
import { MoreOf, openRowMenu } from './scene-header.js';
import { frameRowContent } from '../trajectory/frame-row.js';
import { particleFrameRowContent } from '../particles/particle-frames.js';
import { RowColor } from './scene-density-view.js';
import { leadsTo, opensCommands } from '../leads.js';
import { removedKey } from './row-action-parts.js';
import { rowParts } from './scene-places.js';
import { through, topName } from '../edit-through.js';
import { keptSplit } from '../kept-split.js';
import { loadRowView } from './scene-load-row.js';
import { SnfgGlyph } from './snfg.js';
import { someHidden, withSomeHidden } from './scene-shared.js';

/** A mark that only informs (loading): always shown, its meaning in its tooltip, no button's look. */
function Mark(props: { icon: IconName; tip: string }) {
  return (
    <span data-tip={props.tip}>
      <Icon name={props.icon} size={12} label={props.tip} />
    </span>
  );
}

/** A press in a row that does not pick it. */
const quiet = (fn: (e: MouseEvent) => void) => (e: MouseEvent) => {
  e.stopPropagation();
  fn(e);
};

/** A representation with its own look: its mark opens what puts it back (viewer › Scene › Tree, marks). */
function OwnLook(props: { model: SceneTreeModel; row: SceneRow }) {
  const { model, row } = props;
  return (
    <Button
      variant="ghost"
      size="xs"
      icon="palette"
      title="Has its own look"
      aria-haspopup="menu"
      rowState
      onClick={quiet((e) => {
        const reset = model.action(row, 'core.node.follow-look');
        const el = e.currentTarget as HTMLElement;
        if (reset) openMenu({ beside: el }, [reset], { from: el, source: model.host.plugin.commands });
      })}
    />
  );
}

/** What a row shows: its icon, label, facts, the marks, the eye and "…" (its key marked for the one pointer listener). */
function rowView(ctx: SceneContext, model: SceneTreeModel, row: SceneRow): TreeRowView {
  if (row.type === 'loading') return { icon: 'loader-circle', label: 'Loading…', busy: true };
  if (row.type === 'load') return loadRowView(model.host.plugin, row.load!);
  // (`busy`: no item to pick, as the load's own row)
  if (row.type === 'load-ended')
    return { icon: 'minus', label: model.label(row), description: model.endedOf(row), muted: true, busy: true };
  // the one row that is not data: it pages the tree (a link: no eye, no menu; viewer › Scene › Other rows)
  if (row.type === 'show-all') return { label: model.label(row), link: true };
  if (row.type === 'place') return model.other.rows!.view(row, <MoreOf tree={model} row={row} />, model.eyeName(row));
  const node = row.id ? model.node(row.id) : undefined;
  const eye = model.eye(row);
  const visible = eye?.on as ReadonlyState<boolean> | undefined;
  const label = model.numbered(row);
  const pending = node ? derive(node, (n) => n?.state === 'pending') : undefined;
  const own = model.ownLook(row);
  const warning = model.warning(row);
  const trailing = (
    <span style="display: contents;" data-scene-key={row.key}>
      <RowColor tree={model} row={row} />
      {pending ? <Show when={pending}>{() => <Mark icon="loader-circle" tip="Loading" />}</Show> : null}
      {warning ? (
        <Show when={warning}>
          {(why) => (
            <Button
              variant="ghost"
              size="xs"
              icon="triangle-alert"
              title={why}
              rowState
              onClick={quiet(() => model.toCause(row))}
            />
          )}
        </Show>
      ) : null}
      <Show when={own}>{() => <OwnLook model={model} row={row} />}</Show>
      {row.type === 'node' && node?.value ? rowParts(ctx, node.value) : null}
      {eye ? <Eye action={eye} name={model.eyeName(row)} /> : null}
      {row.type === 'focus' && row.focus === 'current'
        ? ['core.focus.keep', 'core.focus.clear']
            .flatMap((id) => model.action(row, id) ?? [])
            .map((a) => (
              <Button
                variant="ghost"
                size="xs"
                action={a}
                // the row under it is not picked too
                onClick={quiet(() => {})}
              />
            ))
        : null}
      <MoreOf tree={model} row={row} />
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
  if (frame) return { icon: model.icon(row), label, content: frame, trailing };
  // a saccharide's SNFG symbol for its icon, its name in the tooltip (viewer › Scene › Tree)
  const sugar = node?.value?.saccharide;
  return {
    icon: sugar ? (
      <span data-tip={sugar.name} style="display: contents;">
        {SnfgGlyph({ shape: sugar.shape, colors: sugar.colors, label: sugar.name })}
      </span>
    ) : (
      model.icon(row)
    ),
    label,
    description: rowLine(model, row, visible),
    muted: mutedOf(model, row),
    trailing,
    // its eye's run under way: the row says so (`aria-busy`), the eye shows the spinner (styles §8.5)
    working: eye?.busy as ReadonlyState<boolean> | undefined,
  };
}

/** Dimmed: hidden, or going (its Remove asked: `cell:<ref>/removed`, back when that failed). */
function mutedOf(model: SceneTreeModel, row: SceneRow): ReadonlyState<boolean> | undefined {
  const own = model.own(row);
  if (row.type !== 'node') return own && derive(own, (v) => !v);
  const going = model.host.plugin.commands.transactions.value(removedKey(row.id!));
  return own ? derive([own, going], (v, g) => !v || !!g) : derive(going, (g) => !!g);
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
function Rename(props: { model: SceneTreeModel; id: string; anchor: HTMLElement | (() => HTMLElement | undefined) }) {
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

function SceneTree(props: { model: SceneTreeModel; ctx: SceneContext }) {
  const { model, ctx } = props;
  const { animation } = ctx.viewer;
  const loading = loadingWords(ctx.plugin);
  const toHome = leadsTo(ctx.plugin, 'home');
  // in a page nothing is dropped on it, and Home is the page's own
  const page = !!ctx.viewer.apart;
  const nothing = () => (
    <ViewEmpty
      action={
        toHome ? (
          <Button variant="primary" onClick={() => void ctx.viewer.run('view.open', { view: 'home' })}>
            {page ? 'Open a file' : 'Open Home'}
          </Button>
        ) : undefined
      }
    >
      {page
        ? 'Nothing loaded yet.'
        : toHome
          ? 'Nothing loaded. Open Home or drop a file here.'
          : 'Nothing loaded. Drop a file here.'}
    </ViewEmpty>
  );
  let host!: HTMLElement;
  // over the renamed node's row as it is now (made again as the node changes); with none shown, over the tree
  const rowOf = (id: string) =>
    [...host.querySelectorAll<HTMLElement>('[data-tree-key]')].find((r) => r.dataset.treeKey === id);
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
      onPick={(r) => {
        // the picked row pressed again: its inspector back in its place
        if (r.key === model.picked.value) animation.hide();
        model.pick(r);
      }}
      onActivate={(r) => model.activate(r)}
      // Space shows or hides a row with an eye (ui tree §1); a row without one is picked
      onShowHide={(r) => {
        if (!model.visible(r)) return false;
        void model.toggleVisible(r);
      }}
      onMenu={(r, at, el) => openRowMenu(model, r, el, at)}
      aria-label="Scene"
      edge
      ref={revealRow(model.reveal, () => model.rows.value.map((r) => r.key))}
      render={(r) => rowView(ctx, model, r)}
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
  // the row the person's act made (a measurement, a focus) into view, unless they are at the tree: its rows stay put
  watch([model.made], () => {
    const at = model.made.value;
    if (!at) return;
    model.made.set(undefined);
    if (!host.matches(':hover') && !host.contains(focusedIn(host) ?? null)) model.reveal.set(at);
  });
  // a click on the tree's empty space unpicks, as Escape does
  const empty = (e: MouseEvent) => {
    if (!(e.target as HTMLElement).closest?.('[role="treeitem"], button, input, [role="dialog"]')) model.unpick();
  };
  // the keys of the tree (viewer › Scene › Tree): Escape unpicks, F2 renames the picked component
  const keys = (e: KeyboardEvent) => {
    if ((e.target as HTMLElement).closest?.('input, textarea')) return;
    if (e.key === 'Escape' && model.picked.value !== undefined) {
      model.unpick();
      e.stopPropagation();
    } else if (e.key === 'F2') {
      const row = model.picked.value === undefined ? undefined : model.rowOf(model.picked.value);
      const rename = row && model.action(row, 'core.node.rename');
      if (!rename) return;
      e.preventDefault();
      rename.run?.();
    }
  };
  return (
    <div
      {...viewPart(true)}
      ref={(el: HTMLElement) => (host = el)}
      onPointerOver={over}
      onPointerLeave={leave}
      onKeyDown={keys}
      onClick={empty}
    >
      <Show when={model.code.content}>{(c) => <ViewContent state={c}>{() => null}</ViewContent>}</Show>
      <Show when={derive(model.empty, (e) => e ?? 'tree')}>
        {(what) =>
          what === 'tree' ? (
            tree()
          ) : what === 'no-match' ? (
            <ViewEmpty action={<Button onClick={() => model.search('')}>Clear</Button>}>
              Nothing matches '{model.query.value}'.
            </ViewEmpty>
          ) : (
            <Show when={loading} fallback={nothing}>
              {(what) => <ViewContent state={{ state: 'loading', what }}>{() => null}</ViewContent>}
            </Show>
          )
        }
      </Show>
      <Show when={model.renaming}>
        {(id) => <Rename model={model} id={id} anchor={rowOf(id) ? () => rowOf(id) : host} />}
      </Show>
    </div>
  );
}

/** The look's defaults (F-LOOK-1) as the one form; each edit is a transaction that runs `look.set` with that key. */
function ComponentOptions(props: { ctx: SceneContext; anchor: HTMLElement; onClose(): void }) {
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
              send: (value, { gesture, signal }) =>
                ctx.viewer.run('look.set', { values: { [key]: value } }, { gesture, signal }),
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

/** The part under the toolbar: Scene's rows, or the state tree. */
const PartStyle = 'display: flex; flex-direction: column; flex: 1; min-height: 0;';

/** A button of the toolbar's end that shows a part of Scene (a piece): pressed while it shows, its mark a dot. */
function PartToggle(props: {
  ctx: SceneContext;
  piece: StructPieceId;
  id: 'animation' | 'state-tree';
  label: string;
  icon: IconName;
  on: ReadonlyState<boolean>;
  marked: ReadonlyState<boolean>;
  /** The name and the tip as they are now, from the button's own words. */
  name(label: string): ReadonlyState<string>;
  tip?(label: string): ReadonlyState<string>;
  toggle(): void;
}) {
  const { ctx, piece, id, marked } = props;
  const { pieces } = ctx.viewer.places;
  const on = () => ({ plugin: ctx.plugin, run: (cmd: string, args?: object) => ctx.viewer.run(cmd, args) });
  const watched = new Set<ReadonlyState<unknown>>();
  const row = () =>
    pieces.row(piece, { id, label: props.label, icon: props.icon, run: () => props.toggle() }, on, {
      watch: (s) => watched.add(s),
    });
  const now = row();
  // a press of the host's own has no state here
  const own = (pieces.of(piece) as ActionOverride | undefined)?.run !== undefined;
  const label = String(now?.label ?? props.label);
  return (
    <Show when={watched.size ? derive([...watched], row) : now}>
      {(item) => (
        <Button
          variant="ghost"
          size="sm"
          icon={item.icon}
          title={props.tip?.(label) ?? item.label}
          {...{ [`data-${id}-toggle`]: '' }}
          {...(own ? {} : { pressed: props.on })}
          aria-label={props.name(label)}
          data-changed={derive(marked, (c) => (c ? '' : undefined))}
          onClick={() => item.run?.()}
        />
      )}
    </Show>
  );
}

/** The state tree's button (`core.scene-toolbar.state-tree`): marked when a cell failed since it last showed. */
function StateTreeToggle(props: { ctx: SceneContext }) {
  const { ctx } = props;
  const tree = ctx.viewer.stateTree;
  if (!tree.there) return null;
  return (
    <PartToggle
      ctx={ctx}
      piece={StateTreeButton}
      id="state-tree"
      label="State tree"
      icon="list-tree"
      on={tree.on}
      marked={tree.changed}
      name={(label) => derive(tree.changed, (c) => (c ? ctx.around.changedLabel(label) : label))}
      toggle={() => tree.toggle()}
    />
  );
}

/** Animation's button (`core.scene-toolbar.animation`): marked while something plays, its tip says what. */
function AnimationToggle(props: { ctx: SceneContext }) {
  const { ctx } = props;
  const { animation } = ctx.viewer;
  if (!animation.there) return null;
  const said = (label: string) => derive(animation.playing, (p) => (p ? `${label}, playing: ${p}` : label));
  return (
    <PartToggle
      ctx={ctx}
      piece={AnimationButton}
      id="animation"
      label="Animation"
      icon="clapperboard"
      on={animation.on}
      marked={derive(animation.playing, (p) => p !== undefined)}
      name={said}
      tip={said}
      toggle={() => animation.toggle()}
    />
  );
}

/** Undo in a page's Scene (`core.scene-toolbar.undo`): a viewer has it in History, and the keys are nobody's guess. */
function Undo(props: { ctx: SceneContext }) {
  const { plugin, viewer } = props.ctx;
  if (!viewer.apart || !plugin.commands.get('history.undo') || viewer.places.pieces.out(UndoButton)) return null;
  const own = viewer.places.pieces.of(UndoButton) as ActionOverride | undefined;
  return (
    <Button
      variant="ghost"
      size="sm"
      icon={own?.icon ?? 'undo-2'}
      title={own?.label ?? 'Undo'}
      action={{ command: 'history.undo' }}
      source={plugin.commands as ActionSource}
      data-scene-undo=""
    />
  );
}
const UndoButton = 'core.scene-toolbar.undo' satisfies StructPieceId;

/** The state tree's part of the toolbar: Back to Scene's picked row, then its own tools as its chunk comes. */
function StateTreeBar(props: { tree: SceneContext['viewer']['stateTree'] }) {
  const { tree } = props;
  const row = tree.sceneRow;
  return (
    <>
      <Button
        variant="ghost"
        size="sm"
        icon="chevron-left"
        title={row ? derive(row, (l) => (l ? `Back to ${l}` : 'Back')) : 'Back'}
        data-state-tree-back=""
        onClick={() => tree.back()}
      />
      <Show when={tree.page} fallback={() => <span style="flex: 1;" />}>
        {(model) => {
          const code = StateTreeCode.value;
          return code ? <code.StateTreeTools model={model} /> : null;
        }}
      </Show>
    </>
  );
}

/**
 * The toolbar: Preset and Styles, then Search and Component options; Search takes their place while it is open, the
 * state tree's tools while that shows. The two parts' buttons (Animation, the state tree) stay at the end through all
 * three, so a press never moves the focus.
 */
function SceneToolbar(props: { model: SceneTreeModel; ctx: SceneContext }) {
  const { model, ctx } = props;
  const { stateTree, run } = ctx.viewer;
  const options = new State<HTMLElement | undefined>(undefined);
  // the command menu at a family's group (`view.open-commands`, viewer › Command menu), its sentences on what
  // is picked, or all when nothing is (viewer › Scene › Toolbar)
  const menu = (group: string) => {
    const target = model.familyTarget(group);
    void run('view.open-commands', target ? { group, values: { target } } : { group });
  };
  const shows = derive([stateTree.on, model.searching], (tree, search) =>
    tree ? 'state-tree' : search ? 'search' : 'tools',
  );
  // short of room their words go, never a button (viewer › Scene › Toolbar)
  const compact = new State(false);
  const family = (group: string, word: string, icon: IconName) =>
    opensCommands(ctx.plugin, { group }) ? (
      <Button
        variant="ghost"
        size="sm"
        icon={<Icon name={icon} />}
        title={derive(compact, (c) => (c ? word : undefined))}
        aria-label={word}
        onClick={() => menu(group)}
      >
        <span data-scene-word="">{word}</span>
      </Button>
    ) : null;
  const tools = () => (
    <>
      {family('preset', 'Preset', 'sparkles')}
      {family('styles', 'Styles', 'paintbrush')}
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
    </>
  );
  const search = () => {
    queueMicrotask(() => bar.querySelector('input')?.focus());
    return (
      <>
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
      </>
    );
  };
  const labels = { 'state-tree': 'State tree', search: 'Search the scene', tools: 'Scene' };
  const bar = (
    <ViewToolbar label={derive(shows, (s) => labels[s])}>
      <Show when={shows}>
        {(s) => (s === 'state-tree' ? <StateTreeBar tree={stateTree} /> : s === 'search' ? search() : tools())}
      </Show>
      <Undo ctx={ctx} />
      <AnimationToggle ctx={ctx} />
      <StateTreeToggle ctx={ctx} />
    </ViewToolbar>
  ) as HTMLElement;
  // again as what it shows changes
  const refit = fitCompact(bar, () => !isCut(bar), compact);
  onCleanup(listen(shows, refit));
  refit();
  bar.addEventListener('keydown', (e) => {
    if (e.key === 'Escape' && shows.value === 'search' && !model.query.value) model.closeSearch();
  });
  return (
    <>
      {bar}
      <Show when={options}>
        {(a) => <ComponentOptions ctx={ctx} anchor={a} onClose={() => options.set(undefined)} />}
      </Show>
    </>
  );
}

/**
 * Scene (viewer › Scene): the toolbar, then the tree and the lower half on one ratio of the room (ui's `ViewSplit`, the
 * lower half's share kept: `keptSplit`), each scrolling inside its part; the rows alone while the lower half is in an
 * element of its own.
 */
export const SceneView = domView<PanelContext>(({ ctx: given }) => {
  const ctx = sceneContext(given);
  const { stateTree, animation } = ctx.viewer;
  const models = sceneModels(ctx.viewer);
  const { tree, apart } = models;
  const focus = ctx.focus.subscribe((section) => section !== undefined && models.open(section, ctx.subject.value));
  onCleanup(() => focus.unsubscribe());
  const half = (own: () => HTMLElement) =>
    (
      <div style="display: contents;" data-scene-under="">
        <Show when={derive(apart, (is) => !is)}>{() => lowerHalf(ctx, own)}</Show>
      </div>
    ) as HTMLElement;
  const panel = (
    <div
      style="display: flex; flex-direction: column; flex: 1; height: 100%; min-height: 0;"
      data-scene-panel=""
      data-scene-apart={derive(apart, (is) => (is ? '' : undefined))}
      data-panel-fit={derive(apart, (is) => (is ? '' : undefined))}
    >
      <SceneToolbar model={tree} ctx={ctx} />
      <div data-scene-parts="">
        {/* alone in a page the rows are as tall as they are, to a panel's height, and never less than the empty words
            need (`theme.ts`) */}
        <div
          data-scene-size=""
          style={derive([tree.rows, stateTree.on], (rows, cells) => `--scene-rows: ${cells ? 99 : rows.length}`)}
        />
        <div data-scene-stack="">
          {/* hidden, not taken away, while the state tree shows: back, its scroll and its inspector are as they were, and
              a hidden one follows nothing (`activity`) */}
          <div style={derive(stateTree.on, (on) => (on ? 'display: none;' : PartStyle))} data-scene-rows="">
            {/* the tree and the inspector on one ratio of the pane (viewer › Scene › Inspector): folding or opening rows,
                or what the inspector shows, never moves the divider (the author: "i would like to ratio between the tree
                and inspect to stay the same so it the ui doesn't move") */}
            {activity(
              derive(stateTree.on, (on) => !on),
              () =>
                ViewSplit({
                  top: (<SceneTree model={tree} ctx={ctx} />) as HTMLElement,
                  bottom: half(() => pickedHalf(ctx, models)),
                  ...keptSplit(ctx, 'scene'),
                  label: 'Resize the inspector',
                  alone: apart,
                }),
            )}
          </div>
          <Show when={stateTree.on}>
            {() => (
              <div style={PartStyle} data-scene-state-tree="">
                <LazyPart code={StateTreeCode} what="The State tree">
                  {(m) => {
                    const { model, active, release } = stateTree.mount(() => m.stateTreeModel(ctx));
                    onActive(active);
                    onCleanup(release);
                    return (
                      <m.StateTreeBody model={model} split={keptSplit(ctx, 'stateTree')} lower={half} alone={apart} />
                    );
                  }}
                </LazyPart>
              </div>
            )}
          </Show>
        </div>
      </div>
    </div>
  ) as HTMLElement;
  models.rows = panel;
  if (ctx.viewer.apart) onCleanup(models.bringsWhatOpens(panel));
  onCleanup(() => {
    if (models.rows === panel) models.rows = undefined;
  });
  closesAnimation(panel, animation, models);
  // the focus was in what gives way: to the row it is about, else to the button that brings it back
  onCleanup(
    listen(stateTree.on, () => {
      const activeElement = focusedIn(panel);
      const toggle = panel.querySelector<HTMLElement>('[data-state-tree-toggle]');
      // the toolbar's other button stays
      if (activeElement?.closest('[data-animation-toggle]')) return;
      if (!activeElement || activeElement === toggle || !panel.contains(activeElement)) return;
      if (stateTree.on.value) return toggle?.focus();
      queueMicrotask(() => {
        flush(); // the rows shown again: hidden, they take no focus
        const row = panel.querySelector<HTMLElement>('[data-scene-rows] [role="treeitem"][tabindex="0"]');
        (row ?? toggle)?.focus({ preventScroll: true });
      });
    }),
  );
  return panel;
});
