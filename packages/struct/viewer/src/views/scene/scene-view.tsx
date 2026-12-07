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
import { Button, passFocus } from '@molstar/ui/components/button/button';
import { openContextMenu } from '@molstar/ui/components/context-menu/context-menu';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { ParamsEditors, ParamsForm } from '@molstar/ui/components/params/params-form';
import { Popover } from '@molstar/ui/components/popover/popover';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { Swatches } from '@molstar/ui/components/swatches/swatches';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { selectionOfOne, Tree, type TreeRowView } from '@molstar/ui/components/tree/tree';
import { domView, For, on, onCleanup, Show } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { SectionList } from '@molstar/ui/shell/section-list';
import type { ShellViewContext } from '@molstar/ui/shell/shell-model';
import { PinnedHeader, RowMore, ViewEmpty, ViewRow, ViewStack, ViewToolbar } from '@molstar/ui/shell/view-frame';
import { viewPart } from '@molstar/ui/shell/view-frame';
import { ViewSplit } from '@molstar/ui/shell/view-split';
import { LookParams, type LookValues, type StructResult } from '@molstar/struct-plugin';
import type { StructViewContext } from '../../spec.js';
import { type NodeInspector, SceneInspectorModel } from './scene-inspector.js';
import { SourceView, StructureFacts } from './scene-source-view.js';
import { FocusKey, isRecentFocusKey, type SceneFocusHost } from './scene-focus.js';
import { DoubleClickMs } from './scene-pick.js';
import { inCascade } from './scene-cascade.js';
import { nodeIcon, type SceneRow, SceneTreeModel, shareScenePicked } from './scene-tree.js';
import { GroupInspectorOr } from '../sequence/group-inspector.js';
import { Eye } from './scene-eye.js';
import { resetEdits } from './inspector-reset.js';
import { frameRowContent } from '../trajectory/frame-row.js';
import { particleFrameRowContent } from '../particles/particle-frames.js';
import { representationThemeHelp } from '../looks/theme-help.js';
import { DensityOr, RowColor, VolumeSection, VolumeTypeIcons } from './scene-density-view.js';
import { ParticleSection } from '../particles/particle-section.js';
import { ParticleTypeIcons } from '../particles/particle-words.js';
import { menuRows } from '../../places.js';
import { sequenceOf } from '../sequence/sequence-band.js';
import { rowParts } from './scene-places.js';
import { placeOf } from './scene-other.js';
import { keptSplit } from '../kept-split.js';
import { SnfgGlyph } from './snfg.js';

/** A type's icon on the strip. */
const TypeIcons: Record<string, IconName> = {
  cartoon: 'cartoon',
  'ball-and-stick': 'ball-and-stick',
  spacefill: 'spacefill',
  'molecular-surface': 'surface',
  'gaussian-surface': 'surface',
  ...(VolumeTypeIcons as Record<string, IconName>),
  ...(ParticleTypeIcons as Record<string, IconName>),
};

/** The editor registry's provider kinds of the full form's choices. */
const Providers: Readonly<Record<string, string>> = {
  type: 'representation',
  colorTheme: 'color-theme',
  sizeTheme: 'size-theme',
};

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

/** An icon that follows its name (a representation's after a type change). */
function LiveIcon(props: { name: ReadonlyState<string> }) {
  return (
    <For each={derive(props.name, (n) => [n])} by={(n) => n}>
      {(n) => <Icon name={n as IconName} />}
    </For>
  );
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

/** A node's tree row, as the tree keys it (its id): what the header reads the row's state by. */
const nodeRow = (n: { id: string; kind: SceneRow['kind'] }): SceneRow => ({
  type: 'node',
  key: n.id,
  id: n.id,
  kind: n.kind,
  level: 0,
  expandable: false,
});

/**
 * The inspector header's eye (viewer › Scene › Inspector): the node's row's state and press, as the tree's. A parent's
 * (a component, a volume, a particle list) is the cascade's: hidden while anything under it is, a press showing all of
 * them, else hiding all; a leaf's its own node's, pressed through the inspector (it flips in the flush it is pressed).
 */
function headerEye(tree: SceneTreeModel, i: NodeInspector, name: ReadonlyState<string>) {
  const n = i.node.value;
  const row = nodeRow(n);
  if (!inCascade(n.kind, undefined))
    return <Eye visible={derive(i.node, (x) => x.visible)} name={name} onClick={() => i.toggleVisible()} />;
  // its busy state kept while its row is folded away or filtered out (the tree keeps only the rows it shows)
  onCleanup(tree.pending.hold(row.key));
  return (
    <Eye
      visible={tree.visible(row)!}
      name={name}
      onClick={() => void tree.toggleVisible(row)}
      busy={tree.pending.busy(row.key)}
    />
  );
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

/** Whether a parent's row draws while something under it is hidden; none outside the cascade (nothing under it). */
function someHidden(
  model: SceneTreeModel,
  row: SceneRow,
  visible: ReadonlyState<boolean> | undefined,
): ReadonlyState<boolean> | undefined {
  const cascaded = inCascade(row.type === 'node' ? row.kind : undefined, row.type === 'group' ? row.group : undefined);
  const own = visible && cascaded ? model.own(row) : undefined;
  return visible && own ? derive([own, visible], (o, v) => o && !v) : undefined;
}

/** A line with "some hidden" after it while `partly` says so. */
function withSomeHidden(line: ReadonlyState<string>, partly: ReadonlyState<boolean> | undefined) {
  if (!partly) return line;
  return derive([line, partly], (l, p) => (p ? (l ? `${l} · ${SomeHidden}` : SomeHidden) : l));
}

/** A parent's line while it draws and something under it is hidden. */
const SomeHidden = 'some hidden';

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

/** The look's defaults (F-LOOK-1) as the one form; each change runs `look.set` with that key. */
function ComponentOptions(props: { ctx: StructViewContext; anchor: HTMLElement; onClose(): void }) {
  const { ctx } = props;
  const form = new ParamsFormModel(LookParams as unknown as PD.Params, PD.getDefaultValues(LookParams) as never, {
    onChange: (next, changed) =>
      void ctx.viewer.run('look.set', { values: { [changed]: (next as Record<string, unknown>)[changed] } }),
  });
  // the look as it is now (the defaults until read), and again after any other run while open (an undo)
  const read = () =>
    void ctx.plugin.api.look?.get().then((r) => r.ok && r.value && form.load(r.value as LookValues as never));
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

/** One node's inspector: the header, facts, the quick section, the full form, contributed sections. */
function NodeView(props: {
  i: NodeInspector;
  ctx: StructViewContext;
  editors: ParamsEditors;
  elsewhere: (node: string) => (path: string, param: PD.Any) => (() => void) | undefined;
  tree: SceneTreeModel;
  run: SceneFocusHost['run'];
}) {
  const { i, ctx } = props;
  const node = i.node;
  const n0 = node.value;
  const renaming = new State(false);
  const name = new State(n0.label);
  // a representation is named by its component ("Polymer"), its type by the caption below (B3)
  const scene = ctx.plugin.models.scene;
  // a type off the strip (Putty) by its label in the definition's list (the catalog's), never its name
  const typeLabel = derive(
    i.type,
    (t) => i.types.find((x) => x.value === t)?.label ?? optionLabel(i, 'type', t) ?? t ?? '',
  );
  const volumeRepr = n0.kind === 'volume-representation'; // titled by its type (viewer › Volume › Inspector)
  // a particle representation is titled by its list, as a structure's by its component (viewer › Particles)
  const byParent = (k: string) => k === 'representation' || k === 'particles-representation';
  const title = derive([node, typeLabel], (n, t) =>
    volumeRepr ? t : byParent(n.kind) && n.parent ? (scene.get(n.parent)?.label ?? n.label) : n.label,
  );
  const themes = derive(i.swatches, (s) => [s]);
  // the chosen theme's help under the full form's Color theme row (v5's theme help, viewer › Looks › Theme help): its
  // description, its legend over what this representation draws, its Show on canvas; the quick section has none
  const colorHelp = n0.kind === 'representation' ? representationThemeHelp(ctx.plugin, n0.id, props.run) : undefined;
  const sectionCtx: ShellViewContext = Object.assign(Object.create(ctx) as ShellViewContext, { subject: node });
  const header = (
    <ViewRow
      icon={<LiveIcon name={derive(node, nodeIcon)} />}
      label={title}
      // its kind, and "some hidden" as its row's line says it (viewer › Scene › Inspector)
      description={withSomeHidden(
        new State(i.kind),
        someHidden(props.tree, nodeRow(n0), props.tree.visible(nodeRow(n0))),
      )}
      trailing={
        <>
          {n0.kind === 'component' ? (
            <Button
              variant="ghost"
              size="xs"
              title="Rename"
              icon={<Icon name="pencil" />}
              onClick={() => {
                name.set(node.value.label);
                renaming.set(!renaming.value);
              }}
            />
          ) : null}
          {/* the reset before the eye, only while a param differs from its default (styles §8.5): one gesture, one
              undo step */}
          {i.form ? (
            <Show when={derive(i.values, (v) => resetEdits(i.form!.params, v).length > 0 || undefined)}>
              {() => (
                <Button
                  variant="ghost"
                  size="xs"
                  title="Reset to the defaults (the type and colors kept)"
                  icon={<Icon name="rotate-ccw" />}
                  onClick={(e: MouseEvent) => {
                    // the reset goes once nothing differs: the focus to the eye beside it first (ui's passFocus)
                    const self = e.currentTarget as HTMLElement;
                    passFocus(self, () => self.nextElementSibling as HTMLElement | null);
                    const edits = resetEdits(i.form!.params, i.values.value);
                    i.beginGesture();
                    for (const e of edits) void i.edit(e.path, e.value);
                    i.endGesture();
                  }}
                />
              )}
            </Show>
          ) : null}
          {headerEye(props.tree, i, title)}
        </>
      }
    />
  );
  const quick = i.types.length ? (
    <ViewStack gap="blocks">
      <div class="msui-block" style="display: grid;">
        <Segmented
          label={volumeRepr ? 'Show as' : 'Type'}
          valueLabel={typeLabel}
          options={i.types.map((t) => ({
            value: t.value,
            label: t.label,
            icon: TypeIcons[t.value] ?? 'shapes',
            ...(t.disabled ? { disabled: t.disabled } : {}),
          }))}
          value={i.type}
          iconOnly
          size="lg"
          onChange={(t) => i.setType(t)}
        />
      </div>
      <For each={themes} by={(s) => s}>
        {(options) =>
          options.length ? (
            <div class="msui-block" style="display: grid;">
              <Swatches
                label="Color"
                valueLabel={derive(
                  i.theme,
                  (t) => options.find((o) => o.value === t)?.label ?? optionLabel(i, 'colorTheme', t) ?? t ?? '',
                )}
                options={options}
                value={i.theme}
                onChange={(t) => i.setTheme(t)}
                // the Uniform tile painted with its color; picked, a press opens its picker (ui's Swatches `color`)
                color={{ value: i.uniform, onChange: (c) => i.setUniform(c) }}
              />
            </div>
          ) : (
            <span />
          )
        }
      </For>
      <For each={derive(i.quick, (q) => (q ? [q] : []))} by={(q) => q}>
        {(q) => <ParamsForm form={q} units={{ opacity: '%', size: '×' }} />}
      </For>
    </ViewStack>
  ) : null;
  const full = i.form ? (
    <ParamsForm
      form={i.form}
      editors={props.editors}
      elsewhere={props.elsewhere(n0.id)}
      describe={(path, param) => {
        // a choice's provider (`color-theme:chain-id`): an extension's editor claims its params by it
        const kind = Providers[path];
        const name = (i.form!.values.value[path] as { name?: string } | undefined)?.name;
        return param.type === 'mapped' && kind && name ? { provider: `${kind}:${name}` } : undefined;
      }}
      help={(path) => (path === 'colorTheme' ? colorHelp : undefined)}
    />
  ) : null;
  // the forms' rows edit by transactions of their own (params §2–4: a slider's drag one step, a held row never
  // overwritten); what comes from elsewhere loads in place at once (no whole-form hold)
  // a press on what is no form row (the swatches' picker, a volume's histogram) is a gesture until its release: it
  // begins before the press reaches its control (capture: a histogram's drag runs at the press itself); its
  // end is heard on capture too (a control that stops the release still ends it) and taken after the release's own
  // handlers, a task later (the drag's last run, where it was let go, is the gesture's)
  // a second pointer down while a press is open ends the open one first (`beginGesture`), its listeners dropped; a
  // press ends at its own pointer's release only
  let release: (() => void) | undefined;
  let open: string | undefined;
  // unmounted mid-press: its listeners go and its press is put back (the inspector's dispose cancels it too)
  onCleanup(() => {
    release?.();
    if (open) i.endGesture(true, open);
  });
  const begin = (down: PointerEvent) => {
    release?.();
    const gesture = i.beginGesture();
    open = gesture;
    const end = (e: PointerEvent) => {
      if (e.pointerId !== down.pointerId) return;
      release?.();
      // a pointercancel puts the press's edits back (params §4)
      setTimeout(() => {
        if (open === gesture) open = undefined;
        i.endGesture(e.type === 'pointercancel', gesture);
      }, 0);
    };
    release = () => {
      window.removeEventListener('pointerup', end, true);
      window.removeEventListener('pointercancel', end, true);
      release = undefined;
    };
    window.addEventListener('pointerup', end, true);
    window.addEventListener('pointercancel', end, true);
  };
  const edits = (
    <div style="display: grid;" ref={(el: HTMLElement) => on(el, 'pointerdown', begin, { capture: true })}>
      {quick}
      <VolumeSection i={i} tree={props.tree} run={props.run} />
      <ParticleSection i={i} plugin={ctx.plugin} run={props.run} />
      {full}
    </div>
  );
  // the header stays while the inspector's body scrolls (ui's `PinnedHeader`, shell §3.1)
  return (
    <PinnedHeader
      header={
        <ViewStack gap="blocks">
          <div>{header}</div>
          <Show when={renaming}>
            {() => {
              const bar = (
                <ViewToolbar label="Rename">
                  <TextInput value={name} onInput={(v) => name.set(v)} aria-label="Component name" />
                </ViewToolbar>
              ) as HTMLElement;
              bar.addEventListener('keydown', (e) => {
                if (e.key === 'Enter') {
                  i.rename(name.value);
                  renaming.set(false);
                } else if (e.key === 'Escape') renaming.set(false);
              });
              queueMicrotask(() => bar.querySelector('input')?.focus());
              return bar;
            }}
          </Show>
        </ViewStack>
      }
    >
      <ViewStack gap="sections">
        {n0.kind === 'structure' ? <StructureFacts ctx={ctx} id={n0.id} /> : null}
        {i.source ? <SourceView source={i.source} /> : null}
        {edits}
        <SectionList shell={ctx.shell} slot="inspector-section" ctx={sectionCtx} collapsed variant="concise" />
      </ViewStack>
    </PinnedHeader>
  );
}

/** `plugin.commands.run` by an id held as text, with the run's options. */
interface PersonRun {
  run(id: string, args: object, options: { origin: 'person'; gesture?: string }): Promise<StructResult>;
}

/**
 * Where a param the form draws no control for is edited (EC-248): the node's cell in the state tree, where every
 * param of it is (`view.open` of the state tree at the node and path); none without the state tree's commands.
 */
export function whereItLives(ctx: StructViewContext) {
  return (node: string) => (path: string) =>
    ctx.plugin.commands.get('state.update') === undefined
      ? undefined
      : () => void ctx.viewer.run('view.open', { view: 'state-tree', context: { node, path } });
}

let focusChunk: Promise<typeof import('./scene-focus-view.js')> | undefined;
/** The Focus inspector's chunk (the tests preload it): the app's start carries none of it. */
export const loadFocusView = () => (focusChunk ??= import('./scene-focus-view.js'));

/** A Focus row's inspector (the focused row's, a recent one's), drawn once its chunk is in. */
function LazyFocusView(props: {
  tree: SceneTreeModel;
  ctx: StructViewContext;
  run: SceneFocusHost['run'];
  picked: string;
}) {
  const chunk = new State<typeof import('./scene-focus-view.js') | undefined>(undefined);
  void loadFocusView().then((m) => chunk.set(m));
  return (
    <Show when={chunk}>
      {(m) =>
        props.picked === FocusKey
          ? m.FocusView(props)
          : m.RecentFocusView({ tree: props.tree, ctx: props.ctx, recentKey: props.picked })
      }
    </Show>
  );
}

/**
 * The inspector, the part under the tree (viewer › Scene › Inspector: ui's `ViewSplit`, one ratio of the pane): the
 * picked node's, a hint when none is; it closes when the node goes (EC-37).
 */
function Inspector(props: {
  model: SceneInspectorModel;
  tree: SceneTreeModel;
  ctx: StructViewContext;
  run: SceneFocusHost['run'];
}) {
  // the viewer's one registry: an extension's editors draw here too (viewer › Places, Editor)
  const editors = props.ctx.viewer.editors;
  const elsewhere = whereItLives(props.ctx);
  const view = { ctx: props.ctx, editors, elsewhere, tree: props.tree, run: props.run };
  const nodes = () => (
    <GroupInspectorOr
      picked={props.tree.picked}
      ctx={props.ctx}
      run={props.run}
      fallback={() => (
        <For
          each={derive(props.model.current, (c) => (c ? [c] : []))}
          by={(c) => c}
          fallback={() => <ViewEmpty>Pick a row to see it here.</ViewEmpty>}
        >
          {(i) => <NodeView i={i} {...view} />}
        </For>
      )}
    />
  );
  // an other row picked: its own inspector, drawn anew when its row is (a placeholder's entry loaded over it)
  const tree = props.tree;
  const other = derive([tree.picked, tree.rows], (p) => (placeOf(p) && tree.rowOf(p!)?.place ? [tree.rowOf(p!)!] : []));
  const orNodes = () => (
    <For each={other} by={(r) => r} fallback={nodes}>
      {(r) => tree.other.rows!.inspector(r, props.ctx)}
    </For>
  );
  return (
    <section aria-label="Inspector" data-scene-inspector="" {...viewPart(true)} style="box-sizing: border-box;">
      <For
        each={derive(props.tree.picked, (p) => (p === FocusKey || isRecentFocusKey(p) ? [p] : []))}
        by={(p) => p}
        fallback={() => <DensityOr tree={props.tree} fallback={orNodes} />}
      >
        {(p) => <LazyFocusView tree={props.tree} ctx={props.ctx} run={props.run} picked={p} />}
      </For>
    </section>
  );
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

/** A choice's label in the full form's list of a mapped param (the plugin's catalog): a caption for one off the strip. */
function optionLabel(i: NodeInspector, param: string, value: string | undefined): string | undefined {
  const select = (i.form?.params[param] as { select?: { options: readonly (readonly [string, string])[] } } | undefined)
    ?.select;
  return select?.options.find(([v]) => v === value)?.[1];
}
