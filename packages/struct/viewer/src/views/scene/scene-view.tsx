/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene as a rail tab (viewer › Scene): the toolbar (Preset and Styles open the command menu at their group; Search in
// the toolbar's place; Component options, the look's defaults in a popover), the tree, the inspector of the picked row
// at a fixed height. All state is `SceneTreeModel`'s and `SceneInspectorModel`'s; this only draws it, and every action
// is a command.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Button } from '@molstar/ui/components/button/button';
import { openContextMenu } from '@molstar/ui/components/context-menu/context-menu';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { ParamsEditors, ParamsForm } from '@molstar/ui/components/params/params-form';
import { Popover } from '@molstar/ui/components/popover/popover';
import { ScrollArea } from '@molstar/ui/components/scroll-area/scroll-area';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { Swatches } from '@molstar/ui/components/swatches/swatches';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { Tree, type TreeRowView } from '@molstar/ui/components/tree/tree';
import { domView, For, onCleanup, Show } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { SectionList } from '@molstar/ui/shell/section-list';
import type { ShellViewContext } from '@molstar/ui/shell/shell-model';
import { ViewEmpty, ViewRow, ViewStack, ViewToolbar } from '@molstar/ui/shell/view-frame';
import { LookParams, type LookValues, type SceneNode } from '@molstar/struct-plugin';
import type { StructViewContext } from '../../spec.js';
import { type NodeInspector, SceneInspectorModel } from './scene-inspector.js';
import { type SceneRow, SceneTreeModel } from './scene-tree.js';

/** Scene's own place in the rail. */
export const SceneId = 'core.tab.scene';
/** The inspector's height (px): fixed, so the tree above keeps its place as rows are picked. */
export const InspectorHeightPx = 320;

const GroupIcons: Record<string, IconName> = {
  trajectory: 'trajectory',
  entities: 'list',
  sequence: 'sequence',
  components: 'layers',
  other: 'folder-open',
  volumes: 'volume',
  particles: 'hexagon',
  shapes: 'shapes',
  measurements: 'ruler',
};

/** A row's kind icon (a representation's by its type, read from its label). */
function nodeIcon(n: SceneNode | undefined): IconName {
  switch (n?.kind) {
    case 'structure':
      return 'structure';
    case 'component':
      return 'box';
    case 'representation': {
      const l = n.label.toLowerCase();
      return l.includes('cartoon')
        ? 'cartoon'
        : l.includes('ball')
          ? 'ball-and-stick'
          : l.includes('spacefill')
            ? 'spacefill'
            : l.includes('surface')
              ? 'surface'
              : 'shapes';
    }
    case 'entity':
      return 'pick-entity';
    case 'chain':
      return 'pick-chain';
    case 'volume':
    case 'volume-representation':
      return 'volume';
    case 'measurement':
      return 'measure-distance';
    case 'shape':
      return 'shapes';
    default:
      return 'box';
  }
}

/** A type's icon on the strip. */
const TypeIcons: Record<string, IconName> = {
  cartoon: 'cartoon',
  'ball-and-stick': 'ball-and-stick',
  spacefill: 'spacefill',
  'molecular-surface': 'surface',
  'gaussian-surface': 'surface',
};

/** The editor registry's provider kinds of the full form's choices. */
const Providers: Readonly<Record<string, string>> = {
  type: 'representation',
  colorTheme: 'color-theme',
  sizeTheme: 'size-theme',
};

/** The eye: a ghost button that shows its state; a hidden one stays (a row state, not a hover). */
function Eye(props: { visible: ReadonlyState<boolean>; label: string; onClick(): void }) {
  return (
    <Button
      variant="ghost"
      size="xs"
      title={props.label}
      aria-label={props.label}
      rowState={derive(props.visible, (v) => !v)}
      onClick={(e: MouseEvent) => {
        e.stopPropagation();
        props.onClick();
      }}
      icon={
        <Show when={props.visible} fallback={() => <Icon name="eye-off" />}>
          {() => <Icon name="eye" />}
        </Show>
      }
    />
  );
}

/** A mark that is a state, not a button (its own look, loading): always shown, its meaning in its tooltip. */
function Mark(props: { icon: IconName; tip: string }) {
  return (
    <span data-tip={props.tip}>
      <Icon name={props.icon} size={12} label={props.tip} />
    </span>
  );
}

/** The menu at a point, over the viewer's root (the row's "…" and its right-click). */
/** Where each tree's last menu opened: its row (a rename from it opens over that row). */
const MenuRows = new WeakMap<SceneTreeModel, HTMLElement>();

/** The menu at a point, over the viewer's root (the row's "…" and its right-click). */
function menuAt(model: SceneTreeModel, row: SceneRow, anchor: HTMLElement, at: { x: number; y: number }) {
  const items = model.menu(row);
  if (!items.length) return;
  MenuRows.set(model, anchor.closest<HTMLElement>('[role="treeitem"]') ?? anchor);
  openContextMenu(anchor.closest<HTMLElement>('.msui-root') ?? document.body, at, items);
}

/** What a row shows: its icon, label, facts, the marks, the eye and "…"; the pointer over it lights its target. */
function rowView(model: SceneTreeModel, row: SceneRow): TreeRowView {
  if (row.type === 'loading') return { icon: 'loader-circle', label: 'Loading…', busy: true };
  if (row.type === 'show-all') return { label: model.label(row) };
  const node = row.id ? model.node(row.id) : undefined;
  const visible = model.visible(row);
  const label = model.label(row);
  const pending = node ? derive(node, (n) => n?.state === 'pending') : undefined;
  const own = model.ownLook(row);
  const hasMenu = row.type === 'node' && model.menu(row).length > 0;
  const trailing = (
    <span
      style="display: contents;"
      ref={(el: HTMLElement) =>
        queueMicrotask(() => {
          // the row is the tree's element: its hover is the row's target on the scene's surface
          const item = el.closest<HTMLElement>('[role="treeitem"]');
          item?.addEventListener('pointerenter', () => model.hover(row));
          item?.addEventListener('pointerleave', () => model.hover(undefined));
        })
      }
    >
      {pending ? <Show when={pending}>{() => <Mark icon="loader-circle" tip="Loading" />}</Show> : null}
      <Show when={own}>{() => <Mark icon="palette" tip="Has its own look" />}</Show>
      {visible ? (
        <Eye visible={visible} label={`Show or hide ${label.value}`} onClick={() => model.toggleVisible(row)} />
      ) : null}
      {hasMenu ? (
        <Button
          variant="ghost"
          size="xs"
          title={`More for ${label.value}`}
          icon={<Icon name="ellipsis" />}
          onClick={(e: MouseEvent) => {
            e.stopPropagation();
            const el = e.currentTarget as HTMLElement;
            const r = el.getBoundingClientRect();
            menuAt(model, row, el, { x: r.left, y: r.bottom });
          }}
        />
      ) : null}
    </span>
  );
  return {
    icon: row.type === 'node' ? nodeIcon(node?.value) : GroupIcons[row.group ?? row.section ?? ''],
    label,
    description: model.facts(row),
    muted: visible ? derive(visible, (v) => !v) : undefined,
    trailing,
  };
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
  const tree = () => (
    <Tree
      rows={model.rows}
      rowKey={(r) => r.key}
      level={(r) => r.level}
      expandable={(r) => r.expandable}
      expanded={model.expanded}
      onToggle={(r, open) => model.setOpen(r, open)}
      selected={model.picked}
      onPick={(r) => model.pick(r)}
      onActivate={(r) => model.activate(r)}
      onMenu={(r, at, el) => menuAt(model, r, el, at)}
      aria-label="Scene"
      edge
      render={(r) => rowView(model, r)}
    />
  );
  return (
    <div style="flex: 1; min-height: 0; display: flex; flex-direction: column;" ref={(el: HTMLElement) => (host = el)}>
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
  // the look as it is now (the defaults until read)
  void ctx.plugin.api.look?.get().then((r) => r.ok && r.value && form.load(r.value as LookValues as never));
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
  // the command menu at a family's group (MENU's `view.open` of the menu with its group)
  const menu = (group: string) => void ctx.viewer.run('view.open', { view: 'commands', context: { group } });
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

/** A structure's facts as plain rows. */
function StructureFacts(props: { ctx: StructViewContext; id: string }) {
  const facts = props.ctx.plugin.models.scene.facts(props.id);
  const n = (v: number) => v.toLocaleString('en-US');
  return (
    <Show when={derive(facts, (f) => (f === 'pending' ? undefined : f))}>
      {(f) => (
        <div class="msui-list">
          <ViewRow plain label="Atoms" description={n(f.atoms)} />
          <ViewRow plain label="Residues" description={n(f.residues)} />
          <ViewRow plain label="Chains" description={n(f.chains.length)} />
          <ViewRow plain label="Entities" description={n(f.entities.length)} />
          {f.models > 1 ? <ViewRow plain label="Models" description={n(f.models)} /> : null}
        </div>
      )}
    </Show>
  );
}

/** One node's inspector: the header, facts, the quick section, the full form, contributed sections. */
function NodeView(props: { i: NodeInspector; ctx: StructViewContext; editors: ParamsEditors }) {
  const { i, ctx } = props;
  const node = i.node;
  const n0 = node.value;
  const renaming = new State(false);
  const name = new State(n0.label);
  // a representation is named by its component ("Polymer"), its type by the caption below (B3)
  const scene = ctx.plugin.models.scene;
  const title = derive(node, (n) =>
    n.kind === 'representation' && n.parent ? (scene.get(n.parent)?.label ?? n.label) : n.label,
  );
  const typeLabel = derive(i.type, (t) => i.types.find((x) => x.value === t)?.label ?? t ?? '');
  const themes = derive(i.swatches, (s) => [s]);
  const sectionCtx: ShellViewContext = Object.assign(Object.create(ctx) as ShellViewContext, { subject: node });
  const header = (
    <ViewRow
      icon={nodeIcon(n0)}
      label={title}
      description={i.kind}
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
          {n0.kind === 'entity' || n0.kind === 'chain' ? null : (
            <Eye visible={derive(node, (n) => n.visible)} label="Show or hide" onClick={() => i.toggleVisible()} />
          )}
        </>
      }
    />
  );
  const full = (
    <div
      onFocusIn={() => i.setEditing(true)}
      onFocusOut={(e: FocusEvent) => {
        if (!(e.currentTarget as HTMLElement).contains(e.relatedTarget as Node | null)) i.setEditing(false);
      }}
    >
      {i.form ? (
        <ParamsForm
          form={i.form}
          editors={props.editors}
          describe={(path, param) => {
            // a choice's provider (`color-theme:chain-id`): an extension's editor claims its params by it
            const kind = Providers[path];
            const name = (i.form!.values.value[path] as { name?: string } | undefined)?.name;
            return param.type === 'mapped' && kind && name ? { provider: `${kind}:${name}` } : undefined;
          }}
        />
      ) : null}
    </div>
  );
  return (
    <ScrollArea>
      <ViewStack gap="sections">
        <div class="msui-list">{header}</div>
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
        {n0.kind === 'structure' ? <StructureFacts ctx={ctx} id={n0.id} /> : null}
        {i.types.length ? (
          <ViewStack gap="blocks">
            <div class="msui-block" style="display: grid;">
              <Segmented
                label="Type"
                valueLabel={typeLabel}
                options={i.types.map((t) => ({ value: t.value, label: t.label, icon: TypeIcons[t.value] ?? 'shapes' }))}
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
                      valueLabel={derive(i.theme, (t) => options.find((o) => o.value === t)?.label ?? t ?? '')}
                      options={options}
                      value={i.theme}
                      onChange={(t) => i.setTheme(t)}
                    />
                  </div>
                ) : (
                  <span />
                )
              }
            </For>
            {i.quick ? <ParamsForm form={i.quick} units={{ opacity: '%', size: '×' }} /> : null}
          </ViewStack>
        ) : null}
        {full}
        <SectionList shell={ctx.shell} slot="inspector-section" ctx={sectionCtx} collapsed variant="flat" />
      </ViewStack>
    </ScrollArea>
  );
}

/** The inspector at a fixed height: the picked node's, a hint when none is; it closes when the node goes (EC-37). */
function Inspector(props: { model: SceneInspectorModel; ctx: StructViewContext }) {
  const editors = new ParamsEditors();
  return (
    <section
      aria-label="Inspector"
      data-scene-inspector=""
      style={`height: ${InspectorHeightPx}px; flex: none; display: flex; flex-direction: column; min-height: 0;`}
    >
      <For
        each={derive(props.model.current, (c) => (c ? [c] : []))}
        by={(c) => c}
        fallback={() => <ViewEmpty>Pick a row to see it here.</ViewEmpty>}
      >
        {(i) => <NodeView i={i} ctx={props.ctx} editors={editors} />}
      </For>
    </section>
  );
}

/** The default Scene (a `rail-tab` part's view, `fill`: the tree fills, the inspector keeps its height). */
export const SceneView = domView<StructViewContext>(({ ctx }) => {
  const run = (id: string, args?: object) => ctx.viewer.run(id, args);
  const tree = new SceneTreeModel({ plugin: ctx.plugin, run });
  const inspector = new SceneInspectorModel({ plugin: ctx.plugin, run });
  onCleanup(() => {
    tree.dispose();
    inspector.dispose();
  });
  return (
    <div style="display: flex; flex-direction: column; height: 100%; min-height: 0;" data-scene-panel="">
      <SceneToolbar model={tree} ctx={ctx} />
      <SceneTree model={tree} ctx={ctx} />
      <Inspector model={inspector} ctx={ctx} />
    </div>
  );
});
