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
import { FormGroup, FormGroupSection, ParamsEditors, ParamsForm } from '@molstar/ui/components/params/params-form';
import { Popover } from '@molstar/ui/components/popover/popover';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { Swatches } from '@molstar/ui/components/swatches/swatches';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { Tree, type TreeRowView } from '@molstar/ui/components/tree/tree';
import { type Child, domView, For, onCleanup, Show } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { SectionList } from '@molstar/ui/shell/section-list';
import type { ShellViewContext } from '@molstar/ui/shell/shell-model';
import {
  PinnedHeader,
  ViewDivider,
  ViewEmpty,
  ViewHeading,
  ViewRow,
  ViewStack,
  ViewToolbar,
} from '@molstar/ui/shell/view-frame';
import { SnfgGlyph } from '@molstar/ui/components/icon/snfg';
import { LookParams, type LookValues, type StructResult } from '@molstar/struct-plugin';
import type { StructViewContext } from '../../spec.js';
import { type NodeInspector, SceneInspectorModel } from './scene-inspector.js';
import type { StructureSource } from './scene-source.js';
import { FocusKey, FocusOptionsModel, FocusSurroundingsModel, type SceneFocusHost } from './scene-focus.js';
import { nodeIcon, type SceneRow, SceneTreeModel } from './scene-tree.js';
import { GroupInspectorOr } from '../sequence/group-inspector.js';
import { Eye } from './scene-eye.js';
import { frameRowContent } from '../trajectory/frame-row.js';
import { ThemeHelp, themeHelp } from '../looks/theme-help.js';
import { ColorTile } from '@molstar/ui/components/swatches/swatches';
import type { VolumeRows } from '../volume/volume-rows.js';
import { densityOf, VolumeTypeIcons } from '../volume/volume-words.js';

/** Scene's own place in the rail. */
export const SceneId = 'core.tab.scene';
/** The inspector's height (px): fixed, so the tree above keeps its place as rows are picked. */
export const InspectorHeightPx = 320;

/** A type's icon on the strip. */
const TypeIcons: Record<string, IconName> = {
  cartoon: 'cartoon',
  'ball-and-stick': 'ball-and-stick',
  spacefill: 'spacefill',
  'molecular-surface': 'surface',
  'gaussian-surface': 'surface',
  ...(VolumeTypeIcons as Record<string, IconName>),
};

/** The volume inspectors' chunk, loaded on the first open of a volume's or a Density's row (viewer › Volume). */
const loadVolumeViews = () => import('../volume/volume-view.js');
type VolumeViews = Awaited<ReturnType<typeof loadVolumeViews>>;

/** What the volume chunk draws, once it is loaded (made in the region's scope: an element after an await has none). */
function LazyVolume(props: { draw(v: VolumeViews): Child }) {
  const loaded = new State<VolumeViews | undefined>(undefined);
  void loadVolumeViews().then((v) => loaded.set(v));
  return <Show when={loaded}>{(v) => props.draw(v)}</Show>;
}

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
  if (row.type === 'show-all') return { label: model.label(row) };
  const node = row.id ? model.node(row.id) : undefined;
  const visible = model.visible(row);
  const label = model.label(row);
  const pending = node ? derive(node, (n) => n?.state === 'pending') : undefined;
  const own = model.ownLook(row);
  const color = model.color(row);
  const trailing = (
    <span style="display: contents;" data-scene-key={row.key}>
      {color ? (
        <Show when={color}>{(c) => <ColorTile colors={[c]} label={derive(label, (l) => `Color of ${l}`)} />}</Show>
      ) : null}
      {pending ? <Show when={pending}>{() => <Mark icon="loader-circle" tip="Loading" />}</Show> : null}
      <Show when={own}>{() => <Mark icon="palette" tip="Has its own look" />}</Show>
      {visible ? (
        <Eye
          visible={visible}
          label={derive(label, (l) => `Show or hide ${l}`)}
          onClick={() => model.toggleVisible(row)}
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
      {model.hasMenu(row) ? (
        <Button
          variant="ghost"
          size="xs"
          title={derive(label, (l) => `More for ${l}`)}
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
  // the frame row (viewer › Trajectory): the frames' row in place of its label, its name still the row's
  const frame =
    row.type === 'group' && row.group === 'trajectory'
      ? frameRowContent(model.host.plugin, row.structure!, (id, args) => model.host.run(id, args))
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
      onPick={(r, e) => model.pick(r, e.shiftKey)}
      onActivate={(r) => model.activate(r)}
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
      style="flex: 1; min-height: 0; display: flex; flex-direction: column;"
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

/** The words for a custom property's state (its row's description). */
const PropertyStates: Readonly<Record<string, string>> = {
  absent: 'Not computed',
  computing: 'Computing…',
  ready: 'Computed',
  failed: 'Failed',
};

/**
 * A structure's source (v5's Source panel, viewer › Scene › Inspector › Source): its type (the model, an assembly,
 * symmetry), the model of several, and its custom properties, each computed on a press.
 */
function SourceView(props: { source: StructureSource }) {
  const { source } = props;
  return (
    <ViewStack gap="blocks">
      <ViewHeading>Source</ViewHeading>
      {/* the hierarchy, the type, the model and the properties on one pair of columns (viewer › Layout L2); Apply under
          its form */}
      <FormGroup>
        {source.hierarchy ? <ParamsForm form={source.hierarchy} /> : null}
        {source.hierarchy ? (
          <div class="msui-block" style="display: flex; justify-content: end;">
            <Button
              variant="ghost"
              size="sm"
              title="Apply the hierarchy preset"
              onClick={() => void source.applyHierarchy()}
            >
              Apply
            </Button>
          </div>
        ) : null}
        {source.type ? <ParamsForm form={source.type} /> : null}
        <For each={derive(source.model, (m) => (m ? [m] : []))} by={(m) => m}>
          {(m) => <ParamsForm form={m} />}
        </For>
        <Show when={derive(source.properties, (p) => (p.length ? p : undefined))}>
          {(rows) => (
            <FormGroupSection label="Custom properties">
              {rows.map((p) => (
                <>
                  <ViewRow
                    plain
                    label={p.label}
                    description={p.issue?.message ?? PropertyStates[p.state] ?? p.state}
                    trailing={
                      p.state === 'computing' ? null : (
                        <Button
                          variant="ghost"
                          size="xs"
                          rowState
                          title={`${p.state === 'ready' ? 'Compute again' : 'Compute'} ${p.label}`}
                          onClick={() => void source.compute(p.id)}
                        >
                          {p.state === 'ready' ? 'Apply' : 'Compute'}
                        </Button>
                      )
                    }
                  />
                  {p.form ? <ParamsForm form={p.form} /> : null}
                </>
              ))}
            </FormGroupSection>
          )}
        </Show>
      </FormGroup>
    </ViewStack>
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
  const typeLabel = derive(i.type, (t) => i.types.find((x) => x.value === t)?.label ?? t ?? '');
  // a volume representation has no name of its own: its title is its type (viewer › Volume › Inspector)
  const volumeRepr = n0.kind === 'volume-representation';
  const title = volumeRepr
    ? typeLabel
    : derive(node, (n) =>
        n.kind === 'representation' && n.parent ? (scene.get(n.parent)?.label ?? n.label) : n.label,
      );
  const themes = derive(i.swatches, (s) => [s]);
  // the chosen theme's help under the Color row (v5's theme help): its description and legend, with its params
  const themeParams = i.form
    ? derive(
        i.form.values,
        (v) => ((v as Record<string, unknown>).colorTheme as { params?: object } | undefined)?.params,
      )
    : undefined;
  const help = derive([i.theme, themeParams ?? i.theme], (t, p) =>
    themeHelp(ctx.plugin, t, scene.structureOf(n0.id), typeof p === 'object' ? p : undefined),
  );
  const sectionCtx: ShellViewContext = Object.assign(Object.create(ctx) as ShellViewContext, { subject: node });
  const header = (
    <ViewRow
      icon={<LiveIcon name={derive(node, nodeIcon)} />}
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
          <Eye visible={derive(node, (n) => n.visible)} label="Show or hide" onClick={() => i.toggleVisible()} />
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
                // the Uniform tile painted with its color; picked, a press opens its picker (ui's Swatches `color`)
                color={{ value: i.uniform, onChange: (c) => i.setUniform(c) }}
              />
              <ThemeHelp plugin={ctx.plugin} help={help} />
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
    />
  ) : null;
  // a volume's own: a representation's plane, level or curve; a map's facts; a channel's source (the chunk's)
  const rows = props.tree.volumes;
  const volumeBody = !rows ? null : volumeRepr ? (
    <LazyVolume draw={(v) => <v.VolumeReprBody i={i} rows={rows} run={props.run} />} />
  ) : n0.kind === 'volume' ? (
    <LazyVolume draw={(v) => <v.VolumeFacts id={n0.id} rows={rows} />} />
  ) : n0.kind === 'density-channel' ? (
    <LazyVolume
      draw={(v) => {
        const structure = scene.structureOf(n0.id);
        return (
          <v.ChannelFacts
            structure={structure}
            rows={rows}
            openDensity={() => structure && props.tree.pickNode(`density:${structure}`)}
          />
        );
      }}
    />
  ) : null;
  // a press in the quick section or the full form is a gesture until its release (a slider's drag: one undo step)
  // the full form holds what comes from elsewhere while the focus is in it (EC-42); the quick section's own edits are
  // whole runs (a tile, a type), so the full form shows their result at once: one state (L1)
  const fullHeld = full ? (
    <div
      style="display: grid;"
      onFocusIn={() => i.setEditing(true)}
      onFocusOut={(e: FocusEvent) => {
        if (!(e.currentTarget as HTMLElement).contains(e.relatedTarget as Node | null)) i.setEditing(false);
      }}
    >
      {full}
    </div>
  ) : null;
  const edits = (
    <div
      style="display: grid;"
      onPointerDown={() => {
        i.beginGesture();
        const end = () => {
          window.removeEventListener('pointerup', end, true);
          window.removeEventListener('pointercancel', end, true);
          i.endGesture();
        };
        window.addEventListener('pointerup', end, true);
        window.addEventListener('pointercancel', end, true);
      }}
    >
      {quick}
      {volumeBody}
      {fullHeld}
    </div>
  );
  // the header stays while the inspector's body scrolls (ui's `PinnedHeader`, shell §3.1)
  return (
    <PinnedHeader
      header={
        <ViewStack gap="blocks">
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
        </ViewStack>
      }
    >
      <ViewStack gap="sections">
        {n0.kind === 'structure' ? <StructureFacts ctx={ctx} id={n0.id} /> : null}
        {i.source ? <SourceView source={i.source} /> : null}
        {edits}
        <SectionList shell={ctx.shell} slot="inspector-section" ctx={sectionCtx} collapsed variant="flat" />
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

/**
 * The Focus row's inspector (viewer › Scene › Focus): what is focused, Keep this view and Unfocus in the header, the
 * focus's options as the one form (each change a `focus.set` of the same target).
 */
function FocusView(props: { tree: SceneTreeModel; ctx: StructViewContext; run: SceneFocusHost['run'] }) {
  const options = new FocusOptionsModel({ plugin: props.ctx.plugin, run: props.run });
  onCleanup(() => options.dispose());
  const label = derive(props.tree.focus!.current, (c) => c?.label ?? '');
  return (
    <PinnedHeader
      header={
        <div class="msui-list">
          <ViewRow
            icon="focus"
            label={label}
            description="Focus"
            trailing={
              <>
                {props.tree.focus!.actions().map((a) => (
                  <Button
                    variant="ghost"
                    size="xs"
                    title={a.label}
                    aria-label={a.label}
                    icon={<Icon name={a.icon!} />}
                    onClick={() => a.run()}
                  />
                ))}
              </>
            }
          />
        </div>
      }
    >
      {/* the focus's options and its surroundings' params on one pair of columns (viewer › Layout L2) */}
      <FormGroup>
        <ParamsForm form={options.form} units={{ surroundings: 'Å' }} />
        <FocusSurroundings ctx={props.ctx} run={props.run} />
      </FormGroup>
    </PinnedHeader>
  );
}

/**
 * The surroundings' drawing (viewer › Scene › Focus): on, its switch and v5's params; off, said, with Turn on. Both
 * through the generic behavior commands Settings uses.
 */
function FocusSurroundings(props: { ctx: StructViewContext; run: SceneFocusHost['run'] }) {
  const model = new FocusSurroundingsModel({ plugin: props.ctx.plugin, run: props.run });
  onCleanup(() => model.dispose());
  return (
    <FormGroupSection label="Surroundings">
      {/* the switch first, on or off: always at the top of the section */}
      <ViewRow
        icon="focus"
        label="Surroundings"
        description={derive(model.on, (on) => (on ? 'drawn' : 'off: not drawn'))}
        trailing={
          <Button variant="ghost" size="xs" onClick={() => void model.set(!model.on.value)}>
            {derive(model.on, (on) => (on ? 'Turn off' : 'Turn on'))}
          </Button>
        }
      />
      <Show when={derive(model.on, (on) => on === true)}>
        {() => <Show when={model.form}>{(form) => <ParamsForm form={form} />}</Show>}
      </Show>
    </FormGroupSection>
  );
}

/** The inspector at a fixed height: the picked node's, a hint when none is; it closes when the node goes (EC-37). */
function Inspector(props: {
  model: SceneInspectorModel;
  tree: SceneTreeModel;
  ctx: StructViewContext;
  run: SceneFocusHost['run'];
}) {
  const editors = new ParamsEditors();
  const elsewhere = whereItLives(props.ctx);
  return (
    <section
      aria-label="Inspector"
      data-scene-inspector=""
      style={`height: ${InspectorHeightPx}px; box-sizing: border-box; flex: none; display: flex; flex-direction: column; min-height: 0;`}
    >
      <Show
        when={derive(props.tree.picked, (p) => p === FocusKey || densityOf(p) !== undefined)}
        fallback={() => (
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
                {(i) => (
                  <NodeView
                    i={i}
                    ctx={props.ctx}
                    editors={editors}
                    elsewhere={elsewhere}
                    tree={props.tree}
                    run={props.run}
                  />
                )}
              </For>
            )}
          />
        )}
      >
        {() => (
          // one view a picked key: another structure's Density is another view
          <For each={derive(props.tree.picked, (p) => (p ? [p] : []))} by={(p) => p}>
            {(p) => {
              const structure = densityOf(p);
              const rows: VolumeRows | undefined = props.tree.volumes;
              if (structure === undefined || !rows)
                return <FocusView tree={props.tree} ctx={props.ctx} run={props.run} />;
              return <LazyVolume draw={(v) => <v.DensityView structure={structure} rows={rows} />} />;
            }}
          </For>
        )}
      </Show>
    </section>
  );
}

/** The default Scene (a `rail-tab` part's view, `fill`: the tree fills, the inspector keeps its height). */
export const SceneView = domView<StructViewContext>(({ ctx }) => {
  // as the person's, a drag's runs one gesture (one undo step, `coalesce`)
  const run = (id: string, args: object = {}, options?: { gesture?: string }) =>
    (ctx.plugin.commands as unknown as PersonRun).run(id, args, { origin: 'person', ...options });
  const tree = new SceneTreeModel({ plugin: ctx.plugin, run });
  const inspector = new SceneInspectorModel({ plugin: ctx.plugin, run }, tree.picked, (id) => tree.node(id));
  onCleanup(() => {
    tree.dispose();
    inspector.dispose();
  });
  return (
    <div style="display: flex; flex-direction: column; height: 100%; min-height: 0;" data-scene-panel="">
      <SceneToolbar model={tree} ctx={ctx} />
      <SceneTree model={tree} ctx={ctx} />
      {/* the tree and the inspector apart: the shell's hairline, the inspector's header a step below it */}
      <ViewDivider />
      <Inspector model={inspector} tree={tree} ctx={ctx} run={run} />
    </div>
  );
});
