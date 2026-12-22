/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's inspector (viewer › Scene › Inspector): the part under the tree, a node's view, its header's eye.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { LegendView } from '@molstar/ui/components/legend/color-legend';
import { Button, passFocus } from '@molstar/ui/components/button/button';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { ParamsEditors, ParamsForm } from '@molstar/ui/forms/params/params-form';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { Swatches } from '@molstar/ui/components/swatches/swatches';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { For, on, onCleanup, Show } from '@molstar/ui/dom';
import { SectionList } from '@molstar/ui/shell/section-list';
import type { ShellViewContext } from '@molstar/ui/shell/shell-model';
import { PinnedHeader } from '@molstar/ui/components/view/pinned-header';
import { ViewEmpty, viewPart, ViewStack, ViewToolbar } from '@molstar/ui/components/view/blocks';
import { ViewRow } from '@molstar/ui/components/view/row';
import type { StructViewContext } from '../../spec.js';
import { type NodeInspector, SceneInspectorModel } from './scene-inspector.js';
import { SourceView, StructureFacts } from './scene-source-view.js';
import { FocusKey, isRecentFocusKey, type SceneFocusHost } from './scene-focus.js';
import { inCascade } from './scene-cascade.js';
import { nodeIcon, type SceneRow, SceneTreeModel } from './scene-tree.js';
import { GroupInspectorOr } from '../sequence/group-inspector.js';
import { Eye } from './scene-eye.js';
import { resetEdits } from './inspector-reset.js';
import { representationThemeHelp } from '../looks/theme-help.js';
import { DensityOr, VolumeSection, VolumeTypeIcons } from './scene-density-view.js';
import { ParticleSection } from '../particles/particle-section.js';
import { ParticleTypeIcons } from '../particles/particle-words.js';
import { placeOf } from './scene-other.js';
import { LiveIcon, someHidden, withSomeHidden } from './scene-shared.js';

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
        {(q) => <ParamsForm form={q} units={{ opacity: '%', size: '×' }} legend={LegendView} />}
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
      legend={LegendView}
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
export function Inspector(props: {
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

/** A choice's label in the full form's list of a mapped param (the plugin's catalog): a caption for one off the strip. */
function optionLabel(i: NodeInspector, param: string, value: string | undefined): string | undefined {
  const select = (i.form?.params[param] as { select?: { options: readonly (readonly [string, string])[] } } | undefined)
    ?.select;
  return select?.options.find(([v]) => v === value)?.[1];
}
