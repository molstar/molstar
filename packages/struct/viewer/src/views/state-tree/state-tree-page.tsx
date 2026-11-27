/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The state tree page (viewer › State tree): the plugin's cells as a virtual tree (a row: the kind's icon, the label,
// its marks, the eye, "…"; no transformer id) beside the picked cell's column (its label and kind, the eye, "…", its
// error with Retry, its params as a draft committed by Update, its details), or the form of what is being added under a
// cell. The toolbar: the filter, the failed count, Add (under the root). Below `viewerSpec.stateTree.splitBelowPx` of
// the page the column is a sheet over the tree. All state is `StateTreePageModel`'s; every action a command. A chunk
// of its own (`state-tree-view.ts`).

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { openContextMenu } from '@molstar/ui/components/context-menu/context-menu';
import { Expandable } from '@molstar/ui/components/expandable/expandable';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { ParamsEditors, ParamsForm } from '@molstar/ui/components/params/params-form';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { Tree, type TreeRowView } from '@molstar/ui/components/tree/tree';
import { domView, observeResize, onCleanup, Show } from '@molstar/ui/dom';
import { PinnedHeader, ViewEmpty, ViewError, ViewRow, ViewStack, ViewToolbar } from '@molstar/ui/shell/view-frame';
import { defineStyles } from '@molstar/ui/styles/registry';
import type { StateNode } from '@molstar/struct-plugin/default';
import { DefaultStateTreeSpec, type StructViewContext } from '../../spec.js';
import { ViewerRoot } from '../../theme.js';
import { Eye } from '../scene/scene-eye.js';
import { scenePickedCell } from '../scene/scene-picked.js';
import { type ApplyDraft, type CellDraft, RootRef, type StateRow, StateTreePageModel } from './state-tree-model.js';

// The page's layout (viewer › Visual language): the tree beside the column, the column a sheet over the tree when
// narrow; the failed mark in the danger ink.
const R = `[${ViewerRoot}]`;
defineStyles(
  'struct-viewer/state-tree',
  `@layer msui.components {
  ${R} [data-state-tree-page] {
    position: relative;
    display: grid;
    grid-template-columns: minmax(0, 1fr) clamp(240px, 38%, 380px);
    height: 100%;
    min-height: 0;
    min-width: 0;
    overflow: hidden;
  }
  ${R} [data-state-tree-page][data-narrow="true"] { grid-template-columns: minmax(0, 1fr); }
  ${R} [data-state-tree-main], ${R} [data-state-tree-cell] {
    display: flex;
    flex-direction: column;
    min-width: 0;
    min-height: 0;
  }
  ${R} [data-state-tree-cell] { border-inline-start: 1px solid var(--msui-border); }
  ${R} [data-state-tree-page][data-narrow="true"] [data-state-tree-cell] {
    position: absolute;
    inset-inline: 0;
    bottom: 0;
    max-height: 70%;
    height: 70%;
    border-inline-start: 0;
    border-top: 1px solid var(--msui-border);
    background: var(--msui-surface);
    box-shadow: var(--msui-shadow-md, 0 -4px 16px rgb(0 0 0 / 0.15));
  }
  ${R} [data-state-tree-failed] { color: var(--msui-danger); }
}`,
);

/** A node's icon: its scene kind's, else its object's type class's (a plumbing cell). */
function kindIcon(n: StateNode | undefined): IconName {
  switch (n?.kind) {
    case 'structure':
      return 'structure';
    case 'component':
      return 'layers';
    case 'representation':
      return 'shapes';
    case 'volume':
    case 'volume-representation':
      return 'volume';
    case 'measurement':
      return 'measure-distance';
    case 'shape':
      return 'shapes';
    case undefined:
      return 'box';
  }
  switch (n?.typeClass) {
    case 'Data':
      return 'file';
    case 'Representation3D':
      return 'shapes';
    case 'Behavior':
      return 'settings';
    case 'Group':
      return 'folder-open';
    default:
      return 'box';
  }
}

/** What kind of thing a node is, in a word: its scene kind, else its object's type class. */
function kindWord(n: StateNode | undefined): string {
  if (!n) return '';
  if (n.kind !== 'cell') return n.kind.replace(/^ext:/, '').replace(/-/g, ' ');
  return n.typeClass === 'Representation3D'
    ? 'representation'
    : n.typeClass === 'Null'
      ? 'cell'
      : n.typeClass.toLowerCase();
}

/** The editor registry's provider kinds of a representation's choices (viewer › Scene › Inspector's). */
const Providers: Readonly<Record<string, string>> = {
  type: 'representation',
  colorTheme: 'color-theme',
  sizeTheme: 'size-theme',
};

/** A mark that is a state, not a button: always shown, its meaning in its tooltip. */
function Mark(props: { icon: IconName; tip: string | ReadonlyState<string>; failed?: boolean }) {
  // the tip follows the cell (a failed cell's reason); the icon is named by the span's tip and label
  return (
    <span
      data-tip={props.tip}
      role="img"
      aria-label={props.tip}
      {...(props.failed ? { 'data-state-tree-failed': '' } : {})}
    >
      <Icon name={props.icon} size={12} />
    </span>
  );
}

/** Opens a cell's "…" (or the root's Add) at a point, read as it opens. */
function openMenu(model: StateTreePageModel, ref: string, anchor: HTMLElement, at?: { x: number; y: number }) {
  const r = anchor.getBoundingClientRect();
  void model.menu(ref).then((items) => {
    if (!items.length || !anchor.isConnected) return;
    openContextMenu(
      anchor.closest<HTMLElement>('.msui-root') ?? document.body,
      at ?? { x: r.left, y: r.bottom },
      items,
    );
  });
}

function MoreButton(props: { model: StateTreePageModel; ref: string; label: ReadonlyState<string> }) {
  return (
    <Button
      variant="ghost"
      size="xs"
      title={derive(props.label, (l) => `More for ${l}`)}
      aria-label={derive(props.label, (l) => `More for ${l}`)}
      icon={<Icon name="ellipsis" />}
      onClick={(e) => {
        e.stopPropagation();
        openMenu(props.model, props.ref, e.currentTarget as HTMLElement);
      }}
    />
  );
}

/** A cell's row: its kind's icon, label and description, its marks, the eye, "…". */
function rowView(model: StateTreePageModel, row: StateRow): TreeRowView {
  const node = model.node(row.ref);
  const label = derive(node, (n) => n?.label ?? '');
  const status = derive(node, (n) => n?.status ?? 'ok');
  return {
    icon: kindIcon(node.value),
    label,
    description: derive(node, (n) => n?.description ?? ''),
    muted: derive(node, (n) => !!n?.hidden || !!n?.ghost),
    trailing: (
      <span style="display: contents;" data-state-tree-ref={row.ref}>
        <Show when={derive(status, (s) => s === 'pending')}>{() => <Mark icon="loader-circle" tip="Working" />}</Show>
        <Show when={derive(model.edited, (e) => e.has(row.ref))}>
          {() => <Mark icon="pencil" tip="Edited, not updated: pick it to Update or Reset" />}
        </Show>
        <Show when={derive(status, (s) => s === 'error')}>
          {() => <Mark icon="circle-alert" tip={derive(node, (n) => `Failed: ${n?.error ?? ''}`)} failed />}
        </Show>
        <Eye
          visible={derive(node, (n) => !n?.hidden)}
          label={derive(label, (l) => `Show or hide ${l}`)}
          onClick={() => void model.toggleVisible(row.ref)}
        />
        <MoreButton model={model} ref={row.ref} label={label} />
      </span>
    ),
  };
}

function CellTree(props: { model: StateTreePageModel }) {
  const { model } = props;
  return (
    <Show
      when={derive(model.rows, (r) => r.length > 0)}
      fallback={() => (
        <ViewEmpty
          action={derive(model.query, (q) =>
            q ? (
              <Button size="sm" onClick={() => model.query.set('')}>
                Clear
              </Button>
            ) : undefined,
          )}
        >
          {derive(model.query, (q) =>
            q ? `Nothing matches '${q}'.` : 'Nothing is loaded yet. Open an entry from Home.',
          )}
        </ViewEmpty>
      )}
    >
      {() => (
        <Tree
          rows={model.rows}
          rowKey={(r) => r.ref}
          level={(r) => r.depth}
          place={(r) => [r.posinset, r.setsize]}
          expandable={(r) => r.hasKids}
          expanded={model.expanded}
          onToggle={(r, open) => void model.setOpen(r.ref, open)}
          selected={model.picked}
          onPick={(r) => model.pick(r.ref)}
          onMenu={(r, at, anchor) => openMenu(model, r.ref, anchor, at)}
          aria-label="State tree"
          edge
          render={(r) => rowView(model, r)}
        />
      )}
    </Show>
  );
}

function Toolbar(props: { model: StateTreePageModel }) {
  const { model } = props;
  const failed = model.failed;
  return (
    <ViewToolbar label="State tree">
      <TextInput
        search
        aria-label="Filter cells"
        placeholder="Filter by label, transformer or ref"
        value={model.query}
        onInput={(v) => model.query.set(v)}
      />
      <Show when={derive(failed, (n) => n > 0)}>
        {() => (
          <Button
            variant="ghost"
            size="xs"
            data-state-tree-failed=""
            title="Pick the next failed cell"
            icon={<Icon name="circle-alert" />}
            onClick={() => {
              const all = model.nodes.value.filter((n) => n.failed);
              const at = all.findIndex((n) => n.ref === model.picked.value);
              void model.openAt(all[(at + 1) % all.length]?.ref);
            }}
          >
            {derive(failed, (n) => `${n} failed`)}
          </Button>
        )}
      </Show>
      <Button
        variant="ghost"
        size="xs"
        title="Add under the root"
        aria-label="Add under the root"
        icon={<Icon name="plus" />}
        onClick={(e) => openMenu(model, RootRef, e.currentTarget as HTMLElement)}
      />
    </ViewToolbar>
  );
}

/** The sheet's close (narrow only): the column goes, the tree stays. */
function CloseSheet(props: { model: StateTreePageModel; onClose(): void }) {
  return (
    <Show when={props.model.narrow}>
      {() => (
        <Button
          variant="ghost"
          size="xs"
          title="Close"
          aria-label="Close"
          icon={<Icon name="x" />}
          onClick={() => props.onClose()}
        />
      )}
    </Show>
  );
}

/** The cell's params as a draft: Update commits the changed ones as one step (viewer › State tree). */
function ParamsWell(props: {
  draft: CellDraft;
  node: ReadonlyState<StateNode | undefined>;
  editors: ParamsEditors | undefined;
}) {
  const { draft, node } = props;
  const editors = props.editors ?? new ParamsEditors();
  const failed = derive(node, (n) => !!n?.failed);
  const info = derive([draft.dirty, draft.stale], (d, s) =>
    [d.length ? `${d.length} changed` : '', s ? 'the cell changed elsewhere' : ''].filter(Boolean).join(' · '),
  );
  return (
    <Show when={draft.form} fallback={() => <ViewRow icon="loader-circle" label="Reading its parameters…" />}>
      {(form) =>
        Object.keys(form.params).length ? (
          <Expandable
            title="Parameters"
            open
            trailing={derive(draft.dirty, (d) => (d.length ? `${d.length} changed` : ''))}
            footer={() => (
              <ActionFooter
                label="Update"
                disabled={derive([draft.dirty, failed], (d, f) => !d.length || f)}
                reason={derive([draft.dirty, failed], (d, f) =>
                  f ? 'It failed: Retry it, or remove it' : d.length ? undefined : 'Nothing changed',
                )}
                busy={draft.busy}
                info={info}
                onReset={() => void draft.reset()}
                onApply={() => void draft.update()}
              />
            )}
          >
            {() => (
              <div
                style="display: grid;"
                data-state-tree-form=""
                onFocusIn={() => draft.editing.set(true)}
                onFocusOut={(e: FocusEvent) => {
                  if (!(e.currentTarget as HTMLElement).contains(e.relatedTarget as Node | null))
                    draft.editing.set(false);
                }}
              >
                <ParamsForm
                  form={form}
                  editors={editors}
                  describe={(path, param) => {
                    // a representation's choice: an extension's editor claims its params by its provider
                    const kind = Providers[path];
                    const name = (form.values.value[path] as { name?: string } | undefined)?.name;
                    return param.type === 'mapped' && kind && name ? { provider: `${kind}:${name}` } : undefined;
                  }}
                />
              </div>
            )}
          </Expandable>
        ) : (
          <ViewRow label="No parameters" description="It takes none." />
        )
      }
    </Show>
  );
}

/** The cell's facts: what made it, its ref, tags and flags. */
function DetailsWell(props: { node: ReadonlyState<StateNode | undefined> }) {
  const { node } = props;
  const n0 = node.value!;
  const flags = derive(node, (n) =>
    [n?.hidden ? 'hidden' : '', n?.collapsed ? 'folded' : '', n?.ghost ? 'ghost' : '', n?.decorator ? 'decorator' : '']
      .filter(Boolean)
      .join(', '),
  );
  return (
    <Expandable title="Details">
      {() => (
        <div class="msui-list" data-state-tree-details="">
          <ViewRow plain label="Transformer" description={n0.transformer} />
          <ViewRow plain label="Reference" description={n0.ref} />
          {n0.tags.length ? <ViewRow plain label="Tags" description={n0.tags.join(', ')} /> : null}
          <Show when={derive(flags, (f) => !!f)}>{() => <ViewRow plain label="Flags" description={flags} />}</Show>
        </div>
      )}
    </Expandable>
  );
}

/** The picked cell's column: its head, its error with Retry, its params, its details. */
function CellView(props: { model: StateTreePageModel; ref: string }) {
  const { model, ref } = props;
  const node = model.node(ref);
  const label = derive(node, (n) => n?.label ?? '');
  return (
    <PinnedHeader
      label="Cell"
      header={
        <div class="msui-list">
          <ViewRow
            icon={kindIcon(node.value)}
            label={label}
            description={derive(node, kindWord)}
            trailing={
              <>
                <Eye
                  visible={derive(node, (n) => !n?.hidden)}
                  label={derive(label, (l) => `Show or hide ${l}`)}
                  onClick={() => void model.toggleVisible(ref)}
                />
                <MoreButton model={model} ref={ref} label={label} />
                <CloseSheet model={model} onClose={() => model.pick(undefined)} />
              </>
            }
          />
        </div>
      }
    >
      <ViewStack gap="sections">
        <Show when={derive(node, (n) => (n?.failed ? (n.error ?? 'It failed.') : undefined))}>
          {(error) => (
            <div data-state-tree-error="">
              <ViewError
                action={
                  <Button size="sm" icon={<Icon name="refresh-cw" />} onClick={() => void model.retry(ref)}>
                    Retry
                  </Button>
                }
              >
                {error}
              </ViewError>
            </div>
          )}
        </Show>
        <Show when={model.draft}>
          {(draft) => <ParamsWell draft={draft} node={node} editors={model.host.editors} />}
        </Show>
        <DetailsWell node={node} />
      </ViewStack>
    </PinnedHeader>
  );
}

/** What is being added: its form, Apply (`state.apply` or `state.run-action`) and Cancel. */
function AddingView(props: { model: StateTreePageModel; adding: ApplyDraft }) {
  const { model, adding } = props;
  const parent = adding.parent === RootRef ? 'the root' : (model.node(adding.parent).value?.label ?? adding.parent);
  return (
    <PinnedHeader
      label="Add"
      header={
        <div class="msui-list">
          <ViewRow
            icon="plus"
            label={adding.item.name}
            description={`under ${parent}`}
            trailing={
              <Button
                variant="ghost"
                size="xs"
                title="Cancel"
                aria-label="Cancel"
                icon={<Icon name="x" />}
                onClick={() => model.cancelAdding()}
              />
            }
          />
        </div>
      }
    >
      <ViewStack gap="sections">
        {adding.item.description ? <ViewRow plain label={adding.item.description} /> : null}
        <Show when={adding.form} fallback={() => <ViewRow icon="loader-circle" label="Reading its parameters…" />}>
          {(form) => (
            <Expandable
              title={adding.kind === 'action' ? 'Action' : 'Parameters'}
              open
              footer={() => (
                <ActionFooter
                  label={adding.kind === 'action' ? 'Apply' : 'Add'}
                  busy={adding.busy}
                  onReset={() => form.reset()}
                  secondary={{ label: 'Cancel', onClick: () => model.cancelAdding() }}
                  onApply={() => void model.applyAdding()}
                />
              )}
            >
              {() =>
                Object.keys(form.params).length ? (
                  <div style="display: grid;" data-state-tree-form="">
                    <ParamsForm form={form} />
                  </div>
                ) : (
                  <ViewRow label="No parameters" description="It takes none." />
                )
              }
            </Expandable>
          )}
        </Show>
      </ViewStack>
    </PinnedHeader>
  );
}

/** The column: what is being added, else the picked cell, else a hint (none while narrow: the sheet closes). */
function Column(props: { model: StateTreePageModel }) {
  const { model } = props;
  const picked = derive([model.picked, model.nodes], (p) =>
    p && model.host.plugin.models.stateTree.get(p) ? p : undefined,
  );
  return (
    <Show
      when={model.adding}
      fallback={() => (
        <Show when={picked} fallback={() => <ViewEmpty>Pick a cell to see its parameters.</ViewEmpty>}>
          {(ref) => <CellView model={model} ref={ref} />}
        </Show>
      )}
    >
      {(adding) => <AddingView model={model} adding={adding} />}
    </Show>
  );
}

/** The page (a `page` part's view, `fill`). */
export const StateTreePage = domView<StructViewContext>(({ ctx }) => {
  const model = new StateTreePageModel({
    plugin: ctx.plugin,
    run: (id, args) => ctx.viewer.run(id, args),
    editors: ctx.viewer.editors,
  });
  onCleanup(() => model.dispose());
  const split = ctx.viewer.spec.stateTree?.splitBelowPx ?? DefaultStateTreeSpec.splitBelowPx;
  // opened at the node it is about (`view.open`'s context), else at the cell of Scene's picked row
  const openAt = (subject: unknown) =>
    void model.openAt((subject as { node?: string } | undefined)?.node ?? scenePickedCell(ctx.viewer));
  openAt(ctx.subject.value);
  onCleanup(ctx.subject.listen(openAt));
  return <StateTreeBody model={model} splitBelowPx={split} />;
});

/**
 * The page's body over its model: the toolbar and tree beside the column (a sheet over the tree below `splitBelowPx`
 * of its own width). Mounted by the page; a test or a host may mount it over a model of its own.
 */
export function StateTreeBody(props: { model: StateTreePageModel; splitBelowPx: number }) {
  const { model } = props;
  // narrow, the column is a sheet over the tree, shown while something is picked or being added
  const sheet = derive(
    [model.narrow, model.picked, model.adding],
    (narrow, picked, adding) => !narrow || !!picked || !!adding,
  );
  return (
    <div
      data-state-tree-page=""
      data-narrow={derive(model.narrow, String)}
      ref={(el: HTMLElement) =>
        observeResize(el, (entries) => {
          const width = entries[entries.length - 1]?.contentRect.width ?? 0;
          if (width > 0) model.narrow.set(width < props.splitBelowPx);
        })
      }
    >
      <div data-state-tree-main="">
        <Toolbar model={model} />
        <CellTree model={model} />
      </div>
      <Show when={sheet}>
        {() => (
          <section data-state-tree-cell="" aria-label="Cell">
            <Column model={model} />
          </section>
        )}
      </Show>
    </div>
  );
}
