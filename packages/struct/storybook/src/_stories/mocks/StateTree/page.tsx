/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The State tree page (views.md, State tree; features.md F-TREE-1; ux-principles.md §11): the engine's cells as a
// virtual tree (a row: icon, label, the transformer, the eye, "…") and, beside it, the picked cell's form, its error with
// Retry, its details. A page: the full main area. Every action runs a command (`state.*`, `history.*`); the form is a
// draft that one Update commits as one undo step. Crude on purpose: fake cells, no engine.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { type ContextMenuItem, openContextMenu } from '@molstar/ui/components/context-menu/context-menu';
import { Expandable } from '@molstar/ui/components/expandable/expandable';
import { Icon } from '@molstar/ui/components/icon/icon';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { Tree, type TreeRowView } from '@molstar/ui/components/tree/tree';
import { flattenTree, keepRows } from '@molstar/ui/components/virtual-list/virtual-list';
import { domView, onCleanup, Show, watch } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ShellModel, type ShellViewDef } from '@molstar/ui/shell/shell-model';
import { ViewEmpty, ViewError, ViewFrame, ViewRow, ViewStack, ViewToolbar } from '@molstar/ui/shell/view-frame';
import { Frame } from '../../support/scene-mock/inspector.js';
import { StatusLine } from '@molstar/ui/status/status-line';
import { type Cell, formOf, kindWord, type StateTreeCtx, transformerOf } from './model.js';

/** One shown row of the flattened tree (its open state is `ctx.expanded`'s: the row is kept when it toggles). */
interface RowDesc {
  ref: string;
  depth: number;
  hasKids: boolean;
  posinset: number;
  setsize: number;
}

const sameRow = (a: RowDesc, b: RowDesc) =>
  a.depth === b.depth && a.hasKids === b.hasKids && a.posinset === b.posinset && a.setsize === b.setsize;

/** The shown rows: the tree flattened by what is open; a search shows the matches and the cells above them, all open. */
function rowsOf(ctx: StateTreeCtx): ReadonlyState<readonly RowDesc[]> {
  const keep = keepRows<RowDesc>((r) => r.ref, sameRow);
  return derive([ctx.cells, ctx.expanded, ctx.query], (cells, expanded, query) => {
    const q = query.trim().toLowerCase();
    const kids = new Map<string | undefined, Cell[]>();
    for (const c of cells) {
      const list = kids.get(c.parent) ?? [];
      list.push(c);
      kids.set(c.parent, list);
    }
    let shown: Set<string> | undefined;
    if (q) {
      const byRef = new Map(cells.map((c) => [c.ref, c]));
      shown = new Set();
      for (const c of cells) {
        if (![c.label, c.transformer, c.ref].some((s) => s.toLowerCase().includes(q))) continue;
        for (let x: Cell | undefined = c; x && !shown.has(x.ref); x = x.parent ? byRef.get(x.parent) : undefined)
          shown.add(x.ref);
      }
    }
    const children = (c: Cell) => kids.get(c.ref)?.filter((k) => !shown || shown.has(k.ref));
    const roots = (kids.get(undefined) ?? []).filter((c) => !shown || shown.has(c.ref));
    return keep(
      flattenTree(roots, children, (c) => !!shown || expanded.has(c.ref)).map((f) => ({
        ref: f.node.ref,
        depth: f.depth,
        hasKids: (kids.get(f.node.ref)?.length ?? 0) > 0,
        posinset: f.posinset,
        setsize: f.setsize,
      })),
    );
  });
}

/** The cell's menu: what can be applied under it, its actions, Remove (F-TREE-1). */
function cellMenu(ctx: StateTreeCtx, c: Cell): ContextMenuItem[] {
  const t = transformerOf(c.transformer);
  const items: ContextMenuItem[] = (t.apply ?? []).map((id) => ({
    id: `apply-${id}`,
    label: `Add ${transformerOf(id).title}`,
    icon: 'plus',
    disabled: c.state === 'error' ? 'It failed: nothing can be built under it.' : undefined,
    run: () => ctx.run('state.apply', { parent: c.ref, transformer: id }),
  }));
  if (c.state === 'error') {
    items.push({
      id: 'retry',
      label: 'Retry',
      icon: 'refresh-cw',
      run: () => ctx.run('state.run-action', { node: c.ref, action: 'retry' }),
    });
  }
  items.push({
    id: 'remove',
    label: 'Remove',
    icon: 'trash-2',
    separated: items.length > 0,
    disabled: c.locked ? 'Locked: the engine keeps this cell.' : undefined,
    run: () => ctx.run('state.remove', { node: c.ref }),
  });
  return items;
}

function openMenuAt(ctx: StateTreeCtx, ref: string, target: HTMLElement, at?: { x: number; y: number }) {
  const r = target.getBoundingClientRect();
  const c = ctx.cell(ref).value;
  if (c)
    openContextMenu(
      target.closest<HTMLElement>('.msui-root') ?? document.body,
      at ?? { x: r.left, y: r.bottom },
      cellMenu(ctx, c),
    );
}

function EyeButton(props: { ctx: StateTreeCtx; cell: ReadonlyState<Cell | undefined> }) {
  const { ctx, cell } = props;
  const shown = derive(cell, (c) => !!c && !c.hidden);
  return (
    <Button
      variant="ghost"
      size="xs"
      title={derive(cell, (c) => `Show or hide ${c?.label ?? ''}`)}
      rowState={derive(shown, (v) => !v)}
      onClick={(e) => {
        e.stopPropagation();
        const c = cell.value;
        if (c) ctx.run('state.set-visibility', { node: c.ref, visible: c.hidden });
      }}
      icon={
        <Show when={shown} fallback={() => <Icon name="eye-off" />}>
          {() => <Icon name="eye" />}
        </Show>
      }
    />
  );
}

/** A mark that is not a button (a state), always shown, its meaning in its tooltip (the Panel pattern's). */
function Mark(props: { icon: 'loader-circle' | 'circle-alert'; tip: string; failed?: boolean }) {
  return (
    <span data-tip={props.tip} class={props.failed ? 'st-failed' : undefined}>
      <Icon name={props.icon} size={12} label={props.tip} />
    </span>
  );
}

/** A cell's row: its transformer's icon (a leaf's), its label and description, its mark, the eye, "…". */
function cellView(ctx: StateTreeCtx, row: RowDesc): TreeRowView {
  const cell = ctx.cell(row.ref);
  const c0 = cell.value!;
  const t = transformerOf(c0.transformer);
  const state = derive(cell, (c) => c?.state ?? 'ok');
  // The row says what the object says of itself (its description); the transformer's name is the cell's Details.
  return {
    icon: t.icon,
    label: derive(cell, (c) => c?.label ?? ''),
    description: c0.description,
    muted: derive(cell, (c) => !!c?.hidden || !!c?.ghost),
    trailing: (
      <>
        <Show when={derive(state, (s) => s === 'pending')}>{() => <Mark icon="loader-circle" tip="Working" />}</Show>
        <Show when={derive(state, (s) => s === 'error')}>{() => <Mark icon="circle-alert" tip="Failed" failed />}</Show>
        <EyeButton ctx={ctx} cell={cell} />
        <Button
          variant="ghost"
          size="xs"
          title={`More for ${c0.label}`}
          icon={<Icon name="ellipsis" />}
          onClick={(e) => (e.stopPropagation(), openMenuAt(ctx, row.ref, e.currentTarget as HTMLElement))}
        />
      </>
    ),
  };
}

function CellTree(props: { ctx: StateTreeCtx }) {
  const { ctx } = props;
  const rows = rowsOf(ctx);
  return (
    <Show
      when={derive(rows, (r) => r.length > 0)}
      fallback={() => (
        <ViewEmpty action={ctx.query.value ? <Button onClick={() => ctx.query.set('')}>Clear</Button> : undefined}>
          {derive(ctx.query, (q) =>
            q ? `Nothing matches '${q}'.` : 'Nothing is loaded yet. Open an entry from Home.',
          )}
        </ViewEmpty>
      )}
    >
      {() => (
        <Tree
          rows={rows}
          rowKey={(r) => r.ref}
          level={(r) => r.depth}
          place={(r) => [r.posinset, r.setsize]}
          expandable={(r) => r.hasKids}
          // A search shows every match's cells open; the chevrons say so.
          expanded={derive([ctx.expanded, ctx.query, ctx.cells], (e, q, cells) =>
            q.trim() ? new Set(cells.map((c) => c.ref)) : e,
          )}
          onToggle={(r, open) => ctx.setOpen(r.ref, open)}
          selected={ctx.picked}
          onPick={(r) => void ctx.pick(r.ref)}
          onMenu={(r, at, anchor) => openMenuAt(ctx, r.ref, anchor, at)}
          aria-label="State tree"
          edge
          render={(r) => cellView(ctx, r)}
        />
      )}
    </Show>
  );
}

/** The cell's identity: its label and transformer, the eye, "…". */
function CellHead(props: { ctx: StateTreeCtx; cell: ReadonlyState<Cell | undefined> }) {
  const { ctx, cell } = props;
  const c0 = cell.value!;
  return (
    <ViewRow
      icon={transformerOf(c0.transformer).icon}
      label={derive(cell, (c) => c?.label ?? '')}
      description={kindWord(c0)}
      trailing={
        <>
          <EyeButton ctx={ctx} cell={cell} />
          <Button
            variant="ghost"
            size="xs"
            title={`More for ${c0.label}`}
            icon={<Icon name="ellipsis" />}
            onClick={(e) => openMenuAt(ctx, c0.ref, e.currentTarget as HTMLElement)}
          />
        </>
      }
    />
  );
}

/**
 * The cell's parameters as a draft: the form follows the cell when the engine changes it elsewhere, except while the
 * person has edited it (F-TREE-1); Update commits the changed ones as one command, so one undo step.
 */
function ParamsWell(props: { ctx: StateTreeCtx; cell: ReadonlyState<Cell | undefined> }) {
  const { ctx, cell } = props;
  const c0 = cell.value!;
  const t = transformerOf(c0.transformer);
  const def = formOf(c0, !!ctx.real);
  const keys = Object.keys(def);
  const defaults = PD.getDefaultValues(def) as Record<string, unknown>;
  const formValues = (params: Record<string, unknown>) =>
    ctx.real
      ? Object.fromEntries(
          keys.map((k) => [k, typeof params[k] === 'object' ? (params[k] as { url: string }).url : params[k]]),
        )
      : { ...defaults, ...params };
  const form = new ParamsFormModel(def, formValues(c0.params) as never);
  const base = new State<Record<string, unknown>>(formValues(c0.params));
  const stale = new State(false);
  const differs = (a: Record<string, unknown>, b: Record<string, unknown>) =>
    keys.filter((k) => !PD.isParamEqual(def[k], a[k], b[k]));
  const dirty = derive([form.values, base], (v, b) => differs(v as never, b));
  watch([cell], () => {
    const c = cell.value;
    if (!c || differs(formValues(c.params), base.value).length === 0) return;
    const now = formValues(c.params);
    const draft = form.values.value as Record<string, unknown>;
    if (differs(draft, now).length === 0) {
      // The draft is what the cell now is (our own Update): nothing is left to say.
      base.set(now);
      stale.set(false);
    } else if (differs(draft, base.value).length === 0) {
      // Not edited: follow the cell.
      base.set(now);
      form.load(now as never);
    } else {
      stale.set(true);
    }
  });
  const info = derive([dirty, stale], (d, s) =>
    [d.length ? `${d.length} changed` : '', s ? 'the cell changed elsewhere' : ''].filter(Boolean).join(' · '),
  );
  const reset = () => {
    const c = cell.value;
    if (!c) return;
    const now = formValues(c.params);
    base.set(now);
    form.load(now as never);
    stale.set(false);
  };
  const update = () => {
    const values = form.values.value as Record<string, unknown>;
    const params = Object.fromEntries(dirty.value.map((k) => [k, values[k]]));
    // A refused update keeps the draft; its failure goes to the status line (`ctx.run`, B9), not under the form.
    ctx.run('state.update', { node: c0.ref, params });
  };
  return (
    <Expandable
      title="Parameters"
      open
      trailing={derive(dirty, (d) => (d.length ? `${d.length} changed` : ''))}
      footer={
        keys.length
          ? () => (
              <ActionFooter
                label="Update"
                disabled={derive([dirty, cell], (d, c) => !d.length || !!c?.locked)}
                busy={derive(cell, (c) => c?.state === 'pending')}
                info={info}
                onReset={reset}
                onApply={update}
              />
            )
          : undefined
      }
    >
      {() => (
        <ViewStack>
          {keys.length ? (
            <ParamsForm form={form} />
          ) : (
            <ViewRow label="No parameters" description={`${t.title} takes none.`} />
          )}
        </ViewStack>
      )}
    </Expandable>
  );
}

/** The cell's facts: what made it and its flags. */
function DetailsWell(props: { cell: ReadonlyState<Cell | undefined> }) {
  const { cell } = props;
  const c0 = cell.value!;
  const t = transformerOf(c0.transformer);
  const flags = derive(cell, (c) =>
    [c?.hidden ? 'hidden' : '', c?.locked ? 'locked' : '', c?.ghost ? 'ghost' : ''].filter(Boolean).join(', '),
  );
  return (
    <Expandable title="Details">
      {() => (
        <div class="msui-list">
          <ViewRow label="Transformer" description={c0.transformer} />
          <ViewRow label="Reference" description={c0.ref} />
          <ViewRow label="Made by" description={t.owner ? `${t.owner} (an extension)` : 'The Mol* engine'} />
          <Show when={derive(flags, (f) => !!f)}>{() => <ViewRow label="Flags" description={flags} />}</Show>
        </div>
      )}
    </Expandable>
  );
}

/** What the picked cell says: its form, its error with Retry, its details. */
function CellColumn(props: { ctx: StateTreeCtx }) {
  const { ctx } = props;
  return (
    <Show
      when={derive(ctx.picked, (p) => (p && ctx.cell(p).value ? p : undefined))}
      fallback={() => <ViewEmpty>Pick a cell to see its parameters.</ViewEmpty>}
    >
      {(ref) => {
        const cell = ctx.cell(ref);
        return (
          <ViewStack gap="sections">
            <CellHead ctx={ctx} cell={cell} />
            <Show when={derive(cell, (c) => c?.error)}>
              {(error) => (
                <div data-mock="cell-error">
                  <ViewError
                    action={
                      <Button size="sm" onClick={() => ctx.run('state.run-action', { node: ref, action: 'retry' })}>
                        Retry
                      </Button>
                    }
                  >
                    {derive(cell, (c) => `${c?.error?.message ?? error.message} ${c?.error?.hint ?? ''}`)}
                  </ViewError>
                </div>
              )}
            </Show>
            <ParamsWell ctx={ctx} cell={cell} />
            <DetailsWell cell={cell} />
          </ViewStack>
        );
      }}
    </Show>
  );
}

const css = `
  .st-body { display: grid; grid-template-columns: minmax(0, 1fr) clamp(240px, 36%, 360px); column-gap: var(--msui-space-2); height: 100%; min-height: 0; }
  .st-failed { color: var(--msui-danger); }
`;

/** The page: a view frame with a search over the tree, the tree and the picked cell. */
export function StateTreePage(props: { ctx: StateTreeCtx }) {
  const { ctx } = props;
  const shell = new ShellModel();
  const id = 'struct-state-tree-mock';
  const def: ShellViewDef = {
    id,
    title: 'State tree',
    icon: 'list-tree',
    fill: true,
    render: domView(() => (
      <div class="st-body">
        <style>{css}</style>
        <Frame
          title="State tree"
          head="none"
          fill
          view={() => (
            <>
              <ViewToolbar label="State tree">
                <TextInput
                  search
                  aria-label="Search cells"
                  placeholder="Search cells"
                  value={ctx.query}
                  onInput={(v) => ctx.query.set(v)}
                />
              </ViewToolbar>
              <CellTree ctx={ctx} />
            </>
          )}
        />
        <div data-mock="cell" style="display: flex; flex-direction: column; min-width: 0; min-height: 0;">
          <Frame title="Cell" head="none" view={() => <CellColumn ctx={ctx} />} />
        </div>
      </div>
    )),
  };
  shell.registerViews([def]);
  return (
    <div
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      data-tip-edge=""
      style="flex: 1; min-width: 0; display: flex; flex-direction: column; position: relative; background: var(--msui-surface);"
    >
      <ViewFrame shell={shell} ref={id} def={def} placement="page" />
      {/* The stage's status line: a finished update, remove or undo is a toast here, not a row. */}
      <div style="position: absolute; left: var(--msui-space-3); bottom: var(--msui-space-3);" data-mock="status">
        <StatusLine status={ctx.status} />
      </div>
    </div>
  );
}

/** What the mock stands in for around the page: the controls that make the engine and the network misbehave. */
export function MockControls(props: { ctx: StateTreeCtx }) {
  const { ctx } = props;
  const picked = derive([ctx.picked, ctx.cells], (p, cells) => cells.find((c) => c.ref === p));
  return (
    <div
      style="display: flex; align-items: center; gap: var(--msui-space-2); flex-wrap: wrap; padding: var(--msui-space-2) var(--msui-space-3); font-size: var(--msui-text-xs);"
      data-mock="controls"
    >
      <strong>Mock controls</strong>
      <Button
        size="xs"
        icon={<Icon name="undo-2" />}
        disabled={derive(ctx.undoLabel, (l) => !l)}
        title={derive(ctx.undoLabel, (l) => (l ? `Undo: ${l}` : 'Nothing to undo'))}
        onClick={() => ctx.run('history.undo')}
      >
        Undo
      </Button>
      <Button
        size="xs"
        icon={<Icon name="redo-2" />}
        disabled={derive(ctx.redoLabel, (l) => !l)}
        title={derive(ctx.redoLabel, (l) => (l ? `Redo: ${l}` : 'Nothing to redo'))}
        onClick={() => ctx.run('history.redo')}
      >
        Redo
      </Button>
      {ctx.real ? null : (
        <>
          <Button
            size="xs"
            disabled={derive(picked, (c) => c?.transformer !== 'ms-plugin.structure-representation-3d')}
            title="The engine changes the picked representation by itself, outside any command"
            onClick={() => ctx.picked.value && ctx.outsideEdit(ctx.picked.value)}
          >
            Change it elsewhere
          </Button>
          <Button size="xs" pressed={ctx.networkUp} onClick={() => ctx.networkUp.set(!ctx.networkUp.value)}>
            Network up
          </Button>
        </>
      )}
    </div>
  );
}
