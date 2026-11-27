/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's other rows, drawn (viewer › Scene › Other rows; viewer › Places, Scene other row): the viewer draws the row's
// chrome around the extension's content. A row: its icon, label (cut), line, busy while its command runs, Open and the
// eye; picked, the inspector: the row, the fold holding the extension's body (mounted only while unfolded, so a pending
// edit is cancelled as it unmounts: EC-224) and the primary action. A lazy part's placeholder: its label, its state and
// Retry; picked or opened, it loads.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { Expandable } from '@molstar/ui/components/expandable/expandable';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import type { TreeRowView } from '@molstar/ui/components/tree/tree';
import { type Child, getScope, onCleanup, Show } from '@molstar/ui/dom';
import { PinnedHeader, ViewEmpty, ViewRow } from '@molstar/ui/shell/view-frame';
import { mountPlace } from '../../places.js';
import type { SceneOtherRowContext, SceneOtherRowOn, SceneOtherRowPart, StructViewContext } from '../../spec.js';
import { Eye } from './scene-eye.js';
import type { SceneOtherHost } from './scene-other.js';
import type { SceneRow } from './scene-tree.js';

/** An edit's wait by default (ms): a drag's last value runs once. */
const EditMs = 300;

/** The extension's part of a row, its own code run guarded: one that throws gives `fallback` (the row stays up). */
function guarded<T>(fn: () => T, fallback: T): T {
  try {
    return fn();
  } catch {
    return fallback;
  }
}

/** The other rows' state and actions: busy by row, the folds kept by row (open until folded). */
export class OtherRows {
  readonly #running = new Map<string, State<number>>();
  readonly #folds = new Map<string, State<boolean>>();

  constructor(private readonly host: SceneOtherHost) {}

  /** What the row's entry is asked about. */
  on(row: SceneRow): SceneOtherRowOn {
    return { plugin: this.host.plugin, structure: row.structure! };
  }

  /** The loaded entry; none for a placeholder. */
  part(row: SceneRow): SceneOtherRowPart | undefined {
    return row.place?.kind === 'entry' ? (row.place.entry as unknown as SceneOtherRowPart) : undefined;
  }

  #count(row: SceneRow) {
    let n = this.#running.get(row.key);
    if (!n) this.#running.set(row.key, (n = new State(0)));
    return n;
  }

  /** Busy while its eye's command, its `opens` (an async one until it settles) or its load runs. */
  busy(row: SceneRow): ReadonlyState<boolean> {
    return derive(this.#count(row), (n) => n > 0);
  }

  async #track(row: SceneRow, work: () => Promise<unknown>) {
    const n = this.#count(row);
    n.set(n.value + 1);
    try {
      await work();
    } finally {
      n.set(n.value - 1);
    }
  }

  /** The line after its label: the extension's, a placeholder's state. */
  line(row: SceneRow): ReadonlyState<string> {
    const item = row.place!;
    if (item.kind === 'placeholder') {
      const text =
        item.state === 'failed'
          ? `Could not load: ${item.error ?? 'unknown error'}`
          : item.state === 'loading'
            ? 'Loading…'
            : 'Loads when opened';
      return new State(text);
    }
    const p = this.part(row)!;
    return guarded(() => p.line?.(this.on(row)), undefined) ?? new State('');
  }

  /** Whether its eye shows; none without an eye. */
  shown(row: SceneRow): ReadonlyState<boolean> | undefined {
    const eye = this.part(row)?.eye;
    return eye && guarded(() => eye.shown(this.on(row)), undefined);
  }

  /** The eye's press: its command with `{ structure, visible }` (or its own `args`), busy until it settles. */
  toggle(row: SceneRow) {
    const eye = this.part(row)?.eye;
    const visible = !this.shown(row)?.value;
    if (!eye) return;
    const on = this.on(row);
    const args = guarded(() => eye.args?.(on, visible), undefined) ?? { structure: on.structure, visible };
    return this.#track(row, () => this.host.run(eye.command, args));
  }

  /** Enter, a double-click, Open and the primary action: its `opens` command, busy until it settles; a placeholder loads. */
  open(row: SceneRow) {
    if (row.place?.kind === 'placeholder') return this.load(row);
    const opens = this.part(row)?.opens;
    if (!opens) return;
    const on = this.on(row);
    const args = guarded(() => opens.args?.(on), undefined) ?? { structure: on.structure };
    return this.#track(row, () => this.host.run(opens.command, args));
  }

  /** A placeholder's load (its first use, Retry): the plugin part, then the viewer part over its stubs. */
  load(row: SceneRow) {
    const item = row.place;
    if (item?.kind !== 'placeholder') return;
    return this.#track(row, () => item.retry());
  }

  /** Picked: a placeholder not tried yet loads (a place shown and opened is a first use). */
  picked(row: SceneRow) {
    if (row.place?.kind === 'placeholder' && row.place.state === 'stub') void this.load(row);
  }

  /** The body's fold, open until the person folds it (kept per row while the view lives). */
  fold(row: SceneRow): State<boolean> {
    let open = this.#folds.get(row.key);
    if (!open) this.#folds.set(row.key, (open = new State(true)));
    return open;
  }

  /** The tree's row (Scene's `rowView` for a `place` row). */
  view(row: SceneRow): TreeRowView {
    return otherRowView(this, row);
  }

  /** The inspector of the picked row. */
  inspector(row: SceneRow, ctx: StructViewContext): Child {
    return <OtherInspector rows={this} row={row} ctx={ctx} />;
  }

  dispose() {
    this.#running.clear();
    this.#folds.clear();
  }
}

/** A button in a row: its click picks nothing (the row's own). */
const quiet = (fn: () => unknown) => (e: MouseEvent) => {
  e.stopPropagation();
  void fn();
};

/** What an other row's trailing part holds: busy, Retry, Open, the eye. */
function trailing(rows: OtherRows, row: SceneRow): Child {
  const item = row.place!;
  const busy = rows.busy(row);
  const opens = rows.part(row)?.opens;
  const shown = rows.shown(row);
  return (
    <span style="display: contents;" data-scene-key={row.key} data-struct-other-row={item.entry.id}>
      <Show when={busy}>
        {() => (
          <span data-tip="Working">
            <Icon name="loader-circle" size={12} label="Working" />
          </span>
        )}
      </Show>
      {item.kind === 'placeholder' && item.state === 'failed' ? (
        <Button variant="ghost" size="xs" disabled={busy} onClick={quiet(() => rows.load(row))}>
          Retry
        </Button>
      ) : null}
      {opens ? (
        <Button
          variant="ghost"
          size="xs"
          title={opens.title}
          aria-label={opens.title}
          disabled={busy}
          icon={<Icon name="panel-right" />}
          onClick={quiet(() => rows.open(row))}
        />
      ) : null}
      {shown ? (
        <Eye visible={shown} label={`Show or hide ${item.entry.label ?? ''}`} onClick={() => rows.toggle(row)} />
      ) : null}
    </span>
  );
}

const iconOf = (row: SceneRow): IconName => ((row.place?.entry as { icon?: IconName }).icon ?? 'shapes') as IconName;

/** The tree's row of an other row (Scene's `rowView` for `place` rows). */
function otherRowView(rows: OtherRows, row: SceneRow): TreeRowView {
  const shown = rows.shown(row);
  return {
    icon: iconOf(row),
    label: row.place!.entry.label ?? '',
    description: rows.line(row),
    muted: shown ? derive(shown, (v) => !v) : undefined,
    trailing: trailing(rows, row),
  };
}

/** The body, mounted while unfolded: its context the view's with the structure and its debounced edits (EC-224). */
function Body(props: { rows: OtherRows; row: SceneRow; part: SceneOtherRowPart; ctx: StructViewContext }) {
  const { part, ctx } = props;
  let timer: ReturnType<typeof setTimeout> | undefined;
  onCleanup(() => clearTimeout(timer));
  const host = document.createElement('div');
  host.setAttribute('data-struct-other-body', part.id);
  const body: SceneOtherRowContext = Object.assign(Object.create(ctx) as StructViewContext, {
    structure: props.row.structure!,
    edit(command: string, args: object, ms = EditMs) {
      clearTimeout(timer);
      timer = setTimeout(() => {
        timer = undefined;
        void ctx.viewer.run(command, args);
      }, ms);
    },
  });
  onCleanup(mountPlace(ctx.plugin, part.id, part.view!, host, body, getScope()!));
  return host;
}

/** The inspector of a picked other row: the row, the fold with its body, the primary action; a placeholder's state. */
function OtherInspector(props: { rows: OtherRows; row: SceneRow; ctx: StructViewContext }) {
  const { rows, row } = props;
  const part = rows.part(row);
  const busy = rows.busy(row);
  const header = (
    <div class="msui-list">
      <ViewRow
        icon={iconOf(row)}
        label={row.place!.entry.label ?? ''}
        description={rows.line(row)}
        trailing={trailing(rows, row)}
      />
    </div>
  );
  if (!part)
    return (
      <PinnedHeader header={header}>
        <ViewEmpty>Its extension is not loaded yet.</ViewEmpty>
      </PinnedHeader>
    );
  const open = rows.fold(row);
  return (
    <PinnedHeader header={header}>
      {part.view ? (
        <Expandable title={part.label} open={open} variant="flat">
          {() => <Show when={open}>{() => <Body rows={rows} row={row} part={part} ctx={props.ctx} />}</Show>}
        </Expandable>
      ) : null}
      {part.opens ? <ActionFooter label={part.opens.title} busy={busy} onApply={() => void rows.open(row)} /> : null}
    </PinnedHeader>
  );
}
