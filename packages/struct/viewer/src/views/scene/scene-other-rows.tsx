/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's other rows, drawn (viewer › Scene › Other rows; viewer › Places, Scene other row): the viewer draws the row's
// chrome around the extension's content. A row: its icon, label (cut), line, busy while its command runs, Open and the
// eye; picked, the inspector: the row, the extension's body right under it (mounted only while picked, so a pending
// edit is cancelled as it unmounts: EC-224) and the primary action. A lazy part's placeholder: its label, its state and
// Retry; picked or opened, it loads.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { Pending } from '@molstar/ui/components/button/pending';
import { Icon, type IconRef } from '@molstar/ui/components/icon/icon';
import { type ContextMenuItem, openContextMenu } from '@molstar/ui/components/context-menu/context-menu';
import type { TreeRowView } from '@molstar/ui/components/tree/tree';
import { type Child, getScope, onCleanup, Show } from '@molstar/ui/dom';
import { PinnedHeader } from '@molstar/ui/components/view/pinned-header';
import { RowMore } from '@molstar/ui/components/view/row-more';
import { ViewEmpty } from '@molstar/ui/components/view/blocks';
import { ViewRow } from '@molstar/ui/components/view/row';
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

/** The other rows' state and actions: busy, eye state and edits by row. */
export class OtherRows {
  /** The rows' work by key (ui's `Pending`, styles §8.5: a row's async state). */
  readonly #running = new Pending<string>();
  readonly #edits = new Map<string, { readonly timer: ReturnType<typeof setTimeout>; readonly owner: object }>();
  /**
   * Each row's eye state, asked once a row and entry (the row and its inspector share it): a lazy part's loaded entry
   * over its stub's placeholder, at the same key, is asked again (the placeholder has no eye).
   */
  readonly #shown = new Map<string, { readonly entry: unknown; readonly state: ReadonlyState<boolean> | undefined }>();
  /** Each row's `remove.made`, asked once a row and entry, as `#shown`. */
  readonly #made = new Map<string, { readonly entry: unknown; readonly state: ReadonlyState<boolean> | undefined }>();
  /** Each row's unavailable reason (the entry's `unavailable`), asked once a row and entry, said once (`say`). */
  readonly #unavailable = new Map<
    string,
    { readonly entry: unknown; readonly state: ReadonlyState<string | undefined> | undefined; stop?(): void }
  >();
  readonly #said = new Set<string>();

  constructor(
    private readonly host: SceneOtherHost,
    /** ⋯ › Hide: the row dismissed (`SceneOther.dismiss`). */
    private readonly dismiss: (structure: string, id: string) => void = () => {},
  ) {}

  /** What the row's entry is asked about. */
  on(row: SceneRow): SceneOtherRowOn {
    return { plugin: this.host.plugin, structure: row.structure! };
  }

  /** The loaded entry; none for a placeholder. */
  part(row: SceneRow): SceneOtherRowPart | undefined {
    return row.place?.kind === 'entry' ? (row.place.entry as unknown as SceneOtherRowPart) : undefined;
  }

  /** Busy while its eye's command, its `opens` (an async one until it settles) or its load runs. */
  busy(row: SceneRow): ReadonlyState<boolean> {
    return this.#running.busy(row.key);
  }

  /** Runs the row's work, busy meanwhile; one that throws is said in the log (a warning), never unhandled. */
  #track(row: SceneRow, work: () => Promise<unknown>) {
    return this.#running.run(row.key, async () => {
      try {
        await work();
      } catch (e) {
        const message = e instanceof Error ? e.message : String(e);
        const id = row.place?.entry.id ?? row.key;
        this.host.plugin.models.log.write({
          text: `The place entry "${id}" failed: ${message}`,
          kind: 'warning',
          code: 'struct.place.run-failed',
          source: id,
        });
      }
    });
  }

  /** A command the row runs, when the plugin has it (as a menu row's): none, its button is not drawn. */
  #composed<C extends { readonly command: string }>(c: C | undefined): C | undefined {
    return c && this.host.plugin.commands.get(c.command) ? c : undefined;
  }

  /** Its `opens`, when its command is composed. */
  opens(row: SceneRow) {
    return this.#composed(this.part(row)?.opens);
  }

  /** Why its `opens` cannot run now (the extension's reason); none: it can. */
  refused(row: SceneRow): ReadonlyState<string | undefined> {
    const opens = this.opens(row);
    const own = (opens?.refused && guarded(() => opens.refused!(this.on(row)), undefined)) ?? new State(undefined);
    const gone = this.unavailable(row);
    return gone ? derive([gone, own], (g, r) => (g !== undefined ? `Not available: ${g}` : r)) : own;
  }

  /** The primary action's label: the extension's now, else its `title`. */
  openLabel(row: SceneRow): ReadonlyState<string> {
    const opens = this.opens(row);
    return (opens?.label && guarded(() => opens.label!(this.on(row)), undefined)) ?? new State(opens?.title ?? '');
  }

  /** Its eye, when its command is composed. */
  eye(row: SceneRow) {
    return this.#composed(this.part(row)?.eye);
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
    const line = guarded(() => p.line?.(this.on(row)), undefined) ?? new State('');
    const gone = this.unavailable(row);
    return gone ? derive([gone, line], (g, l) => (g !== undefined ? `Not available: ${g}` : l)) : line;
  }

  /**
   * Why the row has nothing for its structure (the entry's `unavailable`, a runtime answer): asked as the row is drawn,
   * then followed; the status line says it once, as soon as it is known: drawn with it, or arriving while drawn (an
   * eye's fetch; ui tree spec §4). None for a placeholder or a row that does not say.
   */
  unavailable(row: SceneRow): ReadonlyState<string | undefined> | undefined {
    const { key, place: item } = row;
    const structure = row.structure!;
    const entry = item?.entry;
    const had = this.#unavailable.get(key);
    if (had && had.entry === entry) return had.state;
    had?.stop?.();
    const part = item?.kind === 'entry' ? (entry as unknown as SceneOtherRowPart) : undefined;
    const on: SceneOtherRowOn = { plugin: this.host.plugin, structure };
    const state = part?.unavailable && guarded(() => part.unavailable!(on), undefined);
    const held: { entry: unknown; state: typeof state; stop?(): void } = { entry, state };
    if (state) {
      const say = (why: string | undefined) => {
        const said = `${key}\0${why}`;
        if (why === undefined || this.#said.has(said)) return;
        this.#said.add(said);
        this.host.say?.(`${part!.label}: ${why}`);
      };
      say(state.value);
      held.stop = state.listen(say);
    }
    this.#unavailable.set(key, held);
    return state;
  }

  /** Its `remove`, when its command is composed. */
  removal(row: SceneRow) {
    return this.#composed(this.part(row)?.remove);
  }

  /** Whether what its eye made is there to remove; none without a `remove`. */
  made(row: SceneRow): ReadonlyState<boolean> | undefined {
    const entry = row.place?.entry;
    const had = this.#made.get(row.key);
    if (had && had.entry === entry) return had.state;
    const r = this.removal(row);
    const state = r && guarded(() => r.made(this.on(row)), undefined);
    this.#made.set(row.key, { entry, state });
    return state;
  }

  /** ⋯ › Remove: what the eye made, with its subtree (its `remove` command), busy until it settles. */
  remove(row: SceneRow) {
    const r = this.removal(row);
    if (!r) return;
    const on = this.on(row);
    const args = guarded(() => r.args?.(on), undefined) ?? { structure: on.structure };
    return this.#track(row, () => this.host.run(r.command, args));
  }

  /** Whether the row has a ⋯ now: unavailable (its Hide) or what its eye made is there (its Remove). */
  hasMenu(row: SceneRow): ReadonlyState<boolean> {
    const gone = this.unavailable(row);
    const made = this.made(row);
    if (!gone && !made) return NoMenu;
    return derive([gone ?? NoReason, made ?? NoMenu], (g, m) => g !== undefined || m);
  }

  /**
   * The ⋯ menu: Remove while what the eye made is there (hiding keeps it); Hide while unavailable, which dismisses the
   * row (a later load asks again).
   */
  menu(row: SceneRow): ContextMenuItem[] {
    const items: ContextMenuItem[] = [];
    if (this.made(row)?.value) {
      items.push({ id: 'remove', label: 'Remove', icon: 'trash-2', run: () => void this.remove(row) });
    }
    if (this.unavailable(row)?.value !== undefined) {
      items.push({
        id: 'hide',
        label: 'Hide',
        icon: 'eye-off',
        run: () => this.dismiss(row.structure!, row.place!.entry.id),
      });
    }
    return items;
  }

  /** Whether its eye shows; none without an eye. */
  shown(row: SceneRow): ReadonlyState<boolean> | undefined {
    const entry = row.place?.entry;
    const had = this.#shown.get(row.key);
    if (had && had.entry === entry) return had.state;
    const eye = this.eye(row);
    const state = eye && guarded(() => eye.shown(this.on(row)), undefined);
    this.#shown.set(row.key, { entry, state });
    return state;
  }

  /** The eye's press: its command with `{ structure, visible }` (or its own `args`), busy until it settles. */
  toggle(row: SceneRow) {
    const eye = this.eye(row);
    const visible = !this.shown(row)?.value;
    if (!eye) return;
    const on = this.on(row);
    const args = guarded(() => eye.args?.(on, visible), undefined) ?? { structure: on.structure, visible };
    const first = visible ? eye.first : undefined;
    if (!first) return this.#track(row, () => this.host.run(eye.command, args));
    // one action: what the show needs first, then the show where there is something to show
    return this.#track(row, async () => {
      const done = await this.host.run(first.command, { structure: on.structure });
      if (!done.ok || guarded(() => first.ready?.(on) === false, false)) return done;
      return this.host.run(eye.command, args);
    });
  }

  /** A double-click, Open and the primary action: its `opens` command, busy until it settles; a placeholder loads. */
  open(row: SceneRow) {
    if (row.place?.kind === 'placeholder') return this.load(row);
    const opens = this.opens(row);
    if (!opens || this.refused(row).value !== undefined) return;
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

  /**
   * A body's debounced edit (`SceneOtherRowContext.edit`): one wait per row and command; the last call's args run, `ms`
   * after it.
   */
  edit(row: SceneRow, owner: object, command: string, run: () => void, ms: number) {
    const key = `${row.key}\0${command}`;
    clearTimeout(this.#edits.get(key)?.timer);
    const timer = setTimeout(() => {
      this.#edits.delete(key);
      run();
    }, ms);
    this.#edits.set(key, { timer, owner });
  }

  /** A body unmounts (folded, unpicked, its row gone): the edits it armed are cancelled (EC-224). */
  cancelEdits(row: SceneRow, owner: object) {
    for (const [key, e] of this.#edits) {
      if (e.owner !== owner || !key.startsWith(`${row.key}\0`)) continue;
      clearTimeout(e.timer);
      this.#edits.delete(key);
    }
  }

  /** The tree's row (Scene's `rowView` for a `place` row). */
  view(row: SceneRow, eyeName?: ReadonlyState<string>): TreeRowView {
    return otherRowView(this, row, eyeName);
  }

  /** The inspector of the picked row. */
  inspector(row: SceneRow, ctx: StructViewContext): Child {
    return <OtherInspector rows={this} row={row} ctx={ctx} />;
  }

  /** The rows shown now (`keys`): what is kept for the others goes (a row gone), but a run still busy. */
  keep(keys: ReadonlySet<string>) {
    for (const [k, u] of this.#unavailable)
      if (!keys.has(k)) {
        u.stop?.();
        this.#unavailable.delete(k);
        for (const said of [...this.#said]) if (said.startsWith(`${k}\0`)) this.#said.delete(said);
      }
    for (const k of this.#shown.keys()) if (!keys.has(k)) this.#shown.delete(k);
    for (const k of this.#made.keys()) if (!keys.has(k)) this.#made.delete(k);
    this.#running.keep(keys);
  }

  dispose() {
    for (const e of this.#edits.values()) clearTimeout(e.timer);
    this.#edits.clear();
    this.#running.keep(new Set());
    this.#shown.clear();
    this.#made.clear();
    for (const u of this.#unavailable.values()) u.stop?.();
    this.#unavailable.clear();
  }
}

/** A button in a row: its click picks nothing (the row's own). */
const quiet = (fn: () => Promise<unknown> | undefined) => (e: MouseEvent) => {
  e.stopPropagation();
  void fn(); // the rows' actions catch and say their own failures (`#track`)
};

/** A row with no menu now: its "…" slot kept empty. */
const NoMenu = new State(false).asReadonly;
const NoReason = new State<string | undefined>(undefined).asReadonly;

/** What an other row's trailing part holds: busy, Retry, Open, the eye. */
function trailing(rows: OtherRows, row: SceneRow, eyeName?: ReadonlyState<string>): Child {
  const item = row.place!;
  const busy = rows.busy(row);
  const opens = rows.opens(row);
  const shown = rows.shown(row);
  const gone = rows.unavailable(row);
  const why = gone && derive(gone, (g) => (g === undefined ? undefined : `Not available: ${g}`));
  return (
    <span style="display: contents;" data-scene-key={row.key} data-struct-other-row={item.entry.id}>
      {/* busy: the eye shows the spinner in its place (styles §8.5); a row without an eye, a mark */}
      {shown ? null : (
        <Show when={busy}>
          {() => (
            <span data-tip="Working">
              <Icon name="loader-circle" size={12} label="Working" />
            </span>
          )}
        </Show>
      )}
      {item.kind === 'placeholder' && item.state === 'failed' ? (
        <Button variant="ghost" size="xs" disabled={busy} onClick={quiet(() => rows.load(row))}>
          Retry
        </Button>
      ) : null}
      {opens
        ? (() => {
            // Open: a spinner in its place while busy; refused, disabled with the reason as its tip
            const refused = rows.refused(row);
            return (
              <Show when={derive(busy, (b) => !b)}>
                {() => (
                  <Button
                    variant="ghost"
                    size="xs"
                    title={derive(refused, (r) => r ?? opens.title)}
                    aria-label={opens.title}
                    disabled={derive(refused, (r) => r !== undefined)}
                    icon={<Icon name="panel-right" />}
                    onClick={quiet(() => rows.open(row))}
                  />
                )}
              </Show>
            );
          })()
        : null}
      {shown ? (
        <Eye
          visible={shown}
          name={eyeName ?? item.entry.label ?? ''}
          onClick={() => void rows.toggle(row)}
          busy={busy}
          {...(why ? { disabled: why } : {})}
        />
      ) : null}
      {/* the "…" (ui's RowMore), while unavailable (its Hide) or what the eye made is there (its Remove); its slot kept,
          so the eye keeps its column */}
      <RowMore
        label={`More for ${item.entry.label ?? ''}`}
        when={rows.hasMenu(row)}
        open={(el) => {
          const r = el.getBoundingClientRect();
          openContextMenu(
            el.closest<HTMLElement>('.msui-root') ?? document.body,
            { x: r.left, y: r.bottom },
            rows.menu(row),
          );
        }}
      />
    </span>
  );
}

const iconOf = (row: SceneRow): IconRef => (row.place?.entry as { icon?: IconRef }).icon ?? 'shapes';

/** The tree's row of an other row (Scene's `rowView` for `place` rows). */
function otherRowView(rows: OtherRows, row: SceneRow, eyeName?: ReadonlyState<string>): TreeRowView {
  const shown = rows.shown(row);
  const gone = rows.unavailable(row);
  return {
    icon: iconOf(row),
    label: row.place!.entry.label ?? '',
    description: rows.line(row),
    // hidden (its eye off) or unavailable (nothing for this structure): dimmed
    muted:
      shown || gone
        ? derive([shown ?? new State(true), gone ?? new State(undefined)], (v, g) => !v || g !== undefined)
        : undefined,
    trailing: trailing(rows, row, eyeName),
    working: rows.busy(row),
  };
}

/**
 * The inspector's body, mounted while its row is picked: its context the view's with the structure and its debounced
 * edits, a pending one cancelled as it unmounts (EC-224).
 */
function Body(props: {
  rows: OtherRows;
  row: SceneRow;
  part: SceneOtherRowPart;
  view: NonNullable<SceneOtherRowPart['view']>;
  ctx: StructViewContext;
}) {
  const { rows, row, part, ctx } = props;
  // this body, as the owner of the row's pending edits: its unmount cancels the edit it armed (EC-224)
  const owner = {};
  let gone = false;
  onCleanup(() => {
    gone = true;
    rows.cancelEdits(row, owner);
  });
  const host = document.createElement('div');
  host.setAttribute('data-struct-other-body', part.id);
  const body: SceneOtherRowContext = Object.assign(Object.create(ctx) as StructViewContext, {
    structure: row.structure!,
    edit(command: string, args: object, ms = EditMs) {
      if (gone) return; // unmounted: nothing armed
      rows.edit(row, owner, command, () => void ctx.viewer.run(command, args), ms);
    },
  });
  onCleanup(mountPlace(ctx.plugin, part.id, props.view, host, body, getScope()!));
  return host;
}

/** The inspector of a picked other row: the row, its body right under it, the primary action; a placeholder's state. */
function OtherInspector(props: { rows: OtherRows; row: SceneRow; ctx: StructViewContext }) {
  const { rows, row } = props;
  const part = rows.part(row);
  const busy = rows.busy(row);
  const gone = rows.unavailable(row);
  const header = (
    <div>
      <ViewRow
        icon={iconOf(row)}
        label={row.place!.entry.label ?? ''}
        description={rows.line(row)}
        trailing={trailing(rows, row)}
        aria-busy={derive(busy, (b) => (b ? 'true' : undefined))}
      />
    </div>
  );
  if (!part)
    return (
      <PinnedHeader header={header}>
        <ViewEmpty>Its extension is not loaded yet.</ViewEmpty>
      </PinnedHeader>
    );
  return (
    <PinnedHeader header={header}>
      {part.view ? (
        <Show
          when={gone ? derive(gone, (g) => g !== undefined) : new State(false)}
          // the body right under the pinned header: the inspector is the row's already (the fold with its label is the
          // tree row's inline body only, never a second one here)
          fallback={() => <Body rows={rows} row={row} part={part} view={part.view!} ctx={props.ctx} />}
        >
          {() => <ViewEmpty>{derive(gone!, (g) => g ?? '')}</ViewEmpty>}
        </Show>
      ) : null}
      {rows.opens(row) ? (
        <ActionFooter
          label={rows.openLabel(row)}
          busy={busy}
          disabled={derive(rows.refused(row), (r) => r !== undefined)}
          reason={rows.refused(row)}
          onApply={() => void rows.open(row)}
        />
      ) : null}
    </PinnedHeader>
  );
}
