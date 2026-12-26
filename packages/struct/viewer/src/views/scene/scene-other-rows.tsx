/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's other rows, drawn (viewer › Scene › Other rows; viewer › Places, Scene other row): the viewer draws the row's
// chrome around the extension's content. A row: its icon, label (cut), line, Open and its eye, one switch from off to
// shown whatever it takes (the part's code, a fetch or a computation, the edit); picked, the inspector: the row, then
// what it says while there is nothing to show, else its node's whole form and the extension's body (mounted only while
// picked, so a pending edit is cancelled as it unmounts: EC-224), and the primary action.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { OwnAction } from '@molstar/ui/components/action/action';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { Pending } from '@molstar/ui/components/button/pending';
import { Icon, type IconRef } from '@molstar/ui/components/icon/icon';
import type { TreeRowView } from '@molstar/ui/components/tree/tree';
import { type Child, getScope, onCleanup, Show } from '@molstar/ui/dom';
import { PinnedHeader } from '@molstar/ui/components/view/pinned-header';
import { ViewEmpty, ViewStack } from '@molstar/ui/components/view/blocks';
import { ViewRow } from '@molstar/ui/components/view/row';
import type { TxSent, TxSpec } from '@molstar/ui/commands/transactions';
import { type ContentState, contentLine } from '@molstar/ui/components/content/content-state';
import { LazyPart } from '@molstar/ui/components/content/lazy-part';
import { ViewContent } from '@molstar/ui/components/content/view-content';
import type { Ref } from '@molstar/struct-plugin';
import { LoadOnce } from '@molstar/ui/load-once';
import { mountPlace } from '../../places.js';
import type { SceneOtherRowContext, SceneOtherRowOn, SceneOtherRowPart, StructPanelContext } from '../../spec.js';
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
   * What each row's eye reads, asked once a row and entry (the row and its inspector share it): a lazy part's loaded
   * entry over its stub's placeholder, at the same key, is asked again (a stub reads off).
   */
  readonly #shown = new Map<string, { readonly entry: unknown; readonly state: ReadonlyState<boolean> }>();
  /** Each row's node, asked once a row and entry, as `#shown`. */
  readonly #node = new Map<
    string,
    { readonly entry: unknown; readonly state: ReadonlyState<Ref | undefined> | undefined }
  >();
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

  get #transactions() {
    return this.host.plugin.commands.transactions;
  }

  /** What the row declares, loaded or not: a stub gives its words, its eye and its `opens`. */
  #decl(row: SceneRow): Partial<SceneOtherRowPart> {
    return (row.place?.entry ?? {}) as Partial<SceneOtherRowPart>;
  }

  /** The loaded entry; none for a placeholder. */
  part(row: SceneRow): SceneOtherRowPart | undefined {
    return row.place?.kind === 'entry' ? (row.place.entry as unknown as SceneOtherRowPart) : undefined;
  }

  /** Busy while its eye is on its way, its `opens` (an async one until it settles), its load or its removal runs. */
  busy(row: SceneRow): ReadonlyState<boolean> {
    return derive(
      [this.#running.busy(row.key), this.#transactions.state(this.#eyeKey(row))],
      (b, s) => b || s?.phase === 'committing',
    );
  }

  /** Busy but for its eye, which says its own. */
  working(row: SceneRow): ReadonlyState<boolean> {
    return this.#running.busy(row.key);
  }

  #failure(row: SceneRow, e: unknown): string {
    const message = e instanceof Error ? e.message : String(e);
    const id = row.place?.entry.id ?? row.key;
    this.host.plugin.models.log.write({
      text: `The place entry "${id}" failed: ${message}`,
      kind: 'warning',
      code: 'struct.place.run-failed',
      source: id,
    });
    return message;
  }

  /** Runs the row's work, busy meanwhile; one that throws is said in the log (a warning), never unhandled. */
  #track(row: SceneRow, work: () => Promise<unknown>) {
    return this.#running.run(row.key, async () => {
      try {
        await work();
      } catch (e) {
        this.#failure(row, e);
      }
    });
  }

  /** A command the row runs, when the plugin has it (as a menu row's): none, its button is not drawn. */
  #composed<C extends { readonly command: string }>(c: C | undefined): C | undefined {
    return c && this.host.plugin.commands.get(c.command) ? c : undefined;
  }

  /** Its `opens`, when its command is composed. */
  opens(row: SceneRow) {
    return this.#composed(this.#decl(row).opens);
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
    return this.#composed(this.#decl(row).eye);
  }

  /** What turning it on does (`about`); none: it does not say. */
  about(row: SceneRow): string | undefined {
    const { about } = this.#decl(row);
    return typeof about === 'function' ? guarded(() => about(this.on(row)), undefined) : about;
  }

  /**
   * The line after its label: what its eye does from the press on (`eye.working`), why it failed, else the extension's
   * own; before its code is in, what turning it on does.
   */
  line(row: SceneRow): ReadonlyState<string> {
    const item = row.place!;
    const own = guarded(() => this.part(row)?.line?.(this.on(row)), undefined);
    const base: ReadonlyState<string> =
      item.kind !== 'placeholder'
        ? (own ?? new State(''))
        : new State(
            item.state === 'failed'
              ? `Could not load: ${item.error ?? 'unknown error'}`
              : item.state === 'loading' && !this.eye(row)
                ? 'Loading…'
                : (this.about(row) ?? ''),
          );
    const gone = this.unavailable(row) ?? new State(undefined);
    return derive([this.content(row), base, gone], (c, l, g) =>
      g !== undefined ? `Not available: ${g}` : c.state === 'loading' || c.state === 'failed' ? contentLine(c)! : l,
    );
  }

  /** Whether there is nothing to show yet: an eye with nothing made (its node, what it can remove, else what it shows). */
  #nothing(row: SceneRow): ReadonlyState<boolean> {
    if (!this.eye(row)) return new State(false);
    const node = this.nodeOf(row);
    if (node) return derive(node, (n) => n === undefined);
    const shown = this.#read(row);
    const made = this.made(row);
    return made
      ? derive([made, shown], (m, s) => !m && !s)
      : this.about(row) !== undefined || row.place!.kind === 'placeholder'
        ? derive(shown, (s) => !s)
        : // one that says nothing of itself: its body does, off too
          new State(false);
  }

  /** What the row has to show (styles §8.6): off, on its way, failed, or what it made. */
  content(row: SceneRow): ReadonlyState<ContentState<true>> {
    const key = this.#eyeKey(row);
    const tx = this.#transactions;
    const working = () => {
      const w = this.eye(row)?.working;
      return typeof w === 'function' ? guarded(() => w(this.on(row)), undefined) : w;
    };
    return derive([this.#nothing(row), tx.value(key), tx.state(key)], (nothing, asked, state): ContentState<true> => {
      if (!nothing) return { state: 'ready', value: true };
      if (asked === true) {
        const what = working();
        return { state: 'loading', ...(what ? { what } : {}) };
      }
      if (state?.phase === 'failed') return { state: 'failed', message: state.reason ?? 'It did not work' };
      const offer = this.about(row);
      return { state: 'off', ...(offer ? { offer: `${offer}.` } : {}) };
    });
  }

  /** Whether the inspector offers its eye in words (Show, Retry): it has one, and nothing to show yet. */
  offered(row: SceneRow): ReadonlyState<boolean> {
    const gone = this.unavailable(row) ?? new State(undefined);
    return derive([this.#nothing(row), gone], (n, g) => n && g === undefined);
  }

  /** The node its row stands for (`node`); none for a row that has none. */
  nodeOf(row: Pick<SceneRow, 'key' | 'structure' | 'place'>): ReadonlyState<Ref | undefined> | undefined {
    const entry = row.place?.entry;
    const had = this.#node.get(row.key);
    if (had && had.entry === entry) return had.state;
    const part = row.place?.kind === 'entry' ? (entry as unknown as SceneOtherRowPart) : undefined;
    const state =
      part?.node && guarded(() => part.node!({ plugin: this.host.plugin, structure: row.structure! }), undefined);
    this.#node.set(row.key, { entry, state });
    return state;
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

  /** ⋯ › Hide: the row dismissed (a later load asks again). */
  hide(row: SceneRow) {
    this.dismiss(row.structure!, row.place!.entry.id);
  }

  /** Whether what its eye shows is shown, as the scene has it; off for a stub. */
  #read(row: SceneRow): ReadonlyState<boolean> {
    const entry = row.place?.entry;
    const had = this.#shown.get(row.key);
    if (had && had.entry === entry) return had.state;
    const eye = this.eye(row);
    const state = guarded(() => eye?.shown?.(this.on(row)), undefined) ?? new State(false);
    this.#shown.set(row.key, { entry, state });
    return state;
  }

  #eyeKey(row: SceneRow) {
    return `${row.key}/on`;
  }

  /**
   * The row's eye as the key it edits (viewer › Scene › Other rows, The switch): one press loads the part's code, runs
   * what the show needs first (a read), then the eye's command, a short edit. The key is the row's, so the loaded entry
   * that takes its stub's place goes on with the same press.
   */
  #spec(row: SceneRow): TxSpec<boolean> | undefined {
    const eye = this.eye(row);
    if (!eye) return undefined;
    const on = this.on(row);
    const item = row.place!;
    return {
      key: this.#eyeKey(row),
      read: this.#read(row),
      label: item.entry.label ?? '',
      background: true,
      send: async (visible, options) => {
        try {
          if (item.kind === 'placeholder') {
            const loaded = await item.retry();
            if (!loaded.ok) return loaded;
            options.signal.throwIfAborted();
          }
          const first = visible ? eye.first : undefined;
          if (first) {
            const done = await this.host.run(first.command, { structure: on.structure }, options);
            // an answer with nothing to show is the row's `unavailable`: no failure of the press
            if (!done.ok || guarded(() => first.ready?.(on) === false, false)) return done;
          }
          const args = guarded(() => eye.args?.(on, visible), undefined) ?? { structure: on.structure, visible };
          return await this.host.run(eye.command, args, options);
        } catch (e) {
          if (options.signal.aborted) return { ok: false, message: 'Cancelled.' };
          return { ok: false, message: this.#failure(row, e) };
        }
      },
    };
  }

  /** Its eye as an action, the row's, the inspector's and its Show's alike; none without one. */
  switchOf(row: SceneRow): OwnAction | undefined {
    const spec = this.#spec(row);
    return spec && this.#transactions.action({ label: spec.label ?? '' }, spec);
  }

  /** Whether its eye reads shown: at what was asked, from the press on; none without an eye. */
  shown(row: SceneRow): ReadonlyState<boolean> | undefined {
    return this.switchOf(row)?.on as ReadonlyState<boolean> | undefined;
  }

  /** The eye's press (Space): how it ended. */
  toggle(row: SceneRow): Promise<TxSent> | undefined {
    const spec = this.#spec(row);
    if (!spec || this.unavailable(row)?.value !== undefined) return undefined;
    return this.#transactions
      .edit(spec, !this.shown(row)!.value)
      .then((r) => (r.ok ? r : { ok: false, message: r.reason }));
  }

  /** A double-click, Open and the primary action: its `opens` command, busy until it settles; a placeholder loads. */
  open(row: SceneRow) {
    const opens = this.opens(row);
    if (!opens && row.place?.kind === 'placeholder' && !this.eye(row)) return this.load(row);
    if (!opens || this.refused(row).value !== undefined) return;
    const on = this.on(row);
    const args = guarded(() => opens.args?.(on), undefined) ?? { structure: on.structure };
    return this.#track(row, () => this.host.run(opens.command, args));
  }

  /** A placeholder's load (a pick of one with no action, Retry): the plugin part, then the viewer part over its stubs. */
  load(row: SceneRow) {
    const item = row.place;
    if (item?.kind !== 'placeholder') return;
    return this.#track(row, () => item.retry());
  }

  /** Picked: nothing starts (a click only picks), but a placeholder that declares no action loads to show its body. */
  picked(row: SceneRow) {
    if (row.place?.kind !== 'placeholder' || row.place.state !== 'stub') return;
    if (!this.eye(row) && !this.opens(row)) void this.load(row);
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
  view(row: SceneRow, more: Child, eyeName?: ReadonlyState<string>): TreeRowView {
    return otherRowView(this, row, more, eyeName);
  }

  /** The inspector of the picked row; `more` and `bar`: its actions, the tree's (viewer › Scene › Tree › Actions). */
  inspector(row: SceneRow, ctx: StructPanelContext, more: Child, bar: Child): Child {
    return <OtherInspector rows={this} row={row} ctx={ctx} more={more} bar={bar} />;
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
    for (const k of this.#node.keys()) if (!keys.has(k)) this.#node.delete(k);
    this.#running.keep(keys);
  }

  dispose() {
    for (const e of this.#edits.values()) clearTimeout(e.timer);
    this.#edits.clear();
    this.#running.keep(new Set());
    this.#shown.clear();
    this.#made.clear();
    this.#node.clear();
    for (const u of this.#unavailable.values()) u.stop?.();
    this.#unavailable.clear();
  }
}

/** A button in a row: its click picks nothing (the row's own). */
const quiet = (fn: () => Promise<unknown> | undefined) => (e: MouseEvent) => {
  e.stopPropagation();
  void fn(); // the rows' actions catch and say their own failures (`#track`)
};

/** What an other row's trailing part holds: busy, Retry, Open, the eye, its "…" (`more`, the tree's). */
function trailing(rows: OtherRows, row: SceneRow, more: Child, eyeName?: ReadonlyState<string>): Child {
  const item = row.place!;
  const busy = rows.working(row);
  const opens = rows.opens(row);
  const eye = rows.switchOf(row);
  const gone = rows.unavailable(row);
  const why = gone && derive(gone, (g) => (g === undefined ? undefined : `Not available: ${g}`));
  return (
    <span style="display: contents;" data-scene-key={row.key} data-struct-other-row={item.entry.id}>
      {/* work that is not the eye's, which says its own (a load, Open, a removal): a mark */}
      <Show when={busy}>
        {() => (
          <span data-tip="Working">
            <Icon name="loader-circle" size={12} label="Working" />
          </span>
        )}
      </Show>
      {item.kind === 'placeholder' && item.state === 'failed' && !eye ? (
        <Button variant="ghost" size="xs" busy={busy} onClick={quiet(() => rows.load(row))}>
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
                    title={opens.title}
                    reason={refused}
                    icon={<Icon name="panel-right" />}
                    onClick={quiet(() => rows.open(row))}
                  />
                )}
              </Show>
            );
          })()
        : null}
      {eye ? <Eye action={eye} name={eyeName ?? item.entry.label ?? ''} {...(why ? { reason: why } : {})} /> : null}
      {more}
    </span>
  );
}

const iconOf = (row: SceneRow): IconRef => (row.place?.entry as { icon?: IconRef }).icon ?? 'shapes';

/** The tree's row of an other row (Scene's `rowView` for `place` rows). */
function otherRowView(rows: OtherRows, row: SceneRow, more: Child, eyeName?: ReadonlyState<string>): TreeRowView {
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
    trailing: trailing(rows, row, more, eyeName),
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
  ctx: StructPanelContext;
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
  const body: SceneOtherRowContext = Object.assign(Object.create(ctx) as StructPanelContext, {
    structure: row.structure!,
    edit(command: string, args: object, ms = EditMs) {
      if (gone) return; // unmounted: nothing armed
      rows.edit(row, owner, command, () => void ctx.viewer.run(command, args), ms);
    },
  });
  onCleanup(mountPlace(ctx.plugin, part.id, props.view, host, body, getScope()!));
  return host;
}

/** The node's form, one chunk for every row that has a node. */
const NodeFormCode = new LoadOnce(() => import('./scene-node-form.js'));

/**
 * The inspector of a picked other row: the row, then what it says while there is nothing to show (its Show is the bar's),
 * else its node's whole form and the extension's body, and the primary action.
 */
function OtherInspector(props: { rows: OtherRows; row: SceneRow; ctx: StructPanelContext; more: Child; bar: Child }) {
  const { rows, row } = props;
  const part = rows.part(row);
  const node = rows.nodeOf(row);
  const busy = rows.busy(row);
  const gone = rows.unavailable(row);
  const header = (
    <ViewStack gap="blocks">
      <ViewRow
        icon={iconOf(row)}
        label={row.place!.entry.label ?? ''}
        description={rows.line(row)}
        trailing={trailing(rows, row, props.more)}
        aria-busy={derive(busy, (b) => (b ? 'true' : undefined))}
      />
      {props.bar}
    </ViewStack>
  );
  // unavailable first: its reason is all there is to say
  const content = derive(
    [rows.content(row), gone ?? new State(undefined)],
    (c, g): ContentState<true> => (g === undefined ? c : { state: 'unavailable', why: g }),
  );
  return (
    <PinnedHeader header={header}>
      {rows.eye(row) || gone || part?.view ? (
        <ViewContent state={content}>
          {() => (
            <ViewStack gap="sections">
              {node ? (
                <Show when={node}>
                  {(id) => (
                    <LazyPart code={NodeFormCode} what="Its settings">
                      {(m) => <m.NodeForm ctx={props.ctx} id={id} />}
                    </LazyPart>
                  )}
                </Show>
              ) : null}
              {part?.view ? <Body rows={rows} row={row} part={part} view={part.view} ctx={props.ctx} /> : null}
            </ViewStack>
          )}
        </ViewContent>
      ) : rows.about(row) ? (
        <ViewEmpty>{`${rows.about(row)}.`}</ViewEmpty>
      ) : null}
      {rows.opens(row) ? (
        <ActionFooter
          action={{ label: rows.openLabel(row), reason: rows.refused(row), run: () => void rows.open(row) }}
          busy={busy}
        />
      ) : null}
    </PinnedHeader>
  );
}
