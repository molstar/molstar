/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `plugin.models.density` (plugin › Volumes › Streaming, › Models › Overlay): each structure's density streaming as
// `volume.get-streaming` reads it, committed ⊕ pending: a channel's field dragged shows in every reader (the Density
// form, Scene's channel row) in the flush it is made. `edit` opens a channel field's transaction; `committed` is the
// engine's value, for what must never hold a value half dragged.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { Transaction, Transactions, TxSent, TxSpec } from '@molstar/ui/commands/transactions';
import { keepSame } from '@molstar/ui/forms/params-form';
import type { StructCommandManager } from '../../commands/table.js';
import { overlay } from '../../models/overlay.js';
import type { Ref } from '../../models/scene-types.js';
import type { StreamingChannel, StreamingState } from './index.js';

/** A channel's fields a transaction edits (the Density form's rows, the histogram's markers). */
export type DensityField = 'on' | 'level' | 'color' | 'opacity' | 'wireframe';

const Prefix = 'density:';

/** A channel field's key (ui commands §4.8): the structure's ref, the channel's engine name, the field. */
export const densityKey = (structure: Ref, channel: string, field: DensityField) =>
  `${Prefix}${structure}/${channel}/${field}`;

/** The state with one channel field set (only the records on its path copied). */
function withField(state: StreamingState, channel: string, field: string, value: unknown): StreamingState {
  const i = state.channels.findIndex((c) => c.name === channel);
  if (i < 0 || Object.is((state.channels[i] as unknown as Record<string, unknown>)[field], value)) return state;
  const channels = state.channels.slice();
  channels[i] = { ...state.channels[i], [field]: value } as StreamingChannel;
  return { ...state, channels };
}

/** `next` with what equals `prev`'s kept as `prev`'s: each channel by its name, then the rest. */
function keepStreaming(prev: StreamingState, next: StreamingState): StreamingState {
  const channels = next.channels.map((c) =>
    keepSame(
      prev.channels.find((p) => p.name === c.name),
      c,
    ),
  );
  const same = channels.length === prev.channels.length && channels.every((c, i) => c === prev.channels[i]);
  return keepSame(prev, { ...next, channels: same ? prev.channels : channels });
}

export class DensityStreams {
  readonly #committed = new State<ReadonlyMap<Ref, StreamingState>>(new Map());
  /** Committed ⊕ pending, by structure. */
  readonly state: ReadonlyState<ReadonlyMap<Ref, StreamingState>>;
  /** Reads a structure's streaming from the engine: set by the commands' chunk when it loads. */
  reader: ((structure: Ref) => Promise<StreamingState | undefined>) | undefined;
  #refreshing = false;
  readonly #parsed = new Map<string, [Ref, string, string]>();

  constructor(
    private readonly transactions: Transactions,
    private readonly commands: () => StructCommandManager,
  ) {
    this.state = overlay(this.#committed, transactions, Prefix, (value, key, v) => {
      // a key parsed once (a drag's every frame composes it again)
      let parsed = this.#parsed.get(key);
      if (!parsed) {
        parsed = key.slice(Prefix.length).split('/') as [Ref, string, string];
        this.#parsed.set(key, parsed);
      }
      const [structure, channel, field] = parsed;
      const s = value.get(structure);
      if (!s) return value;
      const next = withField(s, channel, field, v);
      if (next === s) return value;
      const out = new Map(value);
      out.set(structure, next);
      return out;
    });
  }

  /** A structure's streaming (committed ⊕ pending). */
  stream(structure: Ref): ReadonlyState<StreamingState | undefined> {
    let s = this.#streams.get(structure);
    if (!s) {
      s = derive(this.state, (m) => m.get(structure));
      this.#streams.set(structure, s);
    }
    return s;
  }

  /** One state per structure (a read command and every view read it again and again). */
  readonly #streams = new Map<Ref, ReadonlyState<StreamingState | undefined>>();

  /** The engine's value, no edit laid over (History, saving, an agent). */
  committed(structure: Ref): StreamingState | undefined {
    return this.#committed.value.get(structure);
  }

  /** @internal A read of the engine (`volume.get-streaming`, the end of a `volume.set-streaming`). */
  _commit(structure: Ref, state: StreamingState): void {
    const now = this.#committed.value;
    const prev = now.get(structure);
    // a read equal to the last tells nothing (a settle to the dragged value, a read after each engine change); a
    // changed one keeps its untouched channels' records
    const kept = prev ? keepStreaming(prev, state) : state;
    if (kept === prev) return;
    const next = new Map(now);
    next.set(structure, kept);
    this.#committed.set(next);
  }

  /**
   * @internal Cells the engine removed: a structure among them is forgotten (its committed streaming, its state, its
   * parsed keys), so no stale entry outlives it.
   */
  _prune(removed: readonly string[]): void {
    if (removed.length === 0) return;
    const now = this.#committed.value;
    let next: Map<Ref, StreamingState> | undefined;
    for (const ref of removed) {
      this.#streams.delete(ref);
      if (!now.has(ref)) continue;
      next ??= new Map(now);
      next.delete(ref);
    }
    if (!next) return;
    for (const [key, [structure]] of this.#parsed) if (!next.has(structure)) this.#parsed.delete(key);
    this.#committed.set(next);
  }

  /** @internal The engine changed outside a read (Undo, a restore): the known structures read again, once. */
  _invalidate(): void {
    if (this.#refreshing || !this.reader || this.#committed.value.size === 0) return;
    this.#refreshing = true;
    void Promise.resolve().then(async () => {
      this.#refreshing = false;
      for (const structure of [...this.#committed.value.keys()]) {
        const s = await this.reader?.(structure);
        if (s) this._commit(structure, s);
      }
    });
  }

  /**
   * A channel field's edit (ui commands §4.8): sent as `volume.set-streaming { channels: { [channel]: … } }` with the
   * transaction's gesture (the command coalesces: one step). A level re-makes the channel's visual: one send at the
   * release (`live: false`); the rest live.
   */
  edit(structure: Ref, channel: string, field: DensityField): Transaction<unknown> {
    return this.transactions.begin(this.editSpec(structure, channel, field));
  }

  /** What `edit` begins, for a control that begins its own (`transactions.field`: a row's color). */
  editSpec(
    structure: Ref,
    channel: string,
    field: DensityField,
    commands: () => { run(id: string, args: object, o: object): Promise<TxSent> } = this.commands as never,
  ): TxSpec<unknown> {
    const fieldOf = (s: StreamingState | undefined) =>
      (s?.channels.find((c) => c.name === channel) as unknown as Record<string, unknown> | undefined)?.[field];
    return {
      key: densityKey(structure, channel, field),
      read: derive(this.#committed, (m) => fieldOf(m.get(structure))),
      live: field !== 'level',
      label: 'Density streaming',
      send: (value, { gesture, signal }) => {
        // a channel's args carry its eye (`on`): the latest intent (an eye unticked a moment ago, still being sent, is
        // off), never the committed one; the field sent over it (the eye itself, for `on`)
        const on = this.state.value.get(structure)?.channels.find((c) => c.name === channel)?.on ?? true;
        const channels = { [channel]: { on, [field]: value } };
        return commands().run('volume.set-streaming', { structure, channels }, { gesture, signal });
      },
    };
  }
}
