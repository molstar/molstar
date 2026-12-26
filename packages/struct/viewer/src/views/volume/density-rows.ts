/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A structure's Density row and its channels (viewer › Volume › Rows), headless, a chunk Scene loads at the first
// structure: the streaming as `plugin.models.density` holds it (committed ⊕ pending: a channel dragged in the Density
// form shows here in the same flush), read by `volume.get-streaming` when its nodes move; the row's facts, eye and menu,
// a channel's level, color and eye, each action a `volume.set-streaming` run as the person's.

import { derive, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import type { OwnAction } from '@molstar/ui/components/action/action';
import { Pending } from '@molstar/ui/components/button/pending';
import { DefaultContentWords } from '@molstar/ui/components/content/content-state';
import type { Transactions, TxField, TxSpec } from '@molstar/ui/commands/transactions';
import type { LevelUnit } from '../../parts/iso-level/units.js';
import type { Ref, SceneNode, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { DensityStreams, StreamingState } from '@molstar/struct-plugin/default';
import { hexOf } from './volume-words.js';
import type { EditRunOptions } from '../run-options.js';

export interface DensityRowsHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object, options?: EditRunOptions): Promise<StructResult>;
}

const num = (n: number) => n.toFixed(2).replace('-', '−');

export class DensityRows {
  /** The plugin's streams, committed ⊕ pending (plugin › Models › Overlay). */
  readonly density: DensityStreams;
  readonly #streams: ReadonlyState<ReadonlyMap<Ref, StreamingState>>;
  /** What each structure's last read was asked for (its node's and its density's versions). */
  readonly #asked = new Map<Ref, string>();
  /** Each structure's latest read: an earlier one that answers later is dropped. */
  readonly #reads = new Map<Ref, number>();
  /**
   * A turn-on that failed leaves no node: its message, until a run succeeds (the row says why; the eye retries). An edit
   * that fails while streaming is on is not one: the stream is still there.
   */
  readonly #failed = new State<ReadonlyMap<Ref, string>>(new Map());
  /** Structures whose latest read failed: why, until one succeeds (what was read before stays shown). */
  readonly #unread = new State<ReadonlyMap<Ref, string>>(new Map());
  readonly #pending = new Pending();
  #disposed = false;
  readonly #stop: () => void;

  constructor(
    private readonly host: DensityRowsHost,
    /** σ or map units, shared with the volume rows and the inspectors. */
    readonly unit: State<LevelUnit>,
  ) {
    this.density = (host.plugin.models as unknown as { density: DensityStreams }).density;
    this.#streams = this.density.state;
    // a new region streamed (no node moves): its structure read again, for the region's histograms (viewer › Volume ›
    // Density)
    const regions = host.plugin.models.densityRegions as ReadonlyState<ReadonlyMap<Ref, number>> | undefined;
    let seen = regions?.value ?? new Map<Ref, number>();
    this.#stop = regions
      ? listen(regions, () => {
          const now = regions.value;
          for (const [structure, n] of now) {
            if (seen.get(structure) !== n && this.#streams.value.has(structure)) void this.read(structure);
          }
          seen = now;
        })
      : () => {};
  }

  get streamState(): ReadonlyState<ReadonlyMap<Ref, StreamingState>> {
    return this.#streams;
  }

  get transactions(): Transactions {
    return this.host.plugin.commands.transactions;
  }

  get failures(): ReadonlyState<ReadonlyMap<Ref, string>> {
    return this.#failed;
  }

  /** Why a structure's streaming could not be read, while nothing of it is known. */
  unread(structure: Ref): ReadonlyState<string | undefined> {
    return derive([this.#unread, this.#streams], (unread, streams) =>
      streams.has(structure) ? undefined : unread.get(structure),
    );
  }

  /** Why there is nothing to show of it: its stream could not be read, or be turned on; the inspector's one line of it. */
  why(structure: Ref): ReadonlyState<string | undefined> {
    return derive(
      [this.unread(structure), this.#failed, this.#streams, this.starting(structure)],
      (unread, f, s, starting) => {
        const now = s.get(structure);
        if (starting) return undefined;
        const failure = now?.state === 'failed' ? (now.message ?? 'failed') : now?.on ? undefined : f.get(structure);
        if (failure !== undefined) return `Streaming failed: ${failure}`;
        return unread === undefined ? undefined : `The density could not be read: ${unread}`;
      },
    );
  }

  /** It tried again, by a person after it failed: the read, or the turn-on where that failed since. */
  rereading(structure: Ref): OwnAction {
    return this.#pending.action(`read:${structure}`, {
      label: DefaultContentWords.retry,
      icon: 'refresh-cw',
      run: () =>
        this.failed(structure) || this.isBehind(structure)
          ? this.setStreaming({ structure, retry: true })
          : this.read(structure),
    });
  }

  /** The structure's streaming as last read; read again when the structure or its density node moved (EC-119). */
  stream(structure: SceneNode, density: SceneNode | undefined): StreamingState | undefined {
    const key = `${structure.version}:${density?.version ?? ''}`;
    if (this.#asked.get(structure.id) !== key) {
      this.#asked.set(structure.id, key);
      void this.read(structure.id);
    }
    return this.#streams.value.get(structure.id);
  }

  /** The structure's streaming read again; a read overtaken by a later one is dropped. */
  async read(structure: Ref): Promise<StreamingState | undefined> {
    const seq = (this.#reads.get(structure) ?? 0) + 1;
    this.#reads.set(structure, seq);
    const r = await (
      this.host.plugin.commands as unknown as {
        run(id: string, args: object): Promise<StructResult<StreamingState>>;
      }
    ).run('volume.get-streaming', { structure });
    if (this.#disposed || this.#reads.get(structure) !== seq) return undefined;
    if (r.ok ? this.#unread.value.has(structure) : this.#unread.value.get(structure) !== r.message) {
      const unread = new Map(this.#unread.value);
      if (r.ok) unread.delete(structure);
      else unread.set(structure, r.message);
      this.#unread.set(unread);
    }
    // the run committed its read to `models.density`: what this view reads
    return r.ok ? r.value : undefined;
  }

  /**
   * A structure's Other: its Density apart (offered, on or failed: shown), the streams watched. `mayHave`: its file says
   * it has a map, so a read that failed is a failure to tell; without, there is nothing to miss.
   */
  split(s: SceneNode, all: readonly SceneNode[], mayHave: boolean, watch: (s: ReadonlyState<unknown>) => void) {
    const density = all.find((n) => n.kind === 'density');
    const other = density ? all.filter((n) => n !== density) : all;
    watch(this.#streams);
    watch(this.#failed);
    watch(this.#unread);
    const now = this.stream(s, density);
    const failed = this.#failed.value.has(s.id) || (mayHave && !now && this.#unread.value.has(s.id));
    return { other, density, streamed: !!density || !!now?.offered || !!now?.on || failed };
  }

  /** Failed: the info cell failed, or a turn-on failed and left no stream. Only then the eye and the menu retry. */
  failed(structure: Ref): boolean {
    const s = this.#streams.value.get(structure);
    return s?.state === 'failed' || (this.#failed.value.has(structure) && !s?.on);
  }

  /** On, and its newest region could not be read: the one before is drawn. Its menu retries; the eye turns it off. */
  isBehind(structure: Ref): boolean {
    const s = this.#streams.value.get(structure);
    return s?.state === 'on' && s.message !== undefined;
  }

  facts(structure: Ref): ReadonlyState<string> {
    return derive(
      [this.#streams, this.#failed, this.starting(structure), this.#unread],
      (streams, failed, starting, unread) => {
        const s = streams.get(structure);
        if (starting) return 'Fetching the density…';
        if (s?.state === 'failed') return `failed${s.message ? `: ${s.message}` : ''}`;
        const message = failed.get(structure);
        if (message !== undefined && !s?.on) return `failed: ${message}`;
        if (!s) return unread.has(structure) ? `could not be read: ${unread.get(structure)}` : '';
        if (!s.on) return 'off';
        if (s.reading) return 'Fetching the density…';
        const what = [s.kind === 'em' ? 'EM' : s.kind === 'x-ray' ? 'X-ray' : s.kind, s.entry]
          .filter(Boolean)
          .join(' ');
        if (s.message !== undefined) return `${what} · the region before, the new one failed: ${s.message}`;
        return s.state === 'waiting' ? `${what} · waiting` : what;
      },
    );
  }

  on(structure: Ref): ReadonlyState<boolean> {
    return derive(this.#streams, (s) => !!s.get(structure)?.on);
  }

  /**
   * The Density row's eye: on and off (`volume.set-streaming { on }`); after a failure it retries (`retry: true`). A
   * failure is the row's facts and the status line's (the viewer's run posts it).
   */
  eyeSpec(structure: Ref): TxSpec<boolean> {
    return {
      key: `density:${structure}/on`,
      read: this.on(structure),
      label: 'Density streaming',
      send: (on, o) =>
        this.setStreaming(
          on ? { structure, ...(this.failed(structure) ? { retry: true } : {}) } : { structure, on: false },
          o,
        ),
    };
  }

  /** That eye as an action: the row's, its inspector's, and (named) the buttons that turn it on or off. */
  eye(structure: Ref, look: Pick<OwnAction, 'label' | 'icon'> = { label: 'Density' }): OwnAction {
    return this.transactions.action(look, this.eyeSpec(structure));
  }

  /** Being turned on now (asked, not streaming yet). */
  starting(structure: Ref): ReadonlyState<boolean> {
    return derive(
      [this.transactions.value(`density:${structure}/on`), this.on(structure)],
      (asked, on) => !!asked && !on,
    );
  }

  /** A `volume.set-streaming` run; a failed turn-on kept for the row, the state read again. */
  async setStreaming(
    args: { structure: Ref } & Record<string, unknown>,
    options?: EditRunOptions,
  ): Promise<StructResult> {
    const r = await this.host.run('volume.set-streaming', args, options);
    const now = await this.read(args.structure);
    const failed = new Map(this.#failed.value);
    // a failed edit of a live stream is the run's failure (the status line's), not the row's
    // turned back on its way: no failure
    // a stream there says its failure itself, and takes it along when it goes (Undo)
    if (r.ok || now?.on || now?.state === 'failed' || options?.signal?.aborted) failed.delete(args.structure);
    else failed.set(args.structure, r.message);
    this.#failed.set(failed);
    return r;
  }

  /** `boxify` as its button: at work until the box is made, one press. */
  boxifying(structure: Ref): OwnAction {
    return this.#pending.action(`boxify:${structure}`, {
      label: 'Make the box permanent',
      run: () => this.boxify(structure),
    });
  }

  /** v5's Boxify (`volume.boxify-streaming`): the box around the focus made permanent; the state read again. */
  async boxify(structure: Ref): Promise<StructResult> {
    const r = await this.host.run('volume.boxify-streaming', { structure });
    await this.read(structure);
    return r;
  }

  /** A channel as its Density's read says. */
  channelOf(structure: Ref | undefined, ref: Ref) {
    return derive(this.#streams, (s) =>
      structure ? s.get(structure)?.channels.find((c) => c.ref === ref) : undefined,
    );
  }

  channelFacts(structure: Ref | undefined, ref: Ref): ReadonlyState<string> {
    return derive(this.channelOf(structure, ref), (c) => (c ? `${num(c.level)} σ` : ''));
  }

  channelColor(structure: Ref | undefined, ref: Ref): ReadonlyState<string | undefined> {
    return derive(this.channelOf(structure, ref), (c) => (c ? hexOf(c.color) : undefined));
  }

  /** A channel's color as a control sets it where it stands: its picker's drag one step, one value with the inspector's. */
  colorField(structure: Ref | undefined, ref: Ref): TxField<number> | undefined {
    const name = this.channelOf(structure, ref).value?.name;
    if (!structure || name === undefined) return undefined;
    return this.transactions.field(this.density.editSpec(structure, name, 'color') as TxSpec<number>);
  }

  /** A channel's eye: the stream's (`channels: { [name]: { on } }`), the form's key, so the form and the row agree. */
  channelEyeSpec(structure: Ref | undefined, ref: Ref): TxSpec<boolean> | undefined {
    const name = this.channelOf(structure, ref).value?.name;
    if (!structure || name === undefined) return undefined;
    return this.density.editSpec(structure, name, 'on') as TxSpec<boolean>;
  }

  dispose() {
    this.#disposed = true;
    this.#stop();
  }
}
