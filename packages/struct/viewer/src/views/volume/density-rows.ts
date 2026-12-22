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
import type { ContextMenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { Transactions } from '@molstar/ui/commands/transactions';
import type { LevelUnit } from '../../parts/iso-level/units.js';
import type { Ref, SceneNode, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { DensityStreams, StreamingState } from '@molstar/struct-plugin/default';
import { hexOf } from './volume-words.js';

export interface DensityRowsHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object, options?: { gesture?: string }): Promise<StructResult>;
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
    // the run committed its read to `models.density`: what this view reads
    if (this.#disposed || this.#reads.get(structure) !== seq || !r.ok || !r.value) return undefined;
    return r.value;
  }

  /** A structure's Other: its Density apart (offered, on or failed: shown), the streams watched. */
  split(s: SceneNode, all: readonly SceneNode[], watch: (s: ReadonlyState<unknown>) => void) {
    const density = all.find((n) => n.kind === 'density');
    const other = density ? all.filter((n) => n !== density) : all;
    watch(this.#streams);
    watch(this.#failed);
    const now = this.stream(s, density);
    return { other, density, streamed: !!density || !!now?.offered || !!now?.on || this.#failed.value.has(s.id) };
  }

  /** Failed: the info cell failed, or a turn-on failed and left no stream. Only then the eye and the menu retry. */
  failed(structure: Ref): boolean {
    const s = this.#streams.value.get(structure);
    return s?.state === 'failed' || (this.#failed.value.has(structure) && !s?.on);
  }

  facts(structure: Ref): ReadonlyState<string> {
    return derive([this.#streams, this.#failed], (streams, failed) => {
      const s = streams.get(structure);
      if (s?.state === 'failed') return `failed${s.message ? `: ${s.message}` : ''}`;
      const message = failed.get(structure);
      if (message !== undefined && !s?.on) return `failed: ${message}`;
      if (!s) return '';
      if (!s.on) return 'off';
      const what = [s.kind === 'em' ? 'EM' : s.kind === 'x-ray' ? 'X-ray' : s.kind, s.entry].filter(Boolean).join(' ');
      return s.state === 'waiting' ? `${what} · waiting` : what;
    });
  }

  on(structure: Ref): ReadonlyState<boolean> {
    return derive(this.#streams, (s) => !!s.get(structure)?.on);
  }

  /**
   * The Density row's eye: on and off (`volume.set-streaming { on }`); after a failure it retries (`retry: true`). A
   * failure is the row's facts and the status line's (the viewer's run posts it).
   */
  toggle(structure: Ref): Promise<StructResult> {
    const s = this.#streams.value.get(structure);
    if (this.failed(structure)) return this.setStreaming({ structure, retry: true });
    return this.setStreaming(s?.on ? { structure, on: false } : { structure });
  }

  /** A `volume.set-streaming` run; a failed turn-on kept for the row, the state read again. */
  async setStreaming(args: { structure: Ref } & Record<string, unknown>, gesture?: string): Promise<StructResult> {
    const r = await this.host.run('volume.set-streaming', args, gesture === undefined ? undefined : { gesture });
    const now = await this.read(args.structure);
    const failed = new Map(this.#failed.value);
    // a failed edit of a live stream is the run's failure (the status line's), not the row's
    if (r.ok || now?.on) failed.delete(args.structure);
    else failed.set(args.structure, r.message);
    this.#failed.set(failed);
    return r;
  }

  /** v5's Boxify (`volume.boxify-streaming`): the box around the focus made permanent; the state read again. */
  async boxify(structure: Ref): Promise<StructResult> {
    const r = await this.host.run('volume.boxify-streaming', { structure });
    await this.read(structure);
    return r;
  }

  menu(structure: Ref): ContextMenuItem[] {
    const run = (args: object) => () => void this.setStreaming({ structure, ...args });
    if (this.failed(structure)) return [{ id: 'retry', label: 'Retry', icon: 'refresh-cw', run: run({ retry: true }) }];
    return [
      this.#streams.value.get(structure)?.on
        ? { id: 'off', label: 'Stop streaming', icon: 'eye-off', run: run({ on: false }) }
        : { id: 'on', label: 'Stream density', icon: 'cloud', run: run({}) },
    ];
  }

  /** The structure menu's Stream density, while it is offered and off. */
  structureMenu(structure: Ref): ContextMenuItem[] {
    const s = this.#streams.value.get(structure);
    if (!s?.offered || s.on) return [];
    return [
      {
        id: 'stream-density',
        label: 'Stream density',
        icon: 'cloud',
        run: () => void this.setStreaming({ structure }),
      },
    ];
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

  /** A channel's eye: the stream's (`channels: { [name]: { on } }`), so the form and the row agree. */
  toggleChannel(structure: Ref | undefined, ref: Ref, visible: boolean) {
    const c = this.channelOf(structure, ref).value;
    if (!structure || !c) return;
    return this.setStreaming({ structure, channels: { [c.name]: { on: !visible } } });
  }

  dispose() {
    this.#disposed = true;
    this.#stop();
  }
}
