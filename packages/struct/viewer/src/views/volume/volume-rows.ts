/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's volume rows (viewer › Volume › Rows), headless: what a volume's, a volume representation's, a structure's
// Density's and a density channel's row shows (its words, level in the shared unit, color mark, eye) and its "…"
// items, each action a command run as the person's. Scene's tree asks it for these rows only, and loads it (a chunk of
// its own) once there is a volume or a structure: the app's start carries none of it. The inspectors are another chunk's
// (`volume-inspector.ts`).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { ContextMenuItem } from '@molstar/ui/components/context-menu/context-menu';
import { type ValueUnit, valueText } from '@molstar/ui/components/histogram/histogram';
import type { Ref, SceneNode, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { StreamingState, VolumeInfo, VolumeLevelInfo } from '@molstar/struct-plugin/default';
import type { SceneRow } from '../scene/scene-tree.js';
import { VolumeTypeIcons, VolumeTypeWords } from './volume-words.js';

export { densityKey, densityOf, VolumeTypeIcons, VolumeTypeWords } from './volume-words.js';

export interface VolumeRowsHost {
  readonly plugin: StructPlugin;
  run(id: string, args?: object, options?: { gesture?: string }): Promise<StructResult>;
}

/** What a volume's "…" adds (`volume.add-representation`'s types). */
const Adds: readonly [string, string][] = [
  ['isosurface', 'Isosurface'],
  ['direct-volume', 'Direct volume'],
  ['slice', 'Slice'],
  ['dots', 'Dots'],
];

export const hexOf = (c: number) => `#${c.toString(16).padStart(6, '0')}`;
const num = (n: number, digits = 2) => n.toFixed(digits).replace('-', '−');

export class VolumeRows {
  /** σ or map units: the rows' levels and the inspectors' share it (one switch). */
  readonly unit = new State<ValueUnit>('sigma');
  readonly #streams = new State<ReadonlyMap<Ref, StreamingState>>(new Map());
  /** What each structure's last read was asked for (its node's and its density's versions). */
  readonly #asked = new Map<Ref, string>();
  /** A turn-on that failed leaves no node: its message, until a run succeeds (the row says why; the eye retries). */
  readonly #failed = new State<ReadonlyMap<Ref, string>>(new Map());
  #disposed = false;

  constructor(private readonly host: VolumeRowsHost) {}

  get #models() {
    return this.host.plugin.models;
  }

  /** Streaming is composed: Density rows are offered. */
  get streams(): boolean {
    return this.host.plugin.commands.get('volume.get-streaming') !== undefined;
  }

  /** What the rows read of the streams (the tree watches it). */
  get streamState(): ReadonlyState<ReadonlyMap<Ref, StreamingState>> {
    return this.#streams;
  }

  get failures(): ReadonlyState<ReadonlyMap<Ref, string>> {
    return this.#failed;
  }

  /**
   * A structure's streaming as last read; read again when the structure or its density node moved. Its Density row is
   * shown when it is offered, on or failed (EC-119).
   */
  stream(structure: SceneNode, density: SceneNode | undefined): StreamingState | undefined {
    const key = `${structure.version}:${density?.version ?? ''}`;
    if (this.#asked.get(structure.id) !== key) {
      this.#asked.set(structure.id, key);
      void this.read(structure.id);
    }
    return this.#streams.value.get(structure.id);
  }

  /** The structure's streaming read again (after a run that changed it). */
  async read(structure: Ref): Promise<StreamingState | undefined> {
    const r = await (
      this.host.plugin.commands as unknown as {
        run(id: string, args: object): Promise<StructResult<StreamingState>>;
      }
    ).run('volume.get-streaming', { structure });
    if (this.#disposed || !r.ok || !r.value) return undefined;
    const next = new Map(this.#streams.value);
    next.set(structure, r.value);
    this.#streams.set(next);
    return r.value;
  }

  shown(structure: Ref): boolean {
    const s = this.#streams.value.get(structure);
    return !!s && (s.offered || s.on) ? true : this.#failed.value.has(structure);
  }

  // --- what Scene's tree asks of a row (undefined: not a volume row, the tree's own) ---

  /** A structure's Other: its Density apart (offered, on or failed: shown), the streams watched. */
  split(s: SceneNode, all: readonly SceneNode[], watch: (s: ReadonlyState<unknown>) => void) {
    const density = all.find((n) => n.kind === 'density');
    const other = density ? all.filter((n) => n !== density) : all;
    if (this.streams) {
      watch(this.#streams);
      watch(this.#failed);
      this.stream(s, density);
    }
    return { other, density, streamed: !!density || this.shown(s.id) };
  }

  #structureOf(ref: Ref) {
    return this.host.plugin.models.scene.structureOf(ref);
  }

  /** A volume representation is named by its type (it has no name of its own). */
  label(row: SceneRow, node: ReadonlyState<SceneNode | undefined>): ReadonlyState<string> | undefined {
    if (row.kind !== 'volume-representation') return undefined;
    return derive([this.reprLabel(row.id!), node], (t, n) => t ?? n?.label ?? '');
  }

  facts(row: SceneRow): ReadonlyState<string> | undefined {
    if (row.type === 'density') return this.densityFacts(row.structure!);
    if (row.type !== 'node') return undefined;
    if (row.kind === 'volume') return this.volumeFacts(row.id!);
    if (row.kind === 'volume-representation') return this.reprFacts(row.id!);
    if (row.kind === 'density-channel') return this.channelFacts(this.#structureOf(row.id!), row.id!);
    return undefined;
  }

  color(row: SceneRow): ReadonlyState<string | undefined> | undefined {
    if (row.kind === 'volume-representation') return this.reprColor(row.id!);
    if (row.kind === 'density-channel') return this.channelColor(this.#structureOf(row.id!), row.id!);
    return undefined;
  }

  icon(row: SceneRow): ReadonlyState<string> | undefined {
    if (row.type === 'density') return new State('cloud');
    if (row.kind !== 'volume-representation') return undefined;
    return derive(this.level(row.id!), (l) => VolumeTypeIcons[l?.type ?? ''] ?? 'volume');
  }

  /** A Density's eye or a channel's (the stream's); false for another row. */
  toggle(row: SceneRow, shown: boolean): boolean {
    if (row.type === 'density') void this.toggleDensity(row.structure!);
    else if (row.kind === 'density-channel') this.toggleChannel(this.#structureOf(row.id!), row.id!, shown);
    else return false;
    return true;
  }

  /** The structure menu's Stream density, while it is offered and off. */
  structureMenu(structure: Ref): ContextMenuItem[] {
    if (!this.#streams.value.get(structure)?.offered || this.densityOn(structure).value) return [];
    return [
      {
        id: 'stream-density',
        label: 'Stream density',
        icon: 'cloud',
        run: () => void this.setStreaming({ structure }),
      },
    ];
  }

  // --- a volume and its representations ---

  info(ref: Ref): ReadonlyState<VolumeInfo | undefined> {
    const volumes = this.#models.volumes;
    return volumes
      ? derive(volumes, (vs) => vs.find((v) => v.ref === ref || v.representations.includes(ref)))
      : new State(undefined);
  }

  level(ref: Ref): ReadonlyState<VolumeLevelInfo | undefined> {
    return derive(this.info(ref), (v) => v?.levels.find((l) => l.ref === ref));
  }

  /** A volume's facts: its grid and voxel size ("80 × 100 × 144 · 0.96 Å"). */
  volumeFacts(ref: Ref): ReadonlyState<string> {
    return derive(this.info(ref), (v) => (v ? `${v.grid.join(' × ')} · ${Number(v.voxelSize.toPrecision(3))} Å` : ''));
  }

  /** A representation's label: its type in words. */
  reprLabel(ref: Ref): ReadonlyState<string | undefined> {
    return derive(this.level(ref), (l) => (l ? (VolumeTypeWords[l.type] ?? l.type) : undefined));
  }

  /** A representation's facts: its level in the shared unit ("1.50 σ"). */
  reprFacts(ref: Ref): ReadonlyState<string> {
    return derive([this.info(ref), this.unit], (v, unit) => {
      const l = v?.levels.find((x) => x.ref === ref);
      return v && l?.level ? valueText(unit, l.level.value, v.stats) : '';
    });
  }

  /** A representation's color mark: its uniform color; none for a theme by value. */
  reprColor(ref: Ref): ReadonlyState<string | undefined> {
    return derive(this.level(ref), (l) => (l?.color !== undefined ? hexOf(l.color) : undefined));
  }

  /** A volume's "…": Add representation › (its types), then the tree's own (Move…, Clip this…, Remove). */
  volumeMenu(ref: Ref): ContextMenuItem[] {
    if (this.host.plugin.commands.get('volume.add-representation') === undefined) return [];
    return [
      {
        id: 'add-representation',
        label: 'Add representation',
        icon: 'plus',
        run: () => {},
        items: Adds.map(([type, label]) => ({
          id: `type:${type}`,
          label,
          run: () => void this.host.run('volume.add-representation', { volume: ref, type }),
        })),
      },
    ];
  }

  reprMenu(ref: Ref): ContextMenuItem[] {
    return [
      { id: 'remove', label: 'Remove', icon: 'trash-2', run: () => void this.host.run('volume.remove', { ref }) },
    ];
  }

  // --- a structure's Density and its channels ---

  densityFacts(structure: Ref): ReadonlyState<string> {
    return derive([this.#streams, this.#failed], (streams, failed) => {
      const message = failed.get(structure);
      if (message !== undefined) return `failed: ${message}`;
      const s = streams.get(structure);
      if (!s) return '';
      if (s.state === 'failed') return `failed${s.message ? `: ${s.message}` : ''}`;
      if (!s.on) return 'off';
      const what = [s.kind === 'em' ? 'EM' : s.kind === 'x-ray' ? 'X-ray' : s.kind, s.entry].filter(Boolean).join(' ');
      return s.state === 'waiting' ? `${what} · waiting` : what;
    });
  }

  densityOn(structure: Ref): ReadonlyState<boolean> {
    return derive(this.#streams, (s) => !!s.get(structure)?.on);
  }

  /**
   * The Density row's eye: on and off (`volume.set-streaming { on }`); after a failure it retries (`retry: true`).
   * A failure is the row's facts and the status line's (the viewer's run posts it).
   */
  async toggleDensity(structure: Ref): Promise<StructResult> {
    const s = this.#streams.value.get(structure);
    const failed = this.#failed.value.has(structure) || s?.state === 'failed';
    const args = s?.on && !failed ? { structure, on: false } : failed ? { structure, retry: true } : { structure };
    return this.setStreaming(args);
  }

  /** A `volume.set-streaming` run; its failure kept for the row, the state read again. */
  async setStreaming(args: { structure: Ref } & Record<string, unknown>): Promise<StructResult> {
    const r = await this.host.run('volume.set-streaming', args);
    const failed = new Map(this.#failed.value);
    if (r.ok) failed.delete(args.structure);
    else failed.set(args.structure, r.message);
    this.#failed.set(failed);
    await this.read(args.structure);
    return r;
  }

  densityMenu(structure: Ref): ContextMenuItem[] {
    const s = this.#streams.value.get(structure);
    const failed = this.#failed.value.has(structure) || s?.state === 'failed';
    if (failed)
      return [
        {
          id: 'retry',
          label: 'Retry',
          icon: 'refresh-cw',
          run: () => void this.setStreaming({ structure, retry: true }),
        },
      ];
    return [
      s?.on
        ? {
            id: 'off',
            label: 'Stop streaming',
            icon: 'eye-off',
            run: () => void this.setStreaming({ structure, on: false }),
          }
        : { id: 'on', label: 'Stream density', icon: 'cloud', run: () => void this.setStreaming({ structure }) },
    ];
  }

  /** A channel's level and color, as its Density's read says. */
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
    void this.setStreaming({ structure, channels: { [c.name]: { on: !visible } } });
  }

  dispose() {
    this.#disposed = true;
  }
}
