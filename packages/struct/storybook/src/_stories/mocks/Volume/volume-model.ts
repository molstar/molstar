/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Volume mock's model (views.md, Scene and Volume controls; features.md F-VOL-1 to 6): the volumes (a map loaded on
// its own, or a structure's streamed channels), each with its representations (one level each: an isosurface is one
// surface), the streaming request and its phase. Fake data, no engine: a map is a generated histogram, streaming a
// timer. The commands are stand-ins named as commands.md names the `volume` group; what they take is the mock's (a
// question in the notes).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Color } from '@molstar/core/util/color/color';
import type { Histogram, ValueStats, ValueUnit } from '@molstar/ui/components/histogram/histogram';
import { fromSigma } from '@molstar/ui/components/histogram/histogram';
import type { TransferPoint, TransferPreset } from '@molstar/ui/components/transfer-function/transfer-function';
import { StatusModel } from '@molstar/ui/status/status-model';
import { FakeStructPlugin } from '../../support/fake-plugin.js';
import { registerLook } from '../Scene/toolbar.js';
import {
  colorThemeParams,
  defaultColorTheme,
  defaultsOf,
  type ReprType,
  reprLabel,
  sizeThemeParams,
  typeParams,
} from './volume-params.js';

export type StreamView = 'auto' | 'selection' | 'camera' | 'off';
export type Phase = 'waiting' | 'ready' | 'failed';
export type Server = 'ok' | 'no-entry';

export interface Theme {
  readonly name: string;
  readonly params: Record<string, unknown>;
}

/** A volume: a map's identity, grid and statistics (what `volume.list` would read). */
export interface VolumeData {
  readonly id: string;
  readonly label: string;
  readonly kind: 'density' | 'difference';
  readonly grid: readonly [number, number, number];
  /** Voxel size in Å. */
  readonly voxel: number;
  readonly stats: ValueStats;
  readonly histogram: Histogram;
  readonly presets: readonly TransferPreset[];
  /** A channel of the structure's streamed density (under its Density row), not a map loaded on its own. */
  readonly streamed: boolean;
}

/** A representation of a volume: its type, its one level, its themes and the rest of its params. */
export interface Repr {
  readonly id: string;
  readonly volume: string;
  readonly type: ReprType;
  readonly visible: boolean;
  /** The iso value in map units (isosurface, slice, dot). */
  readonly value: number;
  readonly color: Theme;
  readonly size: Theme;
  /** The type's other params (without `isoValue`; direct volume's curve is `points`). */
  readonly params: Record<string, unknown>;
  /** Direct volume: the transfer function. */
  readonly points: readonly TransferPoint[];
}

export interface StreamingParams {
  view: StreamView;
  radius: number;
  detail: number;
  fofc: boolean;
  twoFofc: boolean;
}

export interface ReprSeed {
  type?: ReprType;
  sigma?: number;
  color?: number;
  alpha?: number;
}

export interface VolumeMockOptions {
  /** A structure's streamed density (two channels, arriving) instead of a map loaded on its own. */
  streamed?: boolean;
  /** What the server answers a stream request. */
  server?: Server;
  /** The loaded map's representations at the start (default: one isosurface at 2 σ). */
  reprs?: readonly ReprSeed[];
  /** Start with the values in map units. */
  absolute?: boolean;
  /** The request never answers (the "Waiting for density" place stays). */
  hold?: boolean;
  /** The picked row at the start: 'volume', 'repr:<n>' (the loaded map's nth), 'density'. */
  picked?: string;
}

export const StreamDelayMs = 1400;
/** The data colors of added surfaces (a level's marker and surface). */
const LevelColors = [0x3362b2, 0xff7f0e, 0x2ca02c, 0x9467bd];

// --- The generated map ---

function random(seed: number) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/** A density map's values (a narrow solvent peak, the molecule a long right tail) or a difference map's (symmetric tails). */
function values(kind: 'density' | 'difference', n = 60_000): Float64Array {
  const rnd = random(kind === 'density' ? 7 : 11);
  const normal = () => Math.sqrt(-2 * Math.log(1 - rnd())) * Math.cos(2 * Math.PI * rnd());
  const out = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    if (kind === 'density') out[i] = rnd() < 0.3 ? 0.1 + Math.exp(-1.2 + 0.55 * normal()) : 0.08 * normal();
    else out[i] = rnd() < 0.04 ? (rnd() < 0.5 ? -1 : 1) * (0.1 + 0.3 * Math.abs(normal())) : 0.05 * normal();
  }
  return out;
}

function statsOf(v: Float64Array, bins = 160): { stats: ValueStats; histogram: Histogram } {
  let min = Infinity;
  let max = -Infinity;
  let sum = 0;
  for (const x of v) {
    if (x < min) min = x;
    if (x > max) max = x;
    sum += x;
  }
  const mean = sum / v.length;
  let sq = 0;
  for (const x of v) sq += (x - mean) ** 2;
  const sigma = Math.sqrt(sq / v.length);
  const counts = new Uint32Array(bins);
  const width = (max - min) / bins || 1;
  for (const x of v) counts[Math.min(bins - 1, Math.floor((x - min) / width))]++;
  return { stats: { min, max, mean, sigma }, histogram: { min, max, counts } };
}

/** A peak of opacity from σ `a` to σ `b` (its top `alpha`), as the presets made from a map's statistics are. */
function peak(stats: ValueStats, a: number, b: number, alpha: number) {
  const at = (s: number) => fromSigma(s, stats);
  const mid = (a + b) / 2;
  return [
    { x: at(a), alpha: 0 },
    { x: at(a + (mid - a) / 2), alpha },
    { x: at(b - (b - mid) / 2), alpha },
    { x: at(b), alpha: 0 },
  ];
}

function volumeData(
  id: string,
  label: string,
  kind: 'density' | 'difference',
  streamed: boolean,
  grid: readonly [number, number, number],
  voxel: number,
): VolumeData {
  const { stats, histogram } = statsOf(values(kind));
  return {
    id,
    label,
    kind,
    grid,
    voxel,
    stats,
    histogram,
    streamed,
    presets: [
      { label: 'Above 1 σ', points: [...peak(stats, 0.8, 2, 0.05), ...peak(stats, 2.2, 6, 0.2)] },
      { label: 'Narrow at 2 σ', points: peak(stats, 1.6, 2.4, 0.1) },
    ],
  };
}

export const defaultStreaming = (): StreamingParams => ({
  view: 'auto',
  radius: 5,
  detail: 3,
  twoFofc: true,
  fofc: true,
});

const DensityId = 'density';

export class VolumeMock {
  readonly plugin = new FakeStructPlugin({ scene: [] });
  /** The stage's status line: a finished action is a toast (`StatusModel`; fades, logged, spoken). */
  readonly status = new StatusModel();
  readonly streamed: boolean;
  /** σ or map units: one switch for every plot and value (F-VOL-3). */
  readonly unit: State<ValueUnit>;
  readonly volumes = new State<readonly VolumeData[]>([]);
  readonly reprs = new State<readonly Repr[]>([]);
  /** Hidden volumes (and the Density row): their eye. */
  readonly hidden = new State<ReadonlySet<string>>(new Set());
  readonly phase = new State<Phase>('ready');
  readonly failure = new State<{ message: string; hint: string } | undefined>(undefined);
  readonly server: State<Server>;
  readonly streaming = new State<StreamingParams>(defaultStreaming());
  /** The tree's view state: open rows and the search. */
  readonly expanded: State<ReadonlySet<string>>;
  readonly query = new State('');
  /** The picked row, unless it is gone (EC-37: its inspector closes). */
  readonly picked: ReadonlyState<string | undefined>;
  /** The undo steps the person's edits made (one per gesture or form edit, EC-134). */
  readonly steps = new State(0);
  readonly #hold: boolean;
  #timer: ReturnType<typeof setTimeout> | undefined;
  #n = 0;
  readonly #byId = new Map<string, ReadonlyState<Repr | undefined>>();

  constructor(options: VolumeMockOptions = {}) {
    this.streamed = !!options.streamed;
    this.unit = new State<ValueUnit>(options.absolute ? 'absolute' : 'sigma');
    this.server = new State<Server>(options.server ?? 'ok');
    this.#hold = !!options.hold;
    this.#register();
    this.picked = derive([this.plugin.models.picked, this.volumes, this.reprs, this.phase], (p, vs, rs) =>
      p && (p === DensityId || p.startsWith('static:') || vs.some((v) => v.id === p) || rs.some((r) => r.id === p))
        ? p
        : undefined,
    );
    if (this.streamed) {
      this.expanded = new State<ReadonlySet<string>>(new Set(['static:1cbs', 'static:other', DensityId]));
      this.phase.set('waiting');
      this.#request();
      this.plugin.commands.run('scene.pick', { node: options.picked ?? DensityId });
    } else {
      const v = volumeData('emd', 'EMD-1832', 'density', false, [80, 100, 144], 0.96);
      this.volumes.set([v]);
      const seeds = options.reprs ?? [{}];
      this.reprs.set(seeds.map((s, i) => this.#make(v, s, i)));
      this.expanded = new State<ReadonlySet<string>>(new Set([v.id]));
      const pick = options.picked ?? 'repr:0';
      const id =
        pick === 'volume' ? v.id : pick.startsWith('repr:') ? this.reprs.value[Number(pick.slice(5))]?.id : pick;
      this.plugin.commands.run('scene.pick', { node: id });
    }
  }

  #make(v: VolumeData, s: ReprSeed, i: number): Repr {
    const type = s.type ?? 'isosurface';
    const color = s.color ?? LevelColors[i % LevelColors.length];
    const colorName = defaultColorTheme(type);
    const params = { ...defaultsOf(typeParams(type, v.stats)) };
    delete params.isoValue;
    if (s.alpha !== undefined) params.alpha = s.alpha;
    return {
      id: `${v.id}-r${++this.#n}`,
      volume: v.id,
      type,
      visible: true,
      value: fromSigma(s.sigma ?? 2, v.stats),
      color: {
        name: colorName,
        params:
          colorName === 'uniform'
            ? { ...defaultsOf(colorThemeParams.uniform), value: Color(color) }
            : defaultsOf(colorThemeParams[colorName]),
      },
      size: { name: 'uniform', params: defaultsOf(sizeThemeParams.uniform) },
      params,
      points:
        type === 'direct-volume'
          ? [
              ...peak(v.stats, 0.8, 2, 0.05).map((p) => ({ ...p, color: 0x3362b2 })),
              ...peak(v.stats, 2.2, 6, 0.2).map((p) => ({ ...p, color: 0xff7f0e })),
            ]
          : [],
    };
  }

  dispose() {
    clearTimeout(this.#timer);
  }

  /** Runs a command; a run that changes something is one undo step (EC-134: a drag is one run, at its release). */
  run(id: string, args: unknown) {
    const r = this.plugin.commands.run(id, args);
    if (r.ok && r.changed) this.steps.set(this.steps.value + 1);
    return r;
  }

  volume(id: string): VolumeData | undefined {
    return this.volumes.value.find((v) => v.id === id);
  }

  repr(id: string): ReadonlyState<Repr | undefined> {
    let s = this.#byId.get(id);
    if (!s) {
      s = derive(this.reprs, (rs) => rs.find((r) => r.id === id));
      this.#byId.set(id, s);
    }
    return s;
  }

  /** The volumes the streaming request shows (a channel switched off is not streamed: its row goes). */
  shownVolumes(vs = this.volumes.value, s = this.streaming.value): readonly VolumeData[] {
    return vs.filter((v) => (v.id === '2fofc' ? s.twoFofc : v.id === 'fofc' ? s.fofc : true));
  }

  /** A representation changed on its way (a drag: no command until its release). */
  patch(id: string, patch: Partial<Repr>) {
    this.reprs.set(this.reprs.value.map((r) => (r.id === id ? { ...r, ...patch } : r)));
  }

  /** The uniform color a level shows (its tile and marker); none when another theme colors it. */
  static levelColor(r: Repr): number | undefined {
    return r.color.name === 'uniform' ? (r.color.params.value as number) : undefined;
  }

  /** A streaming request: it arrives after a while, or the server has no entry. */
  request() {
    this.failure.set(undefined);
    this.phase.set('waiting');
    this.volumes.set([]);
    this.reprs.set([]);
    this.#request();
  }

  #request() {
    clearTimeout(this.#timer);
    if (this.#hold) return;
    this.#timer = setTimeout(() => {
      if (this.server.value === 'ok') {
        const two = volumeData('2fofc', '2Fo-Fc', 'density', true, [24, 24, 24], 0.5);
        const fofc = volumeData('fofc', 'Fo-Fc', 'difference', true, [24, 24, 24], 0.5);
        this.volumes.set([two, fofc]);
        this.reprs.set([
          this.#make(two, { sigma: 1.5, color: 0x3362b2, alpha: 0.6 }, 0),
          this.#make(fofc, { sigma: 3, color: 0x2ca02c }, 0),
          this.#make(fofc, { sigma: -3, color: 0xd62728 }, 0),
        ]);
        this.expanded.set(new Set([...this.expanded.value, two.id, fofc.id]));
        this.phase.set('ready');
        this.status.post('Density streamed around 1CBS · 2Fo-Fc, Fo-Fc', 'success');
      } else {
        const failure = {
          message: 'The server has no density for 1CBS.',
          hint: 'Try again later, or load a map from a file.',
        };
        this.failure.set(failure);
        this.phase.set('failed');
        // A failed stream is the Density row's lasting state (its facts say so); its message is posted once, here,
        // with what to do about it (visual-language.md B9: a command's failure goes to the status line).
        this.status.post(failure.message, 'error', {
          detail: failure.hint,
          actions: [
            { label: 'Retry', run: () => this.run('volume.set-streaming', { structure: '1cbs', retry: true }) },
            { label: 'Show', run: () => this.plugin.commands.run('scene.pick', { node: DensityId }) },
          ],
        });
      }
    }, StreamDelayMs);
  }

  #register() {
    const ok = { ok: true as const, changed: true };
    const notFound = (what: string) => ({ ok: false as const, class: 'not-found' as const, message: `No ${what}.` });
    const p = this.plugin;
    registerLook(p);
    p.register('structure.apply-preset', () => ({ ok: true, changed: false }));
    p.register('volume.set-isovalue', (a: { representation: string; value: number; gesture?: string }) => {
      const r = this.repr(a.representation).value;
      if (!r) return notFound(`representation '${a.representation}'`);
      if (r.value === a.value && !a.gesture) return { ok: true, changed: false };
      this.patch(r.id, { value: a.value });
      return ok;
    });
    // No `representation`: adds one of `type` to `volume` (a question in the notes).
    p.register(
      'volume.set-representation',
      (a: {
        volume?: string;
        representation?: string;
        type?: ReprType;
        params?: {
          colorTheme?: Theme;
          sizeTheme?: Theme;
          transfer?: readonly [number, number][];
          [k: string]: unknown;
        };
      }) => {
        if (!a.representation) {
          const v = this.volume(a.volume ?? '');
          if (!v) return notFound(`volume '${a.volume}'`);
          const own = this.reprs.value.filter((r) => r.volume === v.id);
          const top = Math.max(1.5, ...own.map((r) => (r.value - v.stats.mean) / (v.stats.sigma || 1)));
          const r = this.#make(v, { type: a.type, sigma: own.length ? Math.min(top + 1, 6) : 2 }, own.length);
          this.reprs.set([...this.reprs.value, r]);
          this.plugin.commands.run('scene.pick', { node: r.id });
          return ok;
        }
        const r = this.repr(a.representation).value;
        if (!r) return notFound(`representation '${a.representation}'`);
        const v = this.volume(r.volume)!;
        if (a.type && a.type !== r.type) {
          // A new type: its own params from their defaults; the level and the themes stay.
          const params = { ...defaultsOf(typeParams(a.type, v.stats)) };
          delete params.isoValue;
          const seeded = this.#make(v, { type: a.type }, 0);
          this.patch(r.id, { type: a.type, params: { ...params, alpha: r.params.alpha }, points: seeded.points });
        }
        if (a.params) {
          const { colorTheme, sizeTheme, transfer: _t, ...rest } = a.params;
          const cur = this.repr(r.id).value!;
          this.patch(r.id, {
            color: colorTheme ?? cur.color,
            size: sizeTheme ?? cur.size,
            params: { ...cur.params, ...rest },
          });
        }
        return ok;
      },
    );
    p.register('volume.set-visibility', (a: { node: string; visible: boolean }) => {
      const r = this.repr(a.node).value;
      if (r) {
        this.patch(r.id, { visible: a.visible });
        return ok;
      }
      const next = new Set(this.hidden.value);
      if (a.visible) next.delete(a.node);
      else next.add(a.node);
      this.hidden.set(next);
      return ok;
    });
    p.register('volume.remove', (a: { node: string }) => {
      const r = this.repr(a.node).value;
      if (r) {
        this.reprs.set(this.reprs.value.filter((x) => x.id !== r.id));
        this.status.post(`Removed ${reprLabel(r.type)} of ${this.volume(r.volume)?.label ?? ''}`);
        return ok;
      }
      const v = this.volume(a.node);
      if (!v) return notFound(`volume '${a.node}'`);
      this.volumes.set(this.volumes.value.filter((x) => x.id !== v.id));
      this.reprs.set(this.reprs.value.filter((x) => x.volume !== v.id));
      this.status.post(`Removed ${v.label}`);
      return ok;
    });
    p.register(
      'volume.set-streaming',
      (a: { structure: string; params?: Partial<StreamingParams>; retry?: boolean }) => {
        if (a.params) this.streaming.set({ ...this.streaming.value, ...a.params });
        if (a.retry) this.request();
        return ok;
      },
    );
  }
}

/** A color list's color at `t` (0 to 1): its entries with offsets, or spread evenly, interpolated (the Volume Value theme's list). */
export function sampleList(colors: readonly (number | [number, number])[], t: number): number {
  const stops = colors.map((c, i): [number, number] =>
    Array.isArray(c) ? [c[0], c[1]] : [c, colors.length > 1 ? i / (colors.length - 1) : 0],
  );
  if (!stops.length) return 0x808080;
  if (t <= stops[0][1]) return stops[0][0];
  for (let i = 1; i < stops.length; i++) {
    const [ca, ta] = stops[i - 1];
    const [cb, tb] = stops[i];
    if (t <= tb) return Color.interpolate(ca as Color, cb as Color, tb > ta ? (t - ta) / (tb - ta) : 1);
  }
  return stops[stops.length - 1][0];
}
