/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Particles mock's model (views.md, Particles; features.md F-PART-1 to 13; scene-model.md, Particle lists): the
// lists (one per file), each with its targets, its representations, its unit cell, its frames and, for a pack read by
// range, its tiles. Fake data, no engine: a list is a count and a seed, a target's load a timer, tiles a counter. The
// commands are stand-ins named and shaped as commands.md's `particles.*`.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { DefaultSpeeds, type TimelineModel } from '@molstar/ui/components/playback/timeline-model';
import { StatusModel } from '@molstar/ui/status/status-model';
import { type CommandResult, FakeStructPlugin } from '../../support/fake-plugin.js';
import { registerLook } from '../../support/scene-mock/toolbar.js';
import {
  type ColorThemeName,
  colorThemeParams,
  defaultsOf,
  type FormatId,
  formatLabels,
  type ReprType,
  reprLabel,
  sizeThemeParams,
  typeParams,
} from './particles-params.js';

export interface Theme {
  readonly name: string;
  readonly params: Record<string, unknown>;
}

/** A target: what stands for the particles of one target id (`ParticleTargetInfo`). */
export interface TargetData {
  readonly id: number;
  readonly name: string;
  readonly source: { kind: 'format' | 'file' | 'pdb' | 'url'; label: string };
  readonly state: 'none' | 'loading' | 'ok' | 'failed';
  readonly why?: string;
}

export interface Attribute {
  readonly column: string;
  readonly label: string;
  readonly min: number;
  readonly max: number;
}

/** A particle list: its facts (`models.particles`), its source form's values, its frames and tiles. */
export interface ListData {
  readonly id: string;
  readonly label: string;
  readonly format: FormatId;
  /** Particles per tomogram (STAR), or the list's whole count. */
  readonly perTomogram?: Readonly<Record<string, number>>;
  readonly count: number;
  readonly orientations: boolean;
  readonly fibers: number;
  readonly entities: number;
  readonly compartments: number;
  readonly attributes: readonly Attribute[];
  /** Å. */
  readonly cell?: readonly [number, number, number];
  /** Particles per frame (a list with frames). */
  readonly frames?: readonly number[];
  /** A pack read tile by tile: its particles and tiles. */
  readonly tiled?: { total: number; tiles: number };
  readonly source: Record<string, unknown>;
  readonly state: 'reading' | 'ok';
  readonly seed: number;
}

export interface Repr {
  readonly id: string;
  readonly list: string;
  readonly type: ReprType;
  readonly visible: boolean;
  readonly color: Theme;
  readonly size: Theme;
  /** 0 to 1 (the quick section's Opacity). */
  readonly alpha: number;
  readonly params: Record<string, unknown>;
}

export interface CellLook {
  readonly visible: boolean;
  readonly color: number;
  readonly opacity: number;
}

export interface TileState {
  inView: number;
  loaded: number;
  drawn: number;
}

export type Story = 'one-list' | 'representations' | 'frames' | 'huge' | 'failed';

export const TargetDelayMs = 1200;
export const ReadDelayMs = 900;

/** A count as people read it: "12,480", "1.2 M". */
export const big = (n: number) => (n >= 1e6 ? `${(n / 1e6).toFixed(1).replace(/\.0$/, '')} M` : n.toLocaleString('en'));
const plural = (n: number, word: string) => `${big(n)} ${word}${n === 1 ? '' : 's'}`;

/** One list's frames: the counted model a `TimelineRow` reads; its changes are the commands' (F-PART-4). */
export class Frames implements TimelineModel {
  readonly periodic = true;
  readonly #index = new State(0);
  readonly #playing = new State(false);
  readonly count: ReadonlyState<number>;
  readonly mode = new State<'loop' | 'palindrome' | 'once'>('loop');
  readonly seconds = new State(5);
  readonly speeds = DefaultSpeeds;
  readonly #speed = new State(1);
  readonly label: ReadonlyState<string>;
  #timer: ReturnType<typeof setInterval> | undefined;
  #direction = 1;

  constructor(
    readonly list: string,
    count: number,
    private readonly run: (id: string, args: unknown) => CommandResult,
  ) {
    this.count = new State(count);
    this.label = derive([this.#index, this.count], (i, n) => `Frame ${i + 1} of ${n}`);
  }

  get index(): ReadonlyState<number> {
    return this.#index.asReadonly;
  }
  get playing(): ReadonlyState<boolean> {
    return this.#playing.asReadonly;
  }
  get speed(): ReadonlyState<number> {
    return this.#speed.asReadonly;
  }
  setSpeed(speed: number) {
    if (!(speed > 0) || speed === this.#speed.value) return;
    this.#speed.set(speed);
    this.restart();
  }

  // What the person does: commands.
  seek(at: number) {
    this.run('particles.set-frame', { ref: this.list, frame: Math.round(at) });
  }
  togglePlay() {
    this.run(this.#playing.value ? 'particles.stop' : 'particles.play', { ref: this.list });
  }

  // What the commands do.
  setFrame(frame: number) {
    this.#index.set(Math.min(Math.max(0, frame), this.count.value - 1));
  }
  play() {
    if (this.#playing.value) return;
    this.#playing.set(true);
    this.#start();
  }
  stop() {
    this.#playing.set(false);
    if (this.#timer !== undefined) clearInterval(this.#timer);
    this.#timer = undefined;
  }
  restart() {
    if (this.#playing.value) this.#start();
  }
  dispose() {
    this.stop();
  }

  #start() {
    if (this.#timer !== undefined) clearInterval(this.#timer);
    const n = this.count.value;
    const ms = (this.seconds.value * 1000) / (n * this.#speed.value);
    this.#timer = setInterval(() => this.#tick(), Math.max(40, ms));
  }

  #tick() {
    const n = this.count.value;
    const i = this.#index.value;
    if (this.mode.value === 'palindrome') {
      if (i + this.#direction >= n || i + this.#direction < 0) this.#direction = -this.#direction;
      this.#index.set(i + this.#direction);
    } else if (i + 1 < n) this.#index.set(i + 1);
    else if (this.mode.value === 'loop') this.#index.set(0);
    else this.stop();
  }
}

// --- The stories' lists ---

const tomograms = { TS_01: 4212, TS_02: 4390, TS_03: 3878 };

function starList(id: string, label: string): ListData {
  return {
    id,
    label,
    format: 'star',
    perTomogram: tomograms,
    count: tomograms.TS_01,
    orientations: true,
    fibers: 0,
    entities: 0,
    compartments: 0,
    attributes: [
      { column: 'rlnClassNumber', label: 'class', min: 1, max: 4 },
      { column: 'rlnMaxValueProbDistribution', label: 'score', min: 0.12, max: 0.98 },
    ],
    cell: [928, 928, 464],
    source: { tomograms: ['TS_01'], pixelSize: 0, particleRadius: 0 },
    state: 'ok',
    seed: 3,
  };
}

const assembly: ListData = {
  id: 'mpn',
  label: 'Mycoplasma cell (CellPack)',
  format: 'mmcif',
  count: 86_412,
  orientations: true,
  fibers: 12,
  entities: 41,
  compartments: 3,
  attributes: [],
  source: { assemblyId: '1', variant: 'auto', resolveTargets: true },
  state: 'ok',
  seed: 5,
};

/** Actin filaments growing: more particles every frame (EC-376). */
const frameCounts = Array.from({ length: 40 }, (_, i) => 1200 + i * 31);

const simularium: ListData = {
  id: 'actin',
  label: 'actin_polymerization.simularium',
  format: 'simularium',
  count: frameCounts[0],
  orientations: false,
  fibers: 18,
  entities: 3,
  compartments: 0,
  attributes: [],
  cell: [600, 600, 600],
  frames: frameCounts,
  source: { types: [], scale: 0, loadGeometries: true },
  state: 'ok',
  seed: 9,
};

const pack: ListData = {
  id: 'pack',
  label: 'mycoplasma.mspk',
  format: 'mspk',
  count: 48_200_000,
  orientations: true,
  fibers: 0,
  entities: 112,
  compartments: 4,
  attributes: [],
  tiled: { total: 48_200_000, tiles: 512 },
  source: { label: '' },
  state: 'reading',
  seed: 13,
};

const packTargets = Array.from({ length: 112 }, (_, i) => i);
const packNames = ['ribosome', 'RNA polymerase', 'GroEL', 'ATP synthase', 'pyruvate dehydrogenase', 'enolase'];

export interface ParticlesMockOptions {
  story: Story;
}

export class ParticlesMock {
  readonly plugin = new FakeStructPlugin({ scene: [] });
  readonly status = new StatusModel();
  readonly lists = new State<readonly ListData[]>([]);
  readonly reprs = new State<readonly Repr[]>([]);
  readonly targets = new State<Readonly<Record<string, readonly TargetData[]>>>({});
  readonly cells = new State<Readonly<Record<string, CellLook>>>({});
  /** Hidden lists: their eye. */
  readonly hidden = new State<ReadonlySet<string>>(new Set());
  readonly frames = new Map<string, Frames>();
  readonly tiles = new State<TileState>({ inView: 0, loaded: 0, drawn: 0 });
  readonly tileSettings = new State<Record<string, unknown>>({
    follow: true,
    budget: 1_000_000,
    maxParticles: 0,
    occlusion: true,
  });
  /** What the fake PDB answers for an id (the failed target's story switches it). */
  readonly pdbHas = new State<ReadonlySet<string>>(new Set(['4V4Q', '6YYT', '1CRN']));
  /** The camera's place over the fake tiles (a press of "Move the camera" moves it). */
  readonly camera = new State(0);
  readonly expanded: State<ReadonlySet<string>>;
  readonly query = new State('');
  readonly picked: ReadonlyState<string | undefined>;
  readonly steps = new State(0);
  readonly story: Story;
  #timers: ReturnType<typeof setTimeout>[] = [];
  #n = 0;
  readonly #byId = new Map<string, ReadonlyState<Repr | undefined>>();

  constructor(options: ParticlesMockOptions) {
    this.story = options.story;
    this.#register();
    this.picked = derive([this.plugin.models.picked, this.lists, this.reprs], (p, ls, rs) =>
      p && (ls.some((l) => l.id === p || `cell:${l.id}` === p) || rs.some((r) => r.id === p)) ? p : undefined,
    );
    const run = (id: string, a: unknown) => this.run(id, a);
    switch (options.story) {
      case 'one-list':
      case 'failed': {
        const l = starList('picks', 'run_data.star');
        this.lists.set([l]);
        this.reprs.set([this.#make(l, 'spacefill', { visible: false }), this.#make(l, 'target')]);
        this.cells.set({ [l.id]: { visible: true, color: 0x808080, opacity: 100 } });
        this.targets.set({
          [l.id]: [{ id: 0, name: 'Target 1', source: { kind: 'format', label: 'none set' }, state: 'none' }],
        });
        this.expanded = new State<ReadonlySet<string>>(new Set([l.id]));
        // The list was loaded with its target named (Home's Open files, or `particles.set-targets` after the load).
        this.run('particles.set-targets', {
          ref: l.id,
          targets: [{ target: 0, source: { pdb: options.story === 'failed' ? '9ZZZ' : '4V4Q' } }],
        });
        if (options.story === 'failed') this.pdbHas.set(new Set(['4V4Q']));
        this.plugin.commands.run('scene.pick', { node: l.id });
        break;
      }
      case 'representations': {
        const l = assembly;
        this.lists.set([l]);
        this.reprs.set([
          this.#make(l, 'spacefill', { color: 'particle-entity' }),
          this.#make(l, 'orientation', { color: 'uniform', alpha: 1 }),
          this.#make(l, 'fibers', { color: 'particle-compartment' }),
        ]);
        this.targets.set({
          [l.id]: Array.from({ length: 41 }, (_, i) => ({
            id: i,
            name: `${packNames[i % packNames.length]}${i >= packNames.length ? ` ${Math.floor(i / packNames.length) + 1}` : ''}`,
            source: {
              kind: 'format' as const,
              label: `chain ${String.fromCharCode(65 + (i % 26))}${i >= 26 ? 2 : ''}`,
            },
            state: 'ok' as const,
          })),
        });
        this.expanded = new State<ReadonlySet<string>>(new Set([l.id]));
        this.plugin.commands.run('scene.pick', { node: this.reprs.value[1].id });
        break;
      }
      case 'frames': {
        const l = simularium;
        this.lists.set([l]);
        this.reprs.set([this.#make(l, 'target', { color: 'particle-entity' }), this.#make(l, 'fibers')]);
        this.cells.set({ [l.id]: { visible: true, color: 0x808080, opacity: 100 } });
        this.targets.set({
          [l.id]: ['actin', 'Arp2/3', 'capping protein'].map((name, i) => ({
            id: i,
            name,
            source: { kind: 'format' as const, label: 'the file’s geometry' },
            state: 'ok' as const,
          })),
        });
        this.frames.set(l.id, new Frames(l.id, frameCounts.length, run));
        this.expanded = new State<ReadonlySet<string>>(new Set([l.id]));
        this.plugin.commands.run('scene.pick', { node: l.id });
        break;
      }
      case 'huge': {
        const l = pack;
        this.lists.set([l]);
        this.reprs.set([this.#make(l, 'target', { color: 'particle-hierarchy' })]);
        this.targets.set({
          [l.id]: packTargets.map((i) => ({
            id: i,
            name: `${packNames[i % packNames.length]}${i >= packNames.length ? ` ${Math.floor(i / packNames.length) + 1}` : ''}`,
            source: { kind: 'format' as const, label: 'the pack’s' },
            state: 'ok' as const,
          })),
        });
        this.expanded = new State<ReadonlySet<string>>(new Set([l.id]));
        this.plugin.commands.run('scene.pick', { node: l.id });
        this.#later(ReadDelayMs, () => {
          this.lists.set(this.lists.value.map((x) => (x.id === l.id ? { ...x, state: 'ok' } : x)));
          this.#streamTiles();
        });
        break;
      }
    }
  }

  dispose() {
    for (const t of this.#timers) clearTimeout(t);
    for (const f of this.frames.values()) f.dispose();
  }

  #later(ms: number, fn: () => void) {
    this.#timers.push(setTimeout(fn, ms));
  }

  /** Runs a command; a run that changes something is one undo step. */
  run(id: string, args: unknown) {
    const r = this.plugin.commands.run(id, args);
    if (r.ok && r.changed) this.steps.set(this.steps.value + 1);
    return r;
  }

  list(id: string): ListData | undefined {
    return this.lists.value.find((l) => l.id === id);
  }

  repr(id: string): ReadonlyState<Repr | undefined> {
    let s = this.#byId.get(id);
    if (!s) {
      s = derive(this.reprs, (rs) => rs.find((r) => r.id === id));
      this.#byId.set(id, s);
    }
    return s;
  }

  /** The particles of the shown frame (EC-376: a frame holds its own count). */
  countOf(l: ListData, frame = this.frames.get(l.id)?.index.value ?? 0): number {
    return l.frames ? l.frames[Math.min(frame, l.frames.length - 1)] : l.count;
  }

  /** The row's facts: count and targets; a tiled list what is drawn of how many (F-PART-1, F-PART-10). */
  listFacts(l: ListData): string {
    if (l.state === 'reading') return 'Reading…';
    if (l.tiled) return `${big(this.tiles.value.drawn)} drawn of ${big(l.tiled.total)}`;
    const n = (this.targets.value[l.id] ?? []).length;
    return `${plural(this.countOf(l), 'particle')} · ${plural(n, 'target')}`;
  }

  /** Why a type is not offered for a list (EC-375); undefined: offered. */
  unavailable(l: ListData, type: ReprType): string | undefined {
    if (type === 'orientation' && l.tiled) return 'A list read by tiles has no orientation axes.';
    if (type === 'orientation' && !l.orientations) return 'No orientations in this list.';
    if (type === 'fibers' && !l.fibers) return 'No fibers in this list.';
    return undefined;
  }

  patch(id: string, patch: Partial<Repr>) {
    this.reprs.set(this.reprs.value.map((r) => (r.id === id ? { ...r, ...patch } : r)));
  }

  #make(l: ListData, type: ReprType, o: { color?: ColorThemeName; visible?: boolean; alpha?: number } = {}): Repr {
    const color =
      o.color ??
      (type === 'target' ? 'particle-entity' : l.entities && l.compartments ? 'particle-hierarchy' : 'particle-index');
    return {
      id: `${l.id}-r${++this.#n}`,
      list: l.id,
      type,
      visible: o.visible ?? true,
      color: { name: color, params: defaultsOf(colorThemeParams(color, l.attributes)) },
      size: {
        name: type === 'target' ? 'uniform' : 'particle-size',
        params: defaultsOf(sizeThemeParams[type === 'target' ? 'uniform' : 'particle-size']),
      },
      alpha: o.alpha ?? 1,
      params: defaultsOf(typeParams(type)),
    };
  }

  #setTarget(list: string, id: number, patch: Partial<TargetData>) {
    const all = this.targets.value;
    this.targets.set({ ...all, [list]: (all[list] ?? []).map((t) => (t.id === id ? { ...t, ...patch } : t)) });
  }

  /** A target read from an entry: it loads after a while, or the entry is not there (EC-373). */
  #loadTarget(list: string, id: number, source: { kind: 'pdb' | 'url' | 'file'; label: string }, key: string) {
    this.#setTarget(list, id, { source, state: 'loading', why: undefined });
    this.#later(TargetDelayMs, () => {
      const l = this.list(list);
      if (!l) return; // removed meanwhile: the read is cancelled and posts nothing (EC-381)
      const found = source.kind !== 'pdb' || this.pdbHas.value.has(key);
      if (found) {
        this.#setTarget(list, id, { state: 'ok' });
        this.status.post(`${source.label} stands for the particles of ${l.label}`, 'success');
        return;
      }
      const why = `No entry ${key} in the PDB.`;
      const name = (this.targets.value[list] ?? []).find((t) => t.id === id)?.name ?? 'A target';
      this.#setTarget(list, id, { state: 'failed', why });
      this.status.post(`${name} of ${l.label} did not load: ${why}`, 'error', {
        detail: 'Its particles are drawn as spheres. Check the id, or give a file or a URL.',
        actions: [
          {
            label: 'Retry',
            run: () =>
              this.run('particles.set-targets', { ref: list, targets: [{ target: id, source: { pdb: key } }] }),
          },
          { label: 'Show', run: () => this.plugin.commands.run('scene.pick', { node: list }) },
        ],
      });
    });
  }

  /** Tiles in view load a few at a time; coarse first, finer as they come (EC-374). */
  #streamTiles() {
    const inView = 37 + (this.camera.value % 3) * 9;
    this.tiles.set({ inView, loaded: 0, drawn: 0 });
    const step = () => {
      const t = this.tiles.value;
      if (t.loaded >= t.inView || !this.list('pack')) return;
      const loaded = Math.min(t.inView, t.loaded + 4);
      const cap = (this.tileSettings.value.maxParticles as number) || Number.POSITIVE_INFINITY;
      const drawn = Math.min(cap, Math.round(loaded * 32_400));
      this.tiles.set({ inView: t.inView, loaded, drawn });
      this.#later(160, step);
    };
    this.#later(160, step);
  }

  /** The mock control: the camera moves, other tiles come into view. */
  moveCamera() {
    this.camera.set(this.camera.value + 1);
    if (this.tileSettings.value.follow) this.#streamTiles();
  }

  #register() {
    const ok = { ok: true as const, changed: true };
    const same = { ok: true as const, changed: false };
    const notFound = (what: string) => ({ ok: false as const, class: 'not-found' as const, message: `No ${what}.` });
    const p = this.plugin;
    registerLook(p);
    p.register('structure.apply-preset', () => same);
    p.register('particles.add-representation', (a: { list: string; type: ReprType }) => {
      const l = this.list(a.list);
      if (!l) return notFound(`particle list '${a.list}'`);
      const why = this.unavailable(l, a.type);
      if (why) return { ok: false, class: 'invalid', message: why };
      const r = this.#make(l, a.type);
      this.reprs.set([...this.reprs.value, r]);
      this.expanded.set(new Set([...this.expanded.value, l.id]));
      p.commands.run('scene.pick', { node: r.id });
      return { ...ok, value: { ref: r.id } };
    });
    p.register(
      'particles.set-representation',
      (a: {
        ref: string;
        type?: ReprType;
        params?: { colorTheme?: Theme; sizeTheme?: Theme; alpha?: number } & Record<string, unknown>;
      }) => {
        const r = this.repr(a.ref).value;
        if (!r) return notFound(`particle representation '${a.ref}'`);
        const l = this.list(r.list)!;
        if (a.type && a.type !== r.type) {
          const why = this.unavailable(l, a.type);
          if (why) return { ok: false, class: 'invalid', message: why };
          // A type change keeps what carries over: the themes, the opacity; its own params from their defaults.
          this.patch(r.id, { type: a.type, params: defaultsOf(typeParams(a.type)) });
        }
        if (a.params) {
          const { colorTheme, sizeTheme, alpha, ...rest } = a.params;
          const cur = this.repr(r.id).value!;
          this.patch(r.id, {
            color: colorTheme ?? cur.color,
            size: sizeTheme ?? cur.size,
            alpha: alpha ?? cur.alpha,
            params: { ...cur.params, ...rest },
          });
        }
        return ok;
      },
    );
    p.register(
      'particles.set-targets',
      (a: {
        ref: string;
        targets: readonly { target: number | string; source: { pdb?: string; url?: string; file?: string } | null }[];
      }) => {
        const l = this.list(a.ref);
        if (!l) return notFound(`particle list '${a.ref}'`);
        if (l.tiled) {
          return {
            ok: false,
            class: 'blocked',
            message: `${l.label} is read tile by tile: its targets are the pack’s.`,
          };
        }
        for (const t of a.targets) {
          const id =
            typeof t.target === 'number'
              ? t.target
              : (this.targets.value[l.id] ?? []).find((x) => x.name === t.target)?.id;
          if (id === undefined) return notFound(`target '${t.target}' in ${l.label}`);
          const s = t.source;
          if (!s)
            this.#setTarget(l.id, id, { source: { kind: 'format', label: 'none set' }, state: 'none', why: undefined });
          else if (s.pdb)
            this.#loadTarget(l.id, id, { kind: 'pdb', label: `${s.pdb.toUpperCase()} · PDB` }, s.pdb.toUpperCase());
          else if (s.url) this.#loadTarget(l.id, id, { kind: 'url', label: s.url.replace(/^https?:\/\//, '') }, s.url);
          else if (s.file) this.#loadTarget(l.id, id, { kind: 'file', label: s.file }, s.file);
        }
        // A list with a target set gets a Target representation when it has none.
        if (!this.reprs.value.some((r) => r.list === l.id && r.type === 'target')) {
          this.reprs.set([...this.reprs.value, this.#make(l, 'target')]);
        }
        return ok;
      },
    );
    p.register('particles.set-source', (a: { ref: string; params: Record<string, unknown> }) => {
      const l = this.list(a.ref);
      if (!l) return notFound(`particle list '${a.ref}'`);
      const source = { ...l.source, ...a.params };
      let count = l.count;
      if (l.perTomogram) {
        const picked = (source.tomograms as string[] | undefined) ?? [];
        const ids = picked.length ? picked : Object.keys(l.perTomogram);
        count = ids.reduce((n, t) => n + (l.perTomogram?.[t] ?? 0), 0);
      }
      // Read again: the node, its representations and its eye stay (scene-model.md, Particle lists).
      this.lists.set(this.lists.value.map((x) => (x.id === l.id ? { ...x, source, count } : x)));
      return ok;
    });
    p.register('particles.set-frame', (a: { ref: string; frame: number }) => {
      const f = this.frames.get(a.ref);
      if (!f) return { ok: false, class: 'invalid', message: 'This list has no frames.' };
      if (f.index.value === a.frame) return same;
      f.setFrame(a.frame);
      return same;
    });
    p.register('particles.play', (a: { ref: string }) => {
      const f = this.frames.get(a.ref);
      if (!f) return { ok: false, class: 'invalid', message: 'This list has no frames.' };
      for (const [id, other] of this.frames) if (id !== a.ref) other.stop();
      f.play();
      return same;
    });
    p.register('particles.stop', (a: { ref: string }) => {
      this.frames.get(a.ref)?.stop();
      return same;
    });
    p.register(
      'particles.set-options',
      (a: { ref: string; mode?: 'loop' | 'palindrome' | 'once'; secondsPerPass?: number }) => {
        const f = this.frames.get(a.ref);
        if (!f) return { ok: false, class: 'invalid', message: 'This list has no frames.' };
        if (a.mode) f.mode.set(a.mode);
        if (a.secondsPerPass) f.seconds.set(a.secondsPerPass);
        f.restart();
        return same;
      },
    );
    p.register('particles.set-unit-cell', (a: { ref: string; visible?: boolean; color?: number; opacity?: number }) => {
      const cur = this.cells.value[a.ref];
      if (!cur) return notFound(`unit cell of '${a.ref}'`);
      const next = {
        visible: a.visible ?? cur.visible,
        color: a.color ?? cur.color,
        opacity: a.opacity ?? cur.opacity,
      };
      this.cells.set({ ...this.cells.value, [a.ref]: next });
      return ok;
    });
    p.register('particles.set-tiles', (a: { ref: string } & Record<string, unknown>) => {
      const { ref: _ref, ...rest } = a;
      this.tileSettings.set({ ...this.tileSettings.value, ...rest });
      if ('maxParticles' in rest) this.#streamTiles();
      return ok;
    });
    p.register('particles.focus', (a: { ref: string; particle?: number }) => {
      const l = this.list(a.ref);
      if (!l) return notFound(`particle list '${a.ref}'`);
      this.status.post(a.particle === undefined ? `Focused on ${l.label}` : `Focused on particle ${a.particle + 1}`);
      return same;
    });
    p.register('particles.set-visibility', (a: { ref: string; visible: boolean }) => {
      const r = this.repr(a.ref).value;
      if (r) {
        this.patch(r.id, { visible: a.visible });
        return ok;
      }
      if (a.ref.startsWith('cell:'))
        return p.commands.run('particles.set-unit-cell', { ref: a.ref.slice(5), visible: a.visible });
      const next = new Set(this.hidden.value);
      if (a.visible) next.delete(a.ref);
      else next.add(a.ref);
      this.hidden.set(next);
      return ok;
    });
    p.register('particles.remove', (a: { ref: string }) => {
      const r = this.repr(a.ref).value;
      if (r) {
        this.reprs.set(this.reprs.value.filter((x) => x.id !== r.id));
        this.status.post(`Removed ${reprLabel(r.type)} of ${this.list(r.list)?.label ?? ''}`);
        return ok;
      }
      const l = this.list(a.ref);
      if (!l) return notFound(`particle list '${a.ref}'`);
      this.frames.get(l.id)?.dispose();
      this.lists.set(this.lists.value.filter((x) => x.id !== l.id));
      this.reprs.set(this.reprs.value.filter((x) => x.list !== l.id));
      this.status.post(`Removed ${l.label}`);
      return ok;
    });
    p.register('particles.list', () => ({
      ok: true,
      changed: false,
      value: this.lists.value.map((l) => ({
        ref: l.id,
        label: l.label,
        count: this.countOf(l),
        frames: l.frames?.length ?? 0,
      })),
    }));
  }
}

export const formatLabel = (f: FormatId) => formatLabels[f];
