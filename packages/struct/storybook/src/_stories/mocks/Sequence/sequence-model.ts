/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Sequence mock's state and stand-in commands: the band's style, which structure it follows, the chain it shows,
// its tracks, a selection with its residues, the frames of a trajectory. Every person action runs a command through the
// fake plugin; the commands this mock registers are named as commands.md names them (`sequence.*`, `trajectory.*`) or
// are a gap said in the stories. Nothing here is DOM.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { DefaultSpeeds, type TimelineModel } from '@molstar/ui/components/playback/timeline-model';
import { StatusModel } from '@molstar/ui/status/status-model';
import {
  type CommandResult,
  FakeStructPlugin,
  type SelectionSummary,
  emptySelection,
} from '../../support/fake-plugin.js';
import {
  bigChain,
  bigChainName,
  type ChainData,
  keyOf,
  type Spot,
  type StructureData,
  spotOf,
  targetOf,
} from './sequence-data.js';
import { sceneOf } from './sequence-scene.js';

export type Style = 'none' | 'text' | 'tracks';
/** The Chains strip (F-SEQ-3): its words; a hand-picked set of chains has no word (undefined). */
export type ChainsMode = 'all' | 'polymers' | 'none';
export type Letters = 'plain' | 'residue' | 'secondary';
export type TrackKind = 'ruler' | 'letters' | 'ss' | 'bars' | 'marks';

export interface Track {
  id: string;
  label: string;
  kind: TrackKind;
  /** An extension's track (its name is the extension's, "ext:"). */
  ext: boolean;
  shown: boolean;
  /** Taken out by the person (not merely never added): what "N hidden" counts and Show all brings back. */
  hidden: boolean;
}

export const allTracks = (shown: readonly string[], hidden: readonly string[] = []): Track[] =>
  (
    [
      ['ruler', 'Ruler', 'ruler', false],
      ['letters', 'Residues', 'letters', false],
      ['secondary-structure', 'Secondary structure', 'ss', false],
      ['ext:conservation', 'Conservation', 'bars', true],
      ['ext:plddt-confidence', 'Confidence', 'bars', true],
      ['ext:ligand-contacts', 'Ligand contacts', 'marks', true],
    ] as const
  ).map(([id, label, kind, ext]) => ({ id, label, kind, ext, shown: shown.includes(id), hidden: hidden.includes(id) }));

export const defaultShown = ['ruler', 'letters', 'secondary-structure'];

/** A trajectory's modes (F-TRAJ-2) and periodic box (F-TRAJ-4). */
export type PlayMode = 'loop' | 'palindrome' | 'once';
export type PeriodicBox = 'file' | 'whole' | 'box' | 'jumps';

/** One structure's frames: DOM-free, the counted model a `TimelineRow` reads; its changes are the commands'. */
export class Trajectory implements TimelineModel {
  readonly periodic = true;
  readonly #index = new State(0);
  readonly #playing = new State(false);
  readonly #count: State<number>;
  readonly mode = new State<PlayMode>('loop');
  /** A pass takes this long at speed 1 (the fake's own; the speed choice scales it). */
  readonly secondsAtOne = 5;
  readonly speeds = DefaultSpeeds;
  readonly #speed = new State(1);
  readonly box = new State<PeriodicBox>('file');
  #timer: ReturnType<typeof setInterval> | undefined;
  #direction = 1;

  constructor(
    readonly structure: string,
    count: number,
    readonly word: 'Model' | 'Frame',
    private readonly run: (id: string, args: unknown) => CommandResult,
  ) {
    this.#count = new State(count);
    this.label = derive([this.#index, this.#count], (i, n) => `${word} ${i + 1} of ${n}`);
  }

  get index(): ReadonlyState<number> {
    return this.#index.asReadonly;
  }
  get count(): ReadonlyState<number> {
    return this.#count.asReadonly;
  }
  get speed(): ReadonlyState<number> {
    return this.#speed.asReadonly;
  }
  setSpeed(speed: number) {
    if (!(speed > 0) || speed === this.#speed.value) return;
    this.#speed.set(speed);
    this.restartTimer();
  }
  get playing(): ReadonlyState<boolean> {
    return this.#playing.asReadonly;
  }

  /** What the row says in people's words: "Model 3 of 10". */
  readonly label: ReadonlyState<string>;

  // What the person does: commands (the view's only way in).
  seek(at: number) {
    this.run('trajectory.set-frame', { structure: this.structure, frame: Math.round(at) });
  }
  togglePlay() {
    this.run(this.#playing.value ? 'trajectory.stop' : 'trajectory.play', { structure: this.structure });
  }

  // What the commands do.
  setFrame(frame: number) {
    this.#index.set(Math.min(Math.max(0, frame), this.#count.value - 1));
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
  restartTimer() {
    if (this.#playing.value) this.#start();
  }
  dispose() {
    this.stop();
  }

  #start() {
    if (this.#timer !== undefined) clearInterval(this.#timer);
    const n = this.#count.value;
    this.#timer = setInterval(() => this.#tick(), Math.max(40, (this.secondsAtOne * 1000) / (n * this.#speed.value)));
  }

  #tick() {
    const n = this.#count.value;
    const i = this.#index.value;
    const mode = this.mode.value;
    if (mode === 'palindrome') {
      if (i + this.#direction >= n || i + this.#direction < 0) this.#direction = -this.#direction;
      this.#index.set(i + this.#direction);
    } else if (i + 1 < n) this.#index.set(i + 1);
    else if (mode === 'loop') this.#index.set(0);
    else this.stop();
  }
}

export interface SequenceMockOptions {
  structures: readonly StructureData[];
  /** The band's style at the start (default tracks). */
  style?: Style;
  /** Which tracks are on at the start (default ruler, letters, secondary structure). */
  tracks?: readonly string[];
  /** Tracks the person took out (not on, and counted as hidden). */
  hiddenTracks?: readonly string[];
  /** The structure the band follows at the start (default the first). */
  followed?: string;
  /** A chain opened at the start (the big structure; else the first chain of the followed structure). */
  chain?: string;
  /** Show the Sequence node's inspector at the start. */
  pickSequence?: boolean;
  /** Models as separate structures at the start (an NMR ensemble, EC-349). */
  allModels?: boolean;
}

/** The sizes the gates read (config.sequence.maxChains: formats.md). */
export const maxChains = 500;

/** One chain block of the band: a chain (copies of one entity under one block unless every copy is apart). */
export interface BandChain {
  structure: string;
  chain: ChainData;
  /** Its short name at the block's start: "A", "A, C" (the copies it stands for), past the gate the chain's name. */
  label: string;
}

/** What the Chains checklist ticks: a chain ("A"), or past the gate an entity ("e0"). */
export const chainKey = (structure: string, key: string) => `${structure}|${key}`;

export class SequenceMock {
  readonly plugin: FakeStructPlugin;
  readonly status = new StatusModel();
  readonly structures: readonly StructureData[];
  readonly style: State<Style>;
  readonly followed: State<string>;
  readonly auto = new State(false);
  /** The command menu's open group (the story shows it modal, centred). */
  readonly menu = new State<string | undefined>(undefined);
  readonly chainsMode = new State<ChainsMode | undefined>('all');
  /** "Every copy apart": a block per copy, not one per entity (F-SEQ-3). */
  readonly apart = new State(false);
  /** The checklist's unticked chains (past the gate, entities): `chainKey`. */
  readonly chainsOff = new State<ReadonlySet<string>>(new Set());
  /** The style the eye brings back after hiding (the last shown one). */
  #lastStyle: Exclude<Style, 'none'> = 'tracks';
  readonly letters = new State<Letters>('plain');
  readonly legend = new State(false);
  /** The look defaults the Scene toolbar's gear edits (F-LOOK-1; `look.set`). */
  readonly look = new State<Record<string, unknown>>({});
  readonly tracks: State<readonly Track[]>;
  /** Past the gate: the chain of an entity the band shows (opened from the canvas), by structure. */
  readonly chain: State<Readonly<Record<string, string>>>;
  /** The picked row of the Scene panel: a structure ("s1"), or its Sequence node ("seq:s1"). */
  readonly picked = new State<string | undefined>(undefined);
  /** Models of an ensemble as one structure each (EC-349), by structure. */
  readonly allModels: State<ReadonlySet<string>>;
  /** The residues (or whole chains) selected: `models.selection` holds no target (gap). */
  readonly selected = new State<readonly Spot[]>([]);
  readonly trajectories = new Map<string, Trajectory>();
  /** The followed structure's data and the chain blocks the band stacks (the complex, F-SEQ-3's chains). */
  readonly structure: ReadonlyState<StructureData>;
  readonly bandChains: ReadonlyState<readonly BandChain[]>;
  /** The spot under the pointer, on any surface: the plugin's one hover. */
  readonly hovered: ReadonlyState<Spot | undefined>;
  readonly #bigChains = new Map<string, ChainData>();

  constructor(options: SequenceMockOptions) {
    this.structures = options.structures;
    this.plugin = new FakeStructPlugin({ scene: sceneOf(options.structures) });
    this.selectionLabel = derive(this.plugin.models.selection, (s) => (s ?? emptySelection).label);
    this.style = new State<Style>(options.style ?? 'tracks');
    this.followed = new State(options.followed ?? options.structures[0].id);
    this.tracks = new State<readonly Track[]>(allTracks(options.tracks ?? defaultShown, options.hiddenTracks));
    this.allModels = new State<ReadonlySet<string>>(
      new Set(options.allModels ? options.structures.filter((s) => s.frames).map((s) => s.id) : []),
    );
    const firstChains: Record<string, string> = {};
    for (const s of options.structures) firstChains[s.id] = s.big ? (options.chain ?? '0.1') : s.chains[0].id;
    this.chain = new State(firstChains);
    this.structure = derive(this.followed, (id) => this.structures.find((s) => s.id === id)!);
    this.bandChains = derive(
      [this.structure, this.chain, this.chainsMode, this.chainsOff, this.apart],
      (s, chains, mode, off, apart) => this.#bandChains(s, chains[s.id], mode, off, apart),
    );
    this.hovered = derive(this.plugin.models.hover, (h) => spotOf(h?.target));
    for (const s of options.structures) {
      if (s.frames) {
        this.trajectories.set(
          s.id,
          new Trajectory(s.id, s.frames, s.frameWord ?? 'Frame', (id, args) => this.plugin.commands.run(id, args)),
        );
      }
    }
    if (options.pickSequence) this.picked.set(`seq:${this.followed.value}`);
    this.#register();
  }

  dispose() {
    for (const t of this.trajectories.values()) t.dispose();
    this.status.retire();
  }

  structureById(id: string) {
    return this.structures.find((s) => s.id === id)!;
  }

  chainOf(s: StructureData, id: string | undefined): ChainData | undefined {
    if (!s.big) return s.chains.find((c) => c.id === id) ?? s.chains[0];
    const key = `${s.id}|${id}`;
    let c = this.#bigChains.get(key);
    if (!c && id) {
      c = bigChain(s, id);
      this.#bigChains.set(key, c);
    }
    return c;
  }

  /** The checklist's keys of a structure: its chains, past the gate its entities. */
  chainKeys(s: StructureData): string[] {
    return s.big ? s.big.entities.map((_, i) => `e${i}`) : s.chains.map((c) => c.id);
  }

  /** A checklist entry is ticked: the strip is not None and the person did not untick it. */
  chainOn(s: StructureData, key: string) {
    return this.chainsMode.value !== 'none' && !this.chainsOff.value.has(chainKey(s.id, key));
  }

  #bandChains(
    s: StructureData,
    opened: string | undefined,
    mode: ChainsMode | undefined,
    off: ReadonlySet<string>,
    apart: boolean,
  ): BandChain[] {
    if (mode === 'none') return [];
    if (s.big) {
      // Past the gate: one chain an entity, the one opened from the canvas else its first (EC-125, EC-350).
      return s.big.entities.flatMap((_, e): BandChain[] => {
        if (off.has(chainKey(s.id, `e${e}`))) return [];
        const id = opened?.startsWith(`${e}.`) ? opened : `${e}.1`;
        return [{ structure: s.id, chain: this.chainOf(s, id)!, label: bigChainName(s, id) }];
      });
    }
    const on = s.chains.filter((c) => !off.has(chainKey(s.id, c.id)));
    if (apart) return on.map((c) => ({ structure: s.id, chain: c, label: c.id }));
    const byEntity = new Map<string, ChainData[]>();
    for (const c of on) byEntity.set(c.entity, [...(byEntity.get(c.entity) ?? []), c]);
    return [...byEntity.values()].map((list) => ({
      structure: s.id,
      chain: list[0],
      label: list.map((c) => c.id).join(', '),
    }));
  }

  /** What the person calls a chain: "A", or "Capsid protein 7" past the gate. */
  chainName(s: StructureData, id: string) {
    return s.big ? bigChainName(s, id) : id;
  }

  /** What a spot is called in Mol* words ("Leu A 12" is "L A 12" here: the fake has one letters). */
  spotLabel(s: Spot): string {
    const st = this.structureById(s.structure);
    if (s.index === undefined) return `Chain ${this.chainName(st, s.chain)}`;
    const c = this.chainOf(st, s.chain)!;
    return `${c.seq[s.index]} ${s.chain} ${s.index + 1}`;
  }

  // --- What the surfaces do: each runs a command ---

  hover(spot: Spot | undefined, surface: string) {
    if (!spot) return void this.plugin.commands.run('hover.set', { surface, label: '' });
    this.plugin.commands.run('hover.set', { surface, label: this.spotLabel(spot), target: targetOf(spot) });
  }

  /** A press on a residue (a whole chain past the gate): selects it; shift extends within the chain. */
  select(spot: Spot | undefined, extend = false) {
    if (!spot) {
      this.plugin.commands.run('selection.clear');
      this.selected.set([]);
      return;
    }
    const last = this.selected.value[this.selected.value.length - 1];
    let next: Spot[] = [spot];
    if (
      extend &&
      last &&
      last.structure === spot.structure &&
      last.chain === spot.chain &&
      spot.index !== undefined &&
      last.index !== undefined
    ) {
      const [a, b] = [Math.min(last.index, spot.index), Math.max(last.index, spot.index)];
      next = Array.from({ length: b - a + 1 }, (_, k) => ({ ...spot, index: a + k }));
    } else if (extend) next = [...this.selected.value, spot];
    const count = next.length;
    const first = next[0];
    const label = count === 1 ? this.spotLabel(first) : `${count} residues`;
    const summary: SelectionSummary = {
      label,
      perStructure: [{ structure: this.structureById(first.structure).label, label, count }],
      empty: false,
    };
    this.plugin.commands.run('selection.set', { summary });
    this.selected.set(next);
    // Past the gate a chain picked on the canvas is the one its entity's block shows (EC-350: "Open a chain").
    if (this.structureById(spot.structure).big && spot.index === undefined) {
      this.plugin.commands.run('sequence.open-chain', { structure: spot.structure, chain: spot.chain });
    }
    // Following automatically: the structure whose selection grew last (F-SEQ-2).
    if (this.auto.value && this.followed.value !== spot.structure) {
      this.plugin.commands.run('sequence.follow', { structure: spot.structure, automatic: true });
    }
  }

  clearSelection() {
    this.plugin.commands.run('selection.clear');
    this.selected.set([]);
  }

  /** A selection as the keys the surfaces read. */
  readonly selectedKeys = derive(this.selected, (s) => new Set(s.map(keyOf)));

  // --- The stand-in commands ---

  #register() {
    const { plugin, status } = this;
    const ok = (changed = true): CommandResult => ({ ok: true, changed });
    const trajectory = (a: { structure?: string }) => this.trajectories.get(a.structure ?? this.followed.value);

    plugin.register('sequence.follow', (a: { structure?: string; automatic?: boolean }) => {
      if (!a.structure) {
        this.auto.set(true);
        status.post('The sequence follows the focused structure');
        return ok();
      }
      if (!this.structures.some((s) => s.id === a.structure)) {
        return { ok: false, class: 'not-found', message: `No structure '${a.structure}'.` };
      }
      const changed = this.followed.value !== a.structure;
      this.followed.set(a.structure);
      if (!a.automatic) this.auto.set(false);
      if (changed) status.post(`The sequence follows ${this.structureById(a.structure).label}`);
      return ok(changed);
    });
    plugin.register('sequence.set-style', (a: { style: Style }) => {
      if (this.style.value === a.style) return ok(false);
      if (a.style !== 'none') this.#lastStyle = a.style;
      this.style.set(a.style);
      status.post(a.style === 'none' ? 'Sequence hidden' : `Sequence shown as ${a.style}`);
      return ok();
    });
    plugin.register('sequence.add-track', (a: { track: string }) => this.#setTrack(a.track, true));
    plugin.register('sequence.remove-track', (a: { track: string }) => this.#setTrack(a.track, false));
    plugin.register('sequence.set-colors', (a: { letters: Letters }) => {
      if (this.letters.value === a.letters) return ok(false);
      this.letters.set(a.letters);
      return ok();
    });
    // gap: commands.md names no command for the chains setting, a chain's tick, every copy apart, opening a chain past
    // the gate or the legend: the mock registers these.
    plugin.register('sequence.set-chains', (a: { chains: ChainsMode }) => {
      if (this.chainsMode.value === a.chains && (a.chains === 'none' || !this.chainsOff.value.size)) return ok(false);
      this.chainsMode.set(a.chains);
      // All and Polymers tick every chain (the fake's chains are all polymers).
      if (a.chains !== 'none') this.chainsOff.set(new Set());
      if (a.chains === 'none') status.post('No chain is shown: the band is hidden until one is', 'warning');
      return ok();
    });
    plugin.register('sequence.show-chain', (a: { structure: string; chain: string; shown: boolean }) => {
      const s = this.structureById(a.structure);
      if (!s) return { ok: false, class: 'not-found', message: `No structure '${a.structure}'.` };
      const keys = this.chainKeys(s);
      const off = new Set(this.chainsOff.value);
      // From None, a tick shows that chain alone.
      if (this.chainsMode.value === 'none') for (const k of keys) off.add(chainKey(s.id, k));
      if (a.shown) off.delete(chainKey(s.id, a.chain));
      else off.add(chainKey(s.id, a.chain));
      const offHere = keys.filter((k) => off.has(chainKey(s.id, k))).length;
      this.chainsOff.set(off);
      this.chainsMode.set(offHere === 0 ? 'all' : offHere === keys.length ? 'none' : undefined);
      if (offHere === keys.length) status.post('No chain is shown: the band is hidden until one is', 'warning');
      return ok();
    });
    plugin.register('sequence.set-apart', (a: { apart: boolean }) => {
      if (this.apart.value === a.apart) return ok(false);
      this.apart.set(a.apart);
      return ok();
    });
    plugin.register('sequence.open-chain', (a: { structure: string; chain: string }) => {
      this.chain.set({ ...this.chain.value, [a.structure]: a.chain });
      return ok();
    });
    plugin.register('sequence.set-legend', (a: { legend: boolean }) => {
      this.legend.set(a.legend);
      return ok();
    });
    plugin.register('trajectory.set-frame', (a: { structure?: string; frame: number }) => {
      const t = trajectory(a);
      if (!t) return { ok: false, class: 'not-found', message: 'This structure has no frames.' };
      t.setFrame(a.frame);
      return ok();
    });
    plugin.register('trajectory.play', (a: { structure?: string; mode?: PlayMode }) => {
      const t = trajectory(a);
      if (!t) return { ok: false, class: 'unavailable', message: 'No frames to play.' };
      if (a.mode) t.mode.set(a.mode);
      t.play();
      return ok();
    });
    plugin.register('trajectory.stop', (a: { structure?: string }) => {
      trajectory(a)?.stop();
      return ok();
    });
    // gap: commands.md names no command for the mode apart from `play`.
    plugin.register('trajectory.set-options', (a: { structure?: string; mode: PlayMode }) => {
      const t = trajectory(a);
      if (!t) return { ok: false, class: 'not-found', message: 'This structure has no frames.' };
      t.mode.set(a.mode);
      t.restartTimer();
      return ok();
    });
    plugin.register('trajectory.set-periodic', (a: { structure?: string; box: PeriodicBox }) => {
      const t = trajectory(a);
      if (!t) return { ok: false, class: 'not-found', message: 'This structure has no frames.' };
      t.box.set(a.box);
      return ok();
    });
    // The hierarchy preset "all models" (presets.md; F-TRAJ-5, EC-349): the preset's name here is the mock's.
    plugin.register('structure.apply-preset', (a: { structure: string; preset: 'default' | 'all-models' }) => {
      const next = new Set(this.allModels.value);
      if (a.preset === 'all-models') next.add(a.structure);
      else next.delete(a.structure);
      this.allModels.set(next);
      const t = this.trajectories.get(a.structure);
      if (a.preset === 'all-models') t?.stop();
      return ok();
    });
    plugin.register('scene.pick', (a: { node?: string }) => {
      this.picked.set(a.node);
      return ok();
    });
    plugin.register('view.open', () => ok(false));
    // The Scene toolbar's stand-ins (the Scene mock's): the look defaults and a style.
    plugin.register('look.set', (a: { values: Record<string, unknown> }) => {
      this.look.set({ ...this.look.value, ...a.values });
      return ok();
    });
    plugin.register('structure.apply-style', () => ok());
  }

  #setTrack(id: string, shown: boolean): CommandResult {
    const track = this.tracks.value.find((t) => t.id === id);
    if (!track) return { ok: false, class: 'not-found', message: `No track '${id}'.` };
    if (track.shown === shown) return { ok: true, changed: false };
    this.tracks.set(this.tracks.value.map((t) => (t.id === id ? { ...t, shown, hidden: !shown } : t)));
    this.status.post(`${track.label} ${shown ? 'added to' : 'removed from'} the sequence`);
    return { ok: true, changed: true };
  }

  /** The style the eye shows again (the last one shown). */
  get lastStyle() {
    return this.#lastStyle;
  }

  /** The people's words for the selection, for the canvas bar. */
  readonly selectionLabel: ReadonlyState<string>;
}
