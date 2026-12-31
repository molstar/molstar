/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `sequence` feature (plugin › Sequence): one headless Seq* viewer per plugin, made at its first use from a chunk
// of its own (`runtime.ts`: Seq*'s headless entry, the structure adapter, the link); the band's structure
// (`sequence.show`, followed by `sequence.behavior.follow`), SeqViewSpec loading (`data.load-svs`, `.svsj` and the
// `.seqx` archive as formats), and Seq*'s edits as steps of the plugin's one stack (`sequence.edit`, the `sequences`
// checkpoint level). In the default spec only: the minimal one carries none of it. Nothing here runs at module load,
// so a bundle that never composes the feature drops it.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { Archive, SeqViewer, SpecCommit, TrackCell } from '@molstar/seq-viewer/headless';
import { PluginsOwn, type RunScope } from '../../commands/types.js';
import type { BehaviorParams, StructBehavior } from '../../behaviors/types.js';
import { LatestShow } from '../../commands/latest-show.js';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import type { PendingWork } from '../../engine/settle.js';
import { lazyChunk } from '../../load/made.js';
import { formatsOf } from '../data-loads/index.js';
import { loadSubject } from '../../load/subject.js';
import type { LoadFile, LoadResult, StructFormat } from '../../load/types.js';
import { optional, sameValue, Unchanged } from '../../models/scene-edit.js';
import { EngineObjectTypes } from '../../models/scene-kinds.js';
import type { Ref } from '../../models/scene-types.js';
import { codeMessage } from '../../reporting/codes.js';
import { codedError } from '../../reporting/errors.js';
import type { StructIssue } from '../../reporting/log.js';
import type { Target } from '../../selection/types.js';
import { type BuiltInFeature, featureWithOptions, type StructFeature, type StructFeatureContext } from '../../spec.js';
import {
  type BandEdits,
  changeEdits,
  type EditedStructure,
  editsFor,
  editsLeft,
  type EditsKept,
  keyOf,
  NoneKept,
} from './edits.js';
import { identityOf } from '../../selection/identity.js';
import type { Numbering } from '../../selection/words.js';
import type { AnySequencePart } from './part.js';
import type { SequenceRuntime } from './runtime.js';
import {
  type BandKind,
  bandCommands,
  bandTracks,
  defaultBand,
  polymerChainList,
  polymerChainsOf,
  tracksFor,
  SequenceGroup,
  type SequenceBand,
  type SequenceChain,
  type SequenceChains,
  DefaultLens,
  type SequenceLens,
  type SequenceStyle,
} from './band.js';
import type { Described } from './description.js';
import type { TracksSaved } from './track-state.js';

export {
  type BandKind,
  BandKindLabels,
  BandKindList,
  BandKinds,
  BandTracks,
  bandKinds,
  DefaultBand,
  DefaultKinds,
  DefaultLens,
  type SequenceBand,
  type SequenceChain,
  type SequenceChains,
  type SequenceLens,
  type SequenceStyle,
} from './band.js';
export type { Numbering };
export type { AnySequencePart, LazySequencePart, SequencePart } from './part.js';

/** `data.load-svs`: exactly one source (EC-244). */
export type LoadSvsArgs =
  | { readonly url: string; readonly data?: never; readonly file?: never }
  | { readonly data: string | Uint8Array; readonly url?: never; readonly file?: never }
  | { readonly file: LoadFile; readonly url?: never; readonly data?: never };

/** What a point of the band stands for: its atoms at the picking level, and its label as text. */
export interface SequencePick {
  readonly target: Target;
  readonly label: string;
}

/** `plugin.models.sequence` (plugin › Sequence). */
export interface StructSequenceModel {
  /** The structure the band shows (F-SEQ-2) or a SeqViewSpec is linked to, or none. */
  readonly structure: ReadonlyState<Ref | undefined>;
  /** The structure `sequence.show` was asked for last while that is under way, else `structure`: what a switch reads. */
  readonly asked: ReadonlyState<Ref | undefined>;
  /**
   * The structure a load is building whose band will show once it lands (plugin › Sequence, The band's structure): what
   * a view keeps the band's room by, so nothing moves as it comes. None once it is shown, or is not to be.
   */
  readonly coming: ReadonlyState<Ref | undefined>;
  /** What the viewer shows: a structure described, a SeqViewSpec loaded, or nothing. */
  readonly source: ReadonlyState<'structure' | 'svs' | undefined>;
  /** Past `config.sequence.syncLimits.residues`: the link lights whole chains (the band's "whole chains" line). */
  readonly wholeChains: ReadonlyState<boolean>;
  /** A loaded SeqViewSpec's complexes no loaded structure matches yet (EC-59): linked when one arrives. */
  readonly unlinked: ReadonlyState<readonly string[]>;
  /**
   * There is a place for the band: with `config.sequence.onDemand` it shows now what it would have shown, and follows
   * from here on (plugin › Sequence, On demand). Settled once that shows; nothing to do where it is wanted already.
   */
  want(): Promise<void>;
  /** The headless Seq* viewer, made at its first use (its chunk loaded); a UI mounts this one. */
  viewer(): Promise<SeqViewer>;
  /** The viewer once made, without making it. */
  readonly current: SeqViewer | undefined;
  /** How the band shows each structure (chains, tracks, colors): the document's, by structure. */
  readonly bands: ReadonlyState<ReadonlyMap<Ref, SequenceBand>>;
  /** A structure's band, its defaults when none was set; the structure to come has one too. */
  band(structure: Ref): SequenceBand;
  /** A structure's polymer chains, what `sequence.set-chains` takes (a checklist's rows); none for no structure. */
  chains(structure: Ref): readonly SequenceChain[];
  /** The same as a state: read again when the engine's data changes (a structure rebuilt, its data arriving). */
  chainsOf(structure: Ref): ReadonlyState<readonly SequenceChain[]>;
  /** The polymer chains of the structure the band shows (none without one): what the band's showing reads. */
  readonly shownChains: ReadonlyState<readonly SequenceChain[]>;
  /** No band, text or tracks (`sequence.set-style`): the view's, never saved. */
  readonly style: ReadonlyState<SequenceStyle>;
  /** Whether the band's legend shows (`sequence.set-legend`): the view's, never saved. */
  readonly legend: ReadonlyState<boolean>;
  /** The band's lens (`sequence.set-lens`): the view's, never saved. */
  readonly lens: ReadonlyState<SequenceLens>;
  /**
   * The numbers the band's ruler and its lens count by (`sequence.set-numbering`): the file's (`label`) or the author's
   * (`auth`); the view's, never saved. A typed range reads `config.targets.numbering`, whatever this is.
   */
  readonly numbering: ReadonlyState<Numbering>;
  /** What the tracks say in the lens, by track: none before the viewer is made. */
  readonly cells: Readonly<Record<string, TrackCell>> | undefined;
  /** Where the band's lens is ("B 142–172"), in the selection's words; undefined until the viewer exists. */
  readonly where: SequenceRuntime['where'] | undefined;
  /** The tracks the band can show, in order: the built-ins, then the composed parts' (plugin › Sequence › Tracks). */
  readonly tracks: readonly BandTrackName[];
  /**
   * The tracks a structure can show, in the same order: those that apply to it now (a protein has no NtC classes) and
   * those its band has. What a menu or a list of its tracks reads.
   */
  tracksOf(structure: Ref): ReadonlyState<readonly BandTrackName[]>;
  /** The band's tracks that could not be read or drawn now, each with why and its Retry (plugin › Sequence › Tracks). */
  readonly leftOut: ReadonlyState<readonly TrackLeftOut[]>;
  /** A part of the sequence is shown, not all of it; read as asked. */
  readonly zoomed: boolean;
  /** What is under a point of the band's canvas (CSS px from its top-left); none off its positions. */
  targetAt(x: number, y: number): SequencePick | undefined;
}

/** A track of the band left out of it: the issue the Log has, its `action` what tries it again. */
export interface TrackLeftOut {
  readonly structure: Ref;
  readonly track: string;
  readonly issue: StructIssue;
}

/** A track the band can show: its id (`sequence.add-track`'s name) and its label. */
export interface BandTrackName {
  readonly id: string;
  readonly label: string;
}

declare module '../../commands/types.js' {
  interface StructModels {
    readonly sequence: StructSequenceModel;
  }
}

declare module '../../commands/table.js' {
  interface StructCommandTable {
    'data.load-svs': Cmd<LoadSvsArgs, LoadResult>;
    /** The band shows a structure (its polymer chains described to Seq*), or nothing (`null`). */
    'sequence.show': Cmd<{ structure: Ref | null }>;
    /** A Seq* edit as one step of the plugin's history (Seq*'s history port runs it; `edit` names the waiting edit). */
    'sequence.edit': Cmd<{ label: string; edit: number }>;
    /** The Sequence node's chain checklist: the chains shown (`label_asym_id`), each apart or together. */
    'sequence.set-chains': Cmd<SequenceChains>;
    /** The non-polymer kinds the band shows, a chip a unit (ligands, ions, water, sugars; none: polymers only). */
    'sequence.set-kinds': Cmd<{ structure?: Ref; kinds: readonly BandKind[] }>;
    /** v5's Everything: every kind on (`set-kinds` with all four), or off (none: polymers only). */
    'sequence.set-everything': Cmd<{ structure?: Ref; on: boolean }>;
    /** `sequence.behavior.follow` on or off: the band follows the focus and a load. */
    'sequence.follow': Cmd<{ on: boolean }>;
    /** The band's sequences shown whole, from one end to the other. */
    'sequence.fit': Cmd<Record<never, never>>;
    'sequence.set-legend': Cmd<{ visible: boolean }>;
    /** The band's lens: what is named changes, the rest stays. */
    'sequence.set-lens': Cmd<Partial<SequenceLens>>;
    /** The numbers the band's ruler and lens count by: the file's or the author's. */
    'sequence.set-numbering': Cmd<{ numbering: Numbering }>;
    'sequence.set-style': Cmd<{ style: SequenceStyle }>;
    /** A built-in track (`ruler`, `letters`) added at the band's end. */
    'sequence.add-track': Cmd<{ structure?: Ref; track: string }>;
    'sequence.remove-track': Cmd<{ structure?: Ref; track: string }>;
    /** The tracks shown, in order (Show all: every built-in track in one step). */
    'sequence.set-tracks': Cmd<{ structure?: Ref; tracks: readonly string[] }>;
    /** The letters' color scheme (Seq*'s, by name; `default`: the alphabet's own). */
    'sequence.set-colors': Cmd<{ structure?: Ref; theme: string; params?: object }>;
  }
}

declare module '../../behaviors/types.js' {
  interface StructBehaviorTable {
    /** On: the band follows the focused structure (`focus`) and shows the first structure a load made (`load`). */
    'sequence.behavior.follow': { focus: boolean; load: boolean };
  }
}

/** The writable side of the model: the runtime's. */
export interface SequenceState {
  readonly structure: State<Ref | undefined>;
  readonly source: State<'structure' | 'svs' | undefined>;
  readonly wholeChains: State<boolean>;
  readonly unlinked: State<readonly string[]>;
  readonly leftOut: State<readonly TrackLeftOut[]>;
  readonly bands: State<ReadonlyMap<Ref, SequenceBand>>;
  /** What a person changed in Seq*, each structure's own (plugin › Sequence › Tracks, Edits). */
  readonly edits: State<EditsKept>;
  /** The view's style: a structure is described in its layout (`text` or `tracks`). */
  readonly style: State<SequenceStyle>;
  /** The numbers the ruler counts by, the view's. */
  readonly numbering: State<Numbering>;
}

const ascii = (head: Uint8Array, n: number) => String.fromCharCode(...head.subarray(0, Math.min(n, head.length)));

/** SeqViewSpec as JSON (`.svsj`, a tree whose root is `spec`) and Seq*'s archive (`.seqx`: a zip with `index.json`). */
export const SvsFormats: readonly StructFormat[] = [
  {
    id: 'svsj',
    label: 'SeqViewSpec',
    category: 'svs',
    extensions: ['svsj'],
    binary: false,
    command: 'data.load-svs',
    sniff: (h) => /^\s*\{\s*"kind"\s*:\s*"spec"/.test(ascii(h, 256)),
  },
  {
    id: 'seqx',
    label: 'SeqViewSpec archive',
    category: 'svs',
    extensions: ['seqx'],
    binary: true,
    command: 'data.load-svs',
    sniff: (h) => ascii(h, 4) === 'PK\u0003\u0004',
  },
];

/**
 * `sequence.behavior.follow` (plugin › Sequence, Behaviors): the band shows the focused structure when the focus moves
 * to another one, and the first structure a load made. A SeqViewSpec keeps its own structure; a focus a replay restores
 * is skipped (`history.restoring`); an undo is no load, and a load redone shows what it did (`SequenceRuntime.restore`).
 */
export const FollowBehavior: StructBehavior<BehaviorParams<'sequence.behavior.follow'>> = {
  id: 'sequence.behavior.follow',
  label: 'Sequence follows',
  description: 'Show the sequence of the focused structure, and of a structure just loaded',
  // pure: a bundle that never composes the feature drops it
  params: { focus: /* @__PURE__ */ PD.Boolean(true), load: /* @__PURE__ */ PD.Boolean(true) },
  triggers: [{ event: 'loaded' }, { state: 'focus' }],
  explain: (p) => [
    { trigger: 'loaded', label: p.load ? 'Show a loaded structure' : 'Off' },
    { trigger: 'focus', label: p.focus ? 'Show the focused structure' : 'Off' },
  ],
  register(ctx, params) {
    let p = params;
    const seq = () => ctx.models.sequence as SequenceModel;
    const show = async (structure: Ref) => {
      if (seq().isWanted) await ctx.run('sequence.show', { structure });
      else seq().later = structure;
    };
    seq().followsLoads = p.load;
    ctx.event('loaded', (e) => {
      const first = e.structures[0];
      if (p.load && first) seq().loadShows(first);
      if (!p.load || !first || seq().source.value === 'svs' || seq().asked.value === first) return seq().came();
      void show(first).finally(() => seq().came());
    });
    ctx.state(
      'focus',
      (m) => m.focus.structure,
      (ref) => {
        if (!p.focus || !ref || ref === seq().asked.value || ctx.models.history.restoring) return;
        if (seq().source.value === 'svs') return;
        void show(ref);
      },
    );
    return {
      update: (next) => {
        p = next;
        seq().followsLoads = p.load;
      },
      unregister: () => {
        seq().followsLoads = false;
        seq().later = undefined;
        seq().came();
      },
    };
  },
};

const NoCheckpoint = 'none';

/**
 * Where a document's sources are read (plugin › Sequence, Loading): its archive's entries only, else through the read
 * policy in the scope of the file it came from (`file`, with the hosts its open allowed).
 */
export interface SequenceDocument {
  readonly archive?: Archive;
  readonly scope: RunScope;
}

/** What the `sequence-bands` level holds: the bands and the edits. */
interface BandsSaved {
  readonly bands: Readonly<Record<Ref, SequenceBand>>;
  readonly edits: EditsKept;
  /** From a session: the structure shown takes them (in a step, the `sequences` level brings it back). */
  readonly opened?: true;
}

/** A structure's band in a session: its settings, its edits, what they were made on and what its entry starts from. */
type SavedBand = SequenceBand & { edits?: { of: string; list: BandEdits; start?: true | BandEdits } };

/** What the `sequences` level holds: the spec's commit, what it shows and its reads, or none before the viewer exists. */
export type SequenceSaved =
  | typeof NoCheckpoint
  | {
      readonly commit: SpecCommit;
      readonly structure?: Ref;
      readonly source?: 'structure' | 'svs';
      readonly document: SequenceDocument;
      /** What the extensions' tracks in it were drawn from. */
      readonly tracks: TracksSaved;
      /** The description as it was made: what the edits in the commit are told from. */
      readonly described?: Described;
    };

const sameLeftOut = (a: readonly TrackLeftOut[], b: readonly TrackLeftOut[]) =>
  a.length === b.length &&
  a.every((x, i) => {
    const y = b[i];
    return x.track === y.track && x.structure === y.structure && x.issue.message === y.issue.message;
  });

/** The model with what the feature's commands and `init` reach: its runtime, made at the first use from its chunk. */
class SequenceModel implements StructSequenceModel {
  readonly state: SequenceState = {
    structure: new State<Ref | undefined>(undefined),
    source: new State<'structure' | 'svs' | undefined>(undefined),
    wholeChains: new State(false),
    unlinked: new State<readonly string[]>([]),
    // (described again with the same ones left out: no change)
    leftOut: new State<readonly TrackLeftOut[]>([], sameLeftOut),
    bands: new State<ReadonlyMap<Ref, SequenceBand>>(new Map()),
    edits: new State<EditsKept>(NoneKept),
    numbering: new State<Numbering>('label'),
    style: new State<SequenceStyle>('tracks'),
  };
  readonly structure = this.state.structure.asReadonly;
  readonly #shows = new LatestShow<Ref | undefined>(this.state.structure);
  readonly asked = this.#shows.asked;
  readonly #coming = new State<Ref | undefined>(undefined);
  readonly coming = this.#coming.asReadonly;
  #comingData: Structure | undefined;
  /** A load's structure will be shown (`FollowBehavior`). */
  followsLoads = false;
  /** Someone has a place for the band, or asked for what it shows (`config.sequence.onDemand`: not to begin with). */
  isWanted: boolean;
  /** What the band would show were it wanted. */
  later: Ref | undefined;
  readonly bands = this.state.bands.asReadonly;
  readonly style = this.state.style;
  /** The band's legend row: off by default (the author: legends off by default). */
  readonly legend = new State(false);
  readonly lens = new State<SequenceLens>(DefaultLens);
  get numbering() {
    return this.state.numbering;
  }
  get cells() {
    return this.runtime?.cells;
  }

  get where() {
    return this.runtime?.where;
  }
  get tracks(): readonly BandTrackName[] {
    return bandTracks(this.#ctx).map(({ id, label }) => ({ id, label }));
  }
  /** The `sequence-bands` level's revision: raised by every band change. */
  bandsRevision = 0;
  readonly source = this.state.source.asReadonly;
  readonly wholeChains = this.state.wholeChains.asReadonly;
  readonly unlinked = this.state.unlinked.asReadonly;
  readonly leftOut = this.state.leftOut.asReadonly;
  /** The `sequences` level's revision: raised by a commit that changed the spec (an edit, a load). */
  revision = 0;
  /** The chunk and the viewer being made: a settle source. */
  readonly pending = new State(0);
  runtime: SequenceRuntime | undefined;
  #making: Promise<SequenceRuntime> | undefined;
  readonly #chunk = lazyChunk(() => import('./runtime.js'));
  readonly #ctx: StructFeatureContext;
  readonly #parts: readonly AnySequencePart[];
  #disposed = false;

  /**
   * The chain lists asked for, by structure (one asked before its data is there waits for it); a structure whose data
   * was there and is gone leaves the map (its state says none).
   */
  readonly #chainStates = new Map<Ref, { state: State<readonly SequenceChain[]>; seen: boolean }>();
  readonly #shownChains = new State<readonly SequenceChain[]>([]);
  readonly shownChains = this.#shownChains.asReadonly;
  readonly #offs: (() => void)[] = [];

  constructor(ctx: StructFeatureContext, parts: readonly AnySequencePart[]) {
    this.#ctx = ctx;
    this.#parts = parts;
    this.state.numbering.set(ctx.config.sequence.numbering);
    this.isWanted = !ctx.config.sequence.onDemand;
    // the lists follow the engine's data and the structure shown (the list is cached by the structure's data: the same
    // array while it is unchanged, so an unchanged list writes nothing)
    this.#offs.push(
      ctx.engineData.listen(() => this.#refreshChains()),
      this.state.structure.listen(() => {
        this.#refreshChains();
        this.came();
      }),
    );
    // as it is made, before its pictures: the engine's data is told once the whole load is in
    const made = ctx.engine.state.data.events.object.created.subscribe(({ ref, obj }) => this.#comes(ref, obj));
    this.#offs.push(() => made.unsubscribe());
  }

  /** A structure with a sequence a load is building: its band's code is asked for now. */
  #comes(ref: Ref, obj: { readonly type: { readonly name: string }; readonly data?: unknown }) {
    if (
      !this.followsLoads ||
      !this.isWanted ||
      this.#coming.value !== undefined ||
      obj.type.name !== EngineObjectTypes.structure
    )
      return;
    if (this.asked.value !== undefined || this.source.value || this.style.value === 'none') return;
    if (!this.#ctx.models.loads.state.value.some((l) => l.state === 'building')) return;
    if (!polymerChainsOf(obj.data as Structure).length) return;
    this.#comingData = obj.data as Structure;
    this.#coming.set(ref);
    // (one that does not load is asked for again, and told, as the band is shown)
    if (!this.runtime) this.#chunk().catch(() => {});
  }

  /** What was coming is here, or will not be. */
  came() {
    this.#coming.set(undefined);
    this.#comingData = undefined;
  }

  #refreshChains() {
    for (const [ref, entry] of this.#chainStates) {
      entry.state.set(polymerChainList(this.#ctx, ref));
      if (this.#ctx.models.scene.structureData(ref)) entry.seen = true;
      else if (entry.seen) this.#chainStates.delete(ref);
    }
    if (this.#coming.value !== undefined && !this.#ctx.models.scene.structureData(this.#coming.value)) this.came();
    const shown = this.state.structure.value;
    this.#shownChains.set(shown === undefined ? [] : polymerChainList(this.#ctx, shown));
  }

  tracksOf(structure: Ref): ReadonlyState<readonly BandTrackName[]> {
    return derive(
      [this.#ctx.engineData, this.bands],
      () => tracksFor(this.#ctx, structure, this.band(structure)),
      sameValue,
    );
  }

  chainsOf(structure: Ref): ReadonlyState<readonly SequenceChain[]> {
    let entry = this.#chainStates.get(structure);
    if (!entry) {
      const seen = !!this.#ctx.models.scene.structureData(structure);
      entry = { state: new State(polymerChainList(this.#ctx, structure)), seen };
      this.#chainStates.set(structure, entry);
    }
    return entry.state.asReadonly;
  }

  /** Chain lists held (tests: a structure gone leaves none). */
  get chainStates(): number {
    return this.#chainStates.size;
  }

  get current(): SeqViewer | undefined {
    return this.runtime?.viewer;
  }

  get zoomed(): boolean {
    return this.runtime?.zoomed ?? false;
  }

  targetAt(x: number, y: number): SequencePick | undefined {
    return this.runtime?.targetAt(x, y);
  }

  band(structure: Ref): SequenceBand {
    const data =
      this.#ctx.models.scene.structureData(structure) ??
      (structure === this.#coming.value ? this.#comingData : undefined);
    return this.state.bands.value.get(structure) ?? defaultBand(this.#ctx, data);
  }

  chains(structure: Ref): readonly SequenceChain[] {
    return polymerChainList(this.#ctx, structure);
  }

  setBands(bands: ReadonlyMap<Ref, SequenceBand>) {
    this.state.bands.set(bands);
    this.bandsRevision++;
  }

  /** The structures in the scene, with their identities. */
  loaded(): EditedStructure[] {
    const out: EditedStructure[] = [];
    const { scene } = this.#ctx.models;
    for (const ref of this.#ctx.engine.state.data.cells.keys()) {
      // (a component's cell is a structure too)
      const data = scene.get(ref)?.kind === 'structure' ? scene.structureData(ref) : undefined;
      if (data) out.push({ ref, of: identityOf(data) });
    }
    return out;
  }

  /** A structure's edits changed: what a command on its band does, never a show (plugin › Sequence › Tracks, Edits). */
  readonly changeEdits = (s: EditedStructure, edits: BandEdits) => {
    const { cells } = this.#ctx.engine.state.data;
    this.state.edits.set(changeEdits(this.state.edits.value, s, edits, this.loaded(), (ref) => cells.has(ref)));
  };

  setBand(ref: Ref, next: SequenceBand) {
    // an edit in the band not kept yet
    this.runtime?.keep();
    const data = this.#ctx.models.scene.structureData(ref);
    if (data) {
      const s = { ref, of: identityOf(data) };
      this.changeEdits(s, editsLeft(editsFor(this.state.edits.value, s), this.band(ref), next));
    }
    this.setBands(new Map(this.bands.value).set(ref, next));
  }

  /** The structure the band shows, described again with its band (none shown: nothing to do). */
  async redescribe(structure: Ref, retry?: string) {
    if (retry !== undefined) this.runtime?.retryTrack(structure, retry);
    if (this.runtime && this.state.source.value === 'structure' && this.state.structure.value === structure)
      await this.runtime.show(structure);
  }

  trackFailed(structure: Ref, track: string): boolean {
    return this.runtime?.trackFailed(structure, track) ?? false;
  }

  viewer(): Promise<SeqViewer> {
    return this.make().then((r) => r.viewer);
  }

  async want(): Promise<void> {
    if (this.isWanted) return;
    this.isWanted = true;
    const ref = this.later;
    this.later = undefined;
    if (ref !== undefined && this.#ctx.models.scene.structureData(ref))
      await this.#ctx.commands.run('sequence.show', { structure: ref }, PluginsOwn);
  }

  make(): Promise<SequenceRuntime> {
    if (this.#disposed) return Promise.reject(new Error('The plugin is disposed'));
    // (asked for by a command, or by who reads its viewer: what it shows is theirs, and it follows from here on)
    this.isWanted = true;
    this.later = undefined;
    if (this.runtime) return Promise.resolve(this.runtime);
    if (!this.#making) {
      this.pending.set(this.pending.value + 1);
      const making = this.#chunk()
        .then((m) => {
          // disposed while its chunk loaded: no runtime
          if (this.#disposed) throw new Error('The plugin is disposed');
          this.runtime = new m.SequenceRuntime(
            this.#ctx,
            this.state,
            () => this.revision++,
            this.changeEdits,
            this.#parts,
          );
          return this.runtime;
        })
        .finally(() => this.pending.set(this.pending.value - 1));
      this.#making = making;
      making.catch(() => {
        if (this.#making === making) this.#making = undefined;
      });
    }
    return this.#making;
  }

  /**
   * Shows a structure, or nothing; false where it did nothing: it is so already, or another was asked since. Compared
   * with what was asked last, never with what is drawn: the viewer's chunk may still be on its way.
   */
  show(ref: Ref | undefined): Promise<boolean> {
    return this.#shows.show(
      ref,
      async (last) => {
        // nothing drawn yet and nothing wanted: the show that waits for the viewer finds it is not the last
        if (!ref && !this.runtime) return;
        const r = await this.make();
        if (last()) await r.show(ref);
      },
      () => ref === this.structure.value && this.source.value === (ref ? 'structure' : undefined),
    );
  }

  /** What a load's band is, by the step the load was: a redo of it shows it again. */
  readonly #byLoad = new Map<Ref, number>();

  /** A load just done shows this structure. */
  loadShows(ref: Ref): void {
    const step = this.#ctx.models.history.steps.value[0]?.id;
    if (step !== undefined) this.#byLoad.set(ref, step);
  }

  /**
   * The structure the loads being redone show, the last one's: none in an undo, whose loads were not redoable, nor with
   * loads no longer followed. (A load that made no step, a host's unrecorded one, counts to the step before it: a redo
   * of that one brings its structure back as well.)
   */
  redoneLoad(): Ref | undefined {
    if (!this.followsLoads) return undefined;
    const redone = new Set(this.#ctx.models.history.redoable.value.map((s) => s.id));
    let last: Ref | undefined;
    for (const [ref, step] of this.#byLoad)
      if (redone.has(step) && this.#ctx.models.scene.structureData(ref) && !(step < (this.#byLoad.get(last!) ?? 0)))
        last = ref;
    return last;
  }

  /** Synchronous unless a runtime is being made (a plugin that never used the feature disposes in the same tick). */
  dispose(): void | Promise<void> {
    this.#disposed = true;
    for (const off of this.#offs.splice(0)) off();
    this.#chainStates.clear();
    if (this.#making && !this.runtime)
      return this.#making.then(
        (r) => r.dispose(),
        () => undefined,
      );
    this.runtime?.dispose();
  }
}

const modelOf = (ctx: StructFeatureContext) => ctx.models.sequence as SequenceModel;

function sequenceCommands(ctx: StructFeatureContext): StructCommand[] {
  const loadSvs: StructCommand<LoadSvsArgs, LoadResult> = {
    id: 'data.load-svs',
    title: 'Load SeqViewSpec',
    category: 'Data',
    effect: 'commit',
    reshapesScene: true,
    params: () => ({
      url: optional(PD.Text('')),
      data: optional(PD.Value<string | Uint8Array>('')),
      file: optional(PD.Value<object>({})),
    }),
    // exactly one source (EC-244)
    check: ((args: LoadSvsArgs) => {
      const given = (['url', 'data', 'file'] as const).filter((k) => args[k] !== undefined && args[k] !== '');
      if (given.length === 1) return undefined;
      const problem = given.length ? `not ${given.join(' and ')}` : 'a URL, data or a file';
      return {
        message: codeMessage('struct.data.source', { problem }),
        code: 'struct.data.source',
        field: given[1] ?? 'url',
      };
    }) as unknown as NonNullable<StructCommand['check']>,
    loads: (args) => loadSubject(args, ctx.config),
    async before(args, runCtx, signal, options) {
      const formats = formatsOf(ctx.config);
      if (!args.url || !formats) return undefined;
      const { urlsAhead } = await import('../../load/ahead.js');
      const run = { signal, options, ...(runCtx.assets ? { assets: runCtx.assets } : {}) };
      return urlsAhead({ ctx, formats }, [{ url: args.url }], run);
    },
    async run(args, runCtx, signal, options) {
      const r = await modelOf(ctx).make();
      return r.loadSvs(args, { signal, options, ...(runCtx.assets ? { assets: runCtx.assets } : {}) });
    },
  };
  const show: StructCommand<{ structure: Ref | null }> = {
    id: 'sequence.show',
    title: 'Show sequence',
    category: 'Sequence',
    effect: 'view',
    safe: true,
    params: () => ({ structure: PD.Value<Ref | null>(null) }),
    async run(args) {
      const m = modelOf(ctx);
      const ref = args.structure ?? undefined;
      // a structure gone is refused first: never "shown already" for what is no longer there
      if (ref !== undefined && !ctx.models.scene.structureData(ref))
        throw codedError('struct.scene.not-found', `No structure '${ref}'`);
      if (!(await m.show(ref)))
        return Unchanged(m.asked.value === ref ? 'Shown already' : 'Another was asked for since');
      return {
        changed: true,
        message: ref ? `Sequence of ${ctx.models.scene.get(ref)?.label ?? ref}` : 'No sequence',
      };
    },
  };
  const edit: StructCommand<{ label: string; edit: number }> = {
    id: 'sequence.edit',
    title: 'Sequence edit',
    category: 'Sequence',
    effect: 'commit',
    params: () => ({ label: PD.Text(''), edit: PD.Numeric(0) }),
    // an agent's turn or a gesture (the run's `gesture`) is one step
    coalesce: 'sequence',
    async run(args) {
      // an edit waits only in a made runtime: none made, nothing waits (and nothing is made by asking)
      const r = modelOf(ctx).runtime;
      if (!r)
        throw codedError(
          'struct.sequence.edit-refused',
          codeMessage('struct.sequence.edit-refused', { message: 'no such edit' }),
        );
      return r.applyEdit(args.edit, args.label);
    },
  };
  const fit: StructCommand = {
    id: 'sequence.fit',
    title: 'Show the whole sequence',
    category: 'Sequence',
    effect: 'view',
    safe: true,
    when: () => (modelOf(ctx).zoomed ? true : 'The whole sequence is shown'),
    async run() {
      if (!modelOf(ctx).runtime?.fit()) return Unchanged('The whole sequence is shown');
      return { changed: true, message: 'Showing the whole sequence' };
    },
  };
  return [loadSvs, show, edit, fit, ...bandCommands(ctx, () => modelOf(ctx))];
}

/**
 * The sequence's options: `parts`, what a SeqViewSpec may be drawn with past the band's own (plugin › Sequence › Parts):
 * each as the part, as its lazy loader, or not named.
 */
export interface SequenceOptions {
  readonly parts?: readonly AnySequencePart[];
}

const sequenceFeature = ({ parts = [] }: SequenceOptions = {}): StructFeature => ({
  id: 'sequence',
  title: 'Sequence',
  depends: ['data-loads', 'scene', 'selection', 'focus'],
  formats: SvsFormats,
  groups: [SequenceGroup],
  behaviors: [FollowBehavior],
  models: (ctx) => ({ sequence: new SequenceModel(ctx, parts) }),
  commands: sequenceCommands,
  init(ctx) {
    const model = modelOf(ctx);
    const offs = [
      // the bands before the spec: a restore that describes a structure again reads its band restored
      ctx.checkpoint.add({
        id: 'sequence-bands',
        revision: () => model.bandsRevision,
        // plain records: the level's value is compared and saved as JSON
        checkpoint: (): BandsSaved => {
          model.runtime?.keep();
          return { bands: Object.fromEntries(model.bands.value), edits: model.state.edits.value };
        },
        restore: (saved) => {
          const { bands, edits, opened } = saved as BandsSaved;
          model.setBands(new Map(Object.entries(bands)));
          model.state.edits.set(edits);
          // no `sequences` level comes after it: the structure shown is described again here
          if (opened) return model.runtime?.editsChanged();
        },
        // and a level of a saved session, by structure: the bands of the structures loaded (plugin › Session, Levels)
        session: {
          kind: 'sequence-bands',
          item: 'band',
          param: 'band',
          include: 'sequences',
          refs: true,
          // each with its edits beside its settings, and what they were made on (plugin › Sequence › Tracks, Edits)
          items: (saved) => {
            const { bands, edits } = saved as BandsSaved;
            const all = model.loaded().map((s) => ({ ...s, list: editsFor(edits, s) }));
            const edited = new Set(all.filter((s) => s.list.length || edits.starts[s.of]).map((s) => s.of));
            const started = new Set<string>();
            return all.flatMap(({ ref: id, of, list }) => {
              // a copy with none beside one with some says so
              if (!edited.has(of)) return bands[id] ? [{ id, value: bands[id] }] : [];
              const value: SavedBand = { ...(bands[id] ?? model.band(id)), edits: { of, list } };
              // the entry's start with one of its structures: that one's list, or a list no structure here has
              const start = edits.starts[of];
              if (start && !started.has(of)) {
                started.add(of);
                value.edits!.start = start === list || start;
              }
              return [{ id, value }];
            });
          },
          value: (items): BandsSaved => {
            const bands: Record<Ref, SequenceBand> = {};
            const own: Record<string, BandEdits> = {};
            const starts: Record<string, BandEdits> = {};
            for (const { id, value } of items) {
              const { edits, ...band } = value as SavedBand;
              bands[id] = band;
              if (!edits) continue;
              own[keyOf({ ref: id, of: edits.of })] = edits.list;
              if (edits.start) starts[edits.of] = edits.start === true ? edits.list : edits.start;
            }
            return { bands, edits: { own, starts }, opened: true };
          },
          // a session with the bands' include and none of them says so: what an open replaces
          absent: (): BandsSaved => ({ bands: {}, edits: NoneKept, opened: true }),
        },
      }),
      // Seq*'s spec beside the engine's tree in every checkpoint (plugin › Sequence, History)
      ctx.checkpoint.add({
        id: 'sequences',
        revision: () => model.revision,
        checkpoint: (): SequenceSaved => model.runtime?.checkpoint() ?? NoCheckpoint,
        restore: async (saved) => {
          // before the viewer exists there is nothing to restore
          if (saved === NoCheckpoint && !model.runtime) return;
          await (await model.make()).restore(saved as SequenceSaved, model.redoneLoad());
        },
        ofScene: () => model.runtime?.keepView() ?? (() => {}),
      }),
      ctx.settle.add({
        collect(out: PendingWork[]) {
          if (model.pending.value > 0) out.push({ kind: 'derived', label: 'sequence: the viewer' });
          model.runtime?.collect(out);
        },
        onChange: (fn) => model.pending.listen(fn),
      }),
    ];
    return () => {
      for (const off of offs.reverse()) off();
      return model.dispose();
    };
  },
});

/**
 * The `sequence` feature (plugin › Sequence): in the default spec, never the minimal one. As it is: the band, with no
 * parts; `with({ parts })` names them.
 */
export const Sequence: BuiltInFeature<SequenceOptions> = featureWithOptions<SequenceOptions>(
  sequenceFeature(),
  { parts: optional(PD.Value<readonly AnySequencePart[]>([])) },
  (_, o) => sequenceFeature(o),
);
