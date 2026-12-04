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

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Archive, SeqViewer, SpecCommit } from '@molstar/seq-viewer/headless';
import type { RunScope } from '../../commands/types.js';
import type { BehaviorParams, StructBehavior } from '../../behaviors/types.js';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import type { PendingWork } from '../../engine/settle.js';
import { lazyChunk } from '../../load/made.js';
import type { LoadFile, LoadResult, StructFormat } from '../../load/types.js';
import { optional, Unchanged } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { codeMessage } from '../../reporting/codes.js';
import { codedError } from '../../reporting/errors.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import type { SequenceRuntime } from './runtime.js';
import {
  type BandKind,
  bandCommands,
  bandTracks,
  defaultBand,
  polymerChainList,
  SequenceGroup,
  type SequenceBand,
  type SequenceChain,
  type SequenceChains,
  type SequenceStyle,
} from './band.js';

export {
  type BandKind,
  BandKindLabels,
  BandKindList,
  BandKinds,
  BandTracks,
  bandKinds,
  DefaultBand,
  DefaultKinds,
  type SequenceBand,
  type SequenceChain,
  type SequenceChains,
  type SequenceStyle,
} from './band.js';

/** `data.load-svs`: exactly one source (EC-244). */
export type LoadSvsArgs =
  | { readonly url: string; readonly data?: never; readonly file?: never }
  | { readonly data: string | Uint8Array; readonly url?: never; readonly file?: never }
  | { readonly file: LoadFile; readonly url?: never; readonly data?: never };

/** `plugin.models.sequence` (plugin › Sequence). */
export interface StructSequenceModel {
  /** The structure the band shows (F-SEQ-2) or a SeqViewSpec is linked to, or none. */
  readonly structure: ReadonlyState<Ref | undefined>;
  /** What the viewer shows: a structure described, a SeqViewSpec loaded, or nothing. */
  readonly source: ReadonlyState<'structure' | 'svs' | undefined>;
  /** Past `config.sequence.syncLimits.residues`: the link lights whole chains (the band's "whole chains" line). */
  readonly wholeChains: ReadonlyState<boolean>;
  /** A loaded SeqViewSpec's complexes no loaded structure matches yet (EC-59): linked when one arrives. */
  readonly unlinked: ReadonlyState<readonly string[]>;
  /** The headless Seq* viewer, made at its first use (its chunk loaded); a UI mounts this one. */
  viewer(): Promise<SeqViewer>;
  /** The viewer once made, without making it. */
  readonly current: SeqViewer | undefined;
  /** How the band shows each structure (chains, tracks, colors): the document's, by structure. */
  readonly bands: ReadonlyState<ReadonlyMap<Ref, SequenceBand>>;
  /** A structure's band, its defaults when none was set. */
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
  /** The tracks the band can show, in order: the built-ins, then the composed parts' (plugin › Sequence › Tracks). */
  readonly tracks: readonly { readonly id: string; readonly label: string }[];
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
    'sequence.set-legend': Cmd<{ visible: boolean }>;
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
  readonly bands: State<ReadonlyMap<Ref, SequenceBand>>;
  /** The view's style: a structure is described in its layout (`text` or `tracks`). */
  readonly style: State<SequenceStyle>;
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
 * is skipped (`history.restoring`), and an undo or a redo is no load.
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
    const seq = () => ctx.models.sequence;
    ctx.event('loaded', (e) => {
      const first = e.structures[0];
      if (!p.load || !first || seq().source.value === 'svs' || seq().structure.value === first) return;
      void ctx.run('sequence.show', { structure: first });
    });
    ctx.state(
      'focus',
      (m) => m.focus.structure,
      (ref) => {
        if (!p.focus || !ref || ref === seq().structure.value || ctx.models.history.restoring) return;
        if (seq().source.value === 'svs') return;
        void ctx.run('sequence.show', { structure: ref });
      },
    );
    return { update: (next) => (p = next), unregister: () => {} };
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

/** What the `sequences` level holds: the spec's commit, what it shows and its reads, or none before the viewer exists. */
export type SequenceSaved =
  | typeof NoCheckpoint
  | {
      readonly commit: SpecCommit;
      readonly structure?: Ref;
      readonly source?: 'structure' | 'svs';
      readonly document: SequenceDocument;
    };

/** The model with what the feature's commands and `init` reach: its runtime, made at the first use from its chunk. */
class SequenceModel implements StructSequenceModel {
  readonly state: SequenceState = {
    structure: new State<Ref | undefined>(undefined),
    source: new State<'structure' | 'svs' | undefined>(undefined),
    wholeChains: new State(false),
    unlinked: new State<readonly string[]>([]),
    bands: new State<ReadonlyMap<Ref, SequenceBand>>(new Map()),
    style: new State<SequenceStyle>('tracks'),
  };
  readonly structure = this.state.structure.asReadonly;
  readonly bands = this.state.bands.asReadonly;
  readonly style = this.state.style;
  /** The band's legend row: off by default (the author: legends off by default). */
  readonly legend = new State(false);
  get tracks(): readonly { readonly id: string; readonly label: string }[] {
    return bandTracks(this.#ctx).map(({ id, label }) => ({ id, label }));
  }
  /** The `sequence-bands` level's revision: raised by every band change. */
  bandsRevision = 0;
  readonly source = this.state.source.asReadonly;
  readonly wholeChains = this.state.wholeChains.asReadonly;
  readonly unlinked = this.state.unlinked.asReadonly;
  /** The `sequences` level's revision: raised by a commit that changed the spec (an edit, a load). */
  revision = 0;
  /** The chunk and the viewer being made: a settle source. */
  readonly pending = new State(0);
  runtime: SequenceRuntime | undefined;
  #making: Promise<SequenceRuntime> | undefined;
  readonly #chunk = lazyChunk(() => import('./runtime.js'));
  readonly #ctx: StructFeatureContext;
  #disposed = false;

  /**
   * The chain lists asked for, by structure (one asked before its data is there waits for it); a structure whose data
   * was there and is gone leaves the map (its state says none).
   */
  readonly #chainStates = new Map<Ref, { state: State<readonly SequenceChain[]>; seen: boolean }>();
  readonly #shownChains = new State<readonly SequenceChain[]>([]);
  readonly shownChains = this.#shownChains.asReadonly;
  readonly #offs: (() => void)[] = [];

  constructor(ctx: StructFeatureContext) {
    this.#ctx = ctx;
    // the lists follow the engine's data and the structure shown (the list is cached by the structure's data: the same
    // array while it is unchanged, so an unchanged list writes nothing)
    this.#offs.push(
      ctx.engineData.listen(() => this.#refreshChains()),
      this.state.structure.listen(() => this.#refreshChains()),
    );
  }

  #refreshChains() {
    for (const [ref, entry] of this.#chainStates) {
      entry.state.set(polymerChainList(this.#ctx, ref));
      if (this.#ctx.models.scene.structureData(ref)) entry.seen = true;
      else if (entry.seen) this.#chainStates.delete(ref);
    }
    const shown = this.state.structure.value;
    this.#shownChains.set(shown === undefined ? [] : polymerChainList(this.#ctx, shown));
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

  band(structure: Ref): SequenceBand {
    return (
      this.state.bands.value.get(structure) ?? defaultBand(this.#ctx, this.#ctx.models.scene.structureData(structure))
    );
  }

  chains(structure: Ref): readonly SequenceChain[] {
    return polymerChainList(this.#ctx, structure);
  }

  setBands(bands: ReadonlyMap<Ref, SequenceBand>) {
    this.state.bands.set(bands);
    this.bandsRevision++;
  }

  /** The structure the band shows, described again with its band (none shown: nothing to do). */
  async redescribe(structure: Ref) {
    if (this.runtime && this.state.source.value === 'structure' && this.state.structure.value === structure)
      await this.runtime.show(structure);
  }

  viewer(): Promise<SeqViewer> {
    return this.make().then((r) => r.viewer);
  }

  make(): Promise<SequenceRuntime> {
    if (this.#disposed) return Promise.reject(new Error('The plugin is disposed'));
    if (this.runtime) return Promise.resolve(this.runtime);
    if (!this.#making) {
      this.pending.set(this.pending.value + 1);
      const making = this.#chunk()
        .then((m) => {
          // disposed while its chunk loaded: no runtime
          if (this.#disposed) throw new Error('The plugin is disposed');
          this.runtime = new m.SequenceRuntime(this.#ctx, this.state, () => this.revision++);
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
      if (ref === m.structure.value && m.source.value === (ref ? 'structure' : undefined))
        return Unchanged('Shown already');
      await (await m.make()).show(ref);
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
  return [loadSvs, show, edit, ...bandCommands(ctx, () => modelOf(ctx))];
}

/** The `sequence` feature (plugin › Sequence): in the default spec, never the minimal one. */
export const Sequence: StructFeature = {
  id: 'sequence',
  title: 'Sequence',
  depends: ['data-loads', 'scene', 'selection', 'focus'],
  formats: SvsFormats,
  groups: [SequenceGroup],
  behaviors: [FollowBehavior],
  models: (ctx) => ({ sequence: new SequenceModel(ctx) }),
  commands: sequenceCommands,
  init(ctx) {
    const model = modelOf(ctx);
    const offs = [
      // the bands before the spec: a restore that describes a structure again reads its band restored
      ctx.checkpoint.add({
        id: 'sequence-bands',
        revision: () => model.bandsRevision,
        // a plain record: the level's value is compared and saved as JSON
        checkpoint: () => Object.fromEntries(model.bands.value),
        restore: (saved) => model.setBands(new Map(Object.entries(saved as Record<Ref, SequenceBand>))),
        // and a level of a saved session, by structure: the bands of the structures loaded (plugin › Session, Levels)
        session: {
          kind: 'sequence-bands',
          item: 'band',
          param: 'band',
          include: 'sequences',
          refs: true,
          items: (bands) =>
            Object.entries(bands as Record<Ref, SequenceBand>)
              .filter(([id]) => ctx.models.scene.structureData(id))
              .map(([id, value]) => ({ id, value })),
          value: (items) => Object.fromEntries(items.map((i) => [i.id, i.value])),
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
          await (await model.make()).restore(saved as SequenceSaved);
        },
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
};
