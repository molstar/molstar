/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `volume` feature (plugin › Volumes): maps loaded as one step (`data.load-volume`; a map file opened by any
// load goes there), their representations, iso levels absolute or relative to sigma, the transfer function as a
// representation's params, color from another volume, density streaming on a structure, `plugin.models.volumes`. Here
// only the declarations and their checks: the engine's readers come from a chunk registered by `init`, the runs from
// another loaded at the first run. Out of the minimal composition.

import type { ReadonlyState } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { whileNothingLoaded } from '../../commands/adapter.js';
import type { Cmd, NoArgs } from '../../commands/table.js';
import type { StructCommand, StructModels } from '../../commands/types.js';
import { entryServers, hasServerChoice, serverOf } from '../../load/entries.js';
import { lazyChunk } from '../../load/made.js';
import type { LoadFile, LoadResult } from '../../load/types.js';
import { optional } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { codeMessage } from '../../reporting/codes.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { formatsOf } from '../data-loads/index.js';
import { type IsoLevel, volumeSourceId } from './config.js';
import { DensityStreams } from './density.js';
import { StreamingCells, streamOverCamera, Summaries, VolumeEngineEntries } from './engine.js';
import { DensityChannelKind, DensityKind, StreamingTransformers } from './kinds.js';
import { DensityRegionsModel, type VolumeInfo, VolumesModel } from './model.js';
import { StreamingScopes } from './streaming-scopes.js';
import type { StructSceneModel } from '../../models/scene.js';
import { loadSubject } from '../../load/subject.js';
import { readScopeOf, securityPartOf } from '../security/index.js';
import type { LevelUnit } from './units.js';
import { volumeWords } from './values.js';
import * as VolumeOps from '@molstar/engine/state/transforms/volume/ops';
import { transformersOf } from '../../session/transformers.js';

export type { IsoLevel } from './config.js';
export type { VolumeInfo, VolumeLevelInfo } from './model.js';

/** A volume representation's type, in the commands' words (the engine's `dot` and `segment` are `dots`, `segments`). */
export type VolumeReprType = 'isosurface' | 'direct-volume' | 'slice' | 'dots' | 'segments';

/** A column-major 4×4 matrix as 16 numbers (Mol*'s `Mat4`: the translation in the 13th to 15th). */
export type Mat4Input = readonly number[];

/**
 * Streaming's channels by name (`2fo-fc`, `fo-fc(+ve)`, `fo-fc(-ve)`, `em`): on, a level in σ, and v5's channel params
 * (a color `0xRRGGBB`, an opacity 0 to 1, wireframe).
 */
export type StreamChannels = Readonly<
  Record<
    string,
    {
      readonly on: boolean;
      readonly level?: number;
      readonly color?: number;
      readonly opacity?: number;
      readonly wireframe?: boolean;
    }
  >
>;

/** A channel of a structure's density as `volume.get-streaming` reads it. */
export interface StreamingChannel {
  /** The engine's name (`2fo-fc`) and its words (`2Fo-Fc`). */
  readonly name: string;
  readonly label: string;
  /** Its visual's node (a `density-channel`). */
  readonly ref?: Ref;
  readonly on: boolean;
  /** Its level in σ. */
  readonly level: number;
  readonly color: number;
  readonly opacity: number;
  readonly wireframe: boolean;
  /** The server's statistics of its values (the header's), for its histogram's axis. */
  readonly stats?: { readonly min: number; readonly max: number; readonly mean: number; readonly sigma: number };
  /**
   * The region read now: its values' counts in `config.volume.histogramBins` bins over `stats`' min to max (the axis);
   * none before the first region arrives. A new region, a new histogram (`plugin.models.densityRegions` moves).
   */
  readonly histogram?: readonly number[];
}

/** `volume.get-streaming`: a structure's density streaming, on or off, and whether it is offered (EC-119). */
export interface StreamingState {
  readonly structure: Ref;
  /** The engine judges the structure may have a map (one model, an entry id): the Density row is offered. */
  readonly offered: boolean;
  /** Its `density` node, while streaming is on. */
  readonly ref?: Ref;
  readonly on: boolean;
  /** `failed`: nothing of it could be read (`message`); `waiting`: on, no data arrived yet. */
  readonly state: 'off' | 'waiting' | 'on' | 'failed';
  /** While `waiting`: its first region is on its way (else nothing is asked for: no focus, hidden). */
  readonly reading?: true;
  /** Why it failed; while `on`: why the region asked for last could not be read (the one before is drawn). */
  readonly message?: string;
  /** `x-ray` or `em`, the entry's id and the server. */
  readonly kind?: string;
  readonly entry?: string;
  readonly server?: string;
  readonly view?: NonNullable<SetStreamingArgs['view']> | 'off';
  readonly radius?: number;
  readonly detail?: number;
  /** The static box's corners (`box`). */
  readonly box?: { readonly min: readonly number[]; readonly max: readonly number[] };
  /** Around the camera, the least detail inside the region. */
  readonly dynamicDetail?: number;
  /** `auto`'s detail around a selection. */
  readonly selectionDetail?: number;
  /** The server's detail levels' words, by index. */
  readonly details: readonly string[];
  readonly channels: readonly StreamingChannel[];
}

/**
 * `data.load-volume`: exactly one source (EC-244): a map by `{ source, id }` (`config.data.volume.sources`), a URL,
 * a file or data.
 */
export interface LoadVolumeArgs {
  /**
   * With `id`, v5's sources: `pdb-xray` (PDBe's map files, the default), `pdb-emd-ds` and `pdb-xray-ds` (the density
   * servers), or `emdb` (its map files); `emd-ds` and `xray` are accepted for the last two servers.
   */
  readonly source?: 'pdb-xray' | 'pdb-emd-ds' | 'pdb-xray-ds' | 'emdb' | 'emd-ds' | 'xray' | (string & {});
  readonly id?: string;
  /** The server (`pdbe`, `rcsb`); default `config.data.providers.pdb` where the source has it, else its first. */
  readonly provider?: string;
  /** `pdb-xray`'s map: `2fofc` (default) or `fofc`. */
  readonly type?: '2fofc' | 'fofc' | (string & {});
  /** A density server's detail, 0 to 6; default 3. */
  readonly detail?: number;
  readonly url?: string;
  readonly file?: LoadFile;
  readonly data?: string | Uint8Array;
  /** A format id; default `auto`. */
  readonly format?: string;
  readonly binary?: boolean | 'auto';
  /** Default `config.data.volume.isoLevel` (1.5 σ). */
  readonly isoLevel?: IsoLevel;
  /** `auto`: a file past `config.data.volume.maxBytes` is refused (EC-352); `whole` reads it anyway. */
  readonly mode?: 'auto' | 'whole';
  /** Which volume of a multi-volume file (0-based); default each. */
  readonly entry?: number;
  readonly label?: string;
  readonly copy?: boolean;
}

export interface SetStreamingArgs {
  readonly structure: Ref;
  /** The Density row's eye; default on. */
  readonly on?: boolean;
  /** v5's views: `box` a static box (`box`'s corners; default the structure's bounds). */
  readonly view?: 'auto' | 'selection' | 'camera-target' | 'cell' | 'box';
  /**
   * Å around the selection (`auto`, `selection`; default `config.volume.streaming.radius`); around the camera's target,
   * v5's fraction of the field of view (0 to 1, default 0.5).
   */
  readonly radius?: number;
  /** The server's detail level; default `config.volume.streaming.detail`. */
  readonly detail?: number;
  /** v5's static box by its corners (`bottomLeft`, `topRight`, Å): the view becomes `box`. */
  readonly box?: { readonly min: readonly number[]; readonly max: readonly number[] };
  /** Around the camera: the least detail inside the region (v5's `dynamicDetailLevel`, default 0). */
  readonly dynamicDetail?: number;
  /** `auto`: the detail around a selection (v5's `selectionDetailLevel`, default 6, the server's highest at most). */
  readonly selectionDetail?: number;
  readonly channels?: StreamChannels;
  /** Fetch again after a failure. */
  readonly retry?: boolean;
}

export interface SetVolumeRepresentationArgs {
  readonly ref: Ref;
  readonly type?: VolumeReprType;
  readonly params?: object;
  /** A param's path in the representation's params (`type.params.alpha`, `colorTheme.name`), set to `value`. */
  readonly path?: string;
  readonly value?: unknown;
}

declare module '../../values/types.js' {
  interface StructValues {
    /** In σ from the mean; `{ unit: 'absolute' }`: in the map's own units. */
    isovalue: { value: number; takes: number; options: { readonly unit?: LevelUnit } };
  }
}

declare module '../../commands/types.js' {
  interface StructModels {
    /** Each map with its statistics and histogram (plugin › Volumes). */
    readonly volumes: ReadonlyState<readonly VolumeInfo[]>;
    /**
     * By structure, the regions its density stream has read (a count that moves as each arrives, plugin › Volumes ›
     * Streaming): what a Density view reads `volume.get-streaming` again on, for the region's histogram.
     */
    readonly densityRegions: ReadonlyState<ReadonlyMap<Ref, number>>;
    /**
     * Each structure's density streaming, committed ⊕ pending (plugin › Volumes › Streaming, › Models › Overlay): what
     * `volume.get-streaming` returns; `edit` a channel field's transaction, `committed` the engine's value.
     */
    readonly density: DensityStreams;
  }
}

declare module '../../commands/table.js' {
  interface StructCommandTable {
    'data.load-volume': Cmd<LoadVolumeArgs, LoadResult>;
    'volume.add-representation': Cmd<{ volume: Ref; type: VolumeReprType; params?: object }, { ref: Ref }>;
    /**
     * A type change keeps what carries over; `path` and `value` set one param as `representation.update` does (an
     * inspector's form).
     */
    'volume.set-representation': Cmd<SetVolumeRepresentationArgs>;
    /** A volume (each of its iso levels) or one representation. */
    'volume.set-isovalue': Cmd<{ ref: Ref; value: number; unit: 'sigma' | 'absolute' }>;
    'volume.set-visibility': Cmd<{ ref: Ref; visible: boolean }>;
    'volume.remove': Cmd<{ ref: Ref }>;
    /** The Density row's eye is `{ on }`; `retry` fetches again after a failure. */
    'volume.set-streaming': Cmd<SetStreamingArgs>;
    /** v5's Boxify: the box around the selection made permanent (the streaming's view becomes `box`). */
    'volume.boxify-streaming': Cmd<{ structure: Ref }>;
    /** A volume's representations colored by another volume's values; `null` back to their own colors. */
    'volume.color-from': Cmd<{ ref: Ref; source: Ref | null }>;
    'volume.transform': Cmd<{ ref: Ref; matrix: Mat4Input }>;
    'volume.list': Cmd<NoArgs, readonly { ref: Ref; label: string }[]>;
    /** A structure's density streaming (a read): the Density row and its form. */
    'volume.get-streaming': Cmd<{ structure: Ref }, StreamingState>;
  }
}

/** The commands' types in the engine's words. */
export const EngineReprTypes: Readonly<Record<VolumeReprType, string>> = {
  isosurface: 'isosurface',
  'direct-volume': 'direct-volume',
  slice: 'slice',
  dots: 'dot',
  segments: 'segment',
};
const ReprTypes = Object.keys(EngineReprTypes) as VolumeReprType[];

/** What a run does: loaded at the first run. */
const runs = lazyChunk(() => import('./run.js'));
export type VolumeRuns = Awaited<ReturnType<typeof runs>>;

type Refusal = { message: string; code: string; field: string; allowed?: readonly string[] } | undefined;
const checks = <A>(fn: (args: A) => Refusal) => fn as unknown as NonNullable<StructCommand['check']>;

/** `struct.data.source`: exactly one source (EC-244). */
function loadSourceProblem(args: LoadVolumeArgs): Refusal {
  const given = (['id', 'url', 'file', 'data'] as const).filter((k) => args[k] !== undefined && args[k] !== '');
  if (given.length === 1) return undefined;
  const problem = given.length ? `one source, not ${given.join(' and ')}` : 'an id, a URL, a file or data';
  return {
    message: codeMessage('struct.data.source', { problem }),
    code: 'struct.data.source',
    field: given[1] ?? 'id',
  };
}

/** A level is a number of something: a bare one would be read by what draws it, far from who wrote it. */
function isoLevelProblem(level: unknown): Refusal {
  if (level === undefined) return undefined;
  const { value, unit } = (level ?? {}) as Partial<IsoLevel>;
  if (Number.isFinite(value) && (unit === 'sigma' || unit === 'absolute')) return undefined;
  const code = 'struct.volume.iso-level';
  const written = typeof level === 'number' && Number.isFinite(level) ? level : 1.5;
  return { message: codeMessage(code, { written }), code, field: 'isoLevel' };
}

const commit = { category: 'Volume', effect: 'commit' as const };
const refParam = () => ({ ref: PD.Text('') });
const isoParam = () => PD.Value<IsoLevel>({ value: 1.5, unit: 'sigma' });

/** A command whose run is the chunk's `name`. */
function lazily<A extends object, R>(
  ctx: StructFeatureContext,
  def: Omit<StructCommand<A, R>, 'run'>,
  pick: (
    m: VolumeRuns,
  ) => (ctx: StructFeatureContext, args: A, signal: AbortSignal, options: object) => Promise<object>,
): StructCommand<A, R> {
  return {
    ...def,
    run: async (args, _c, signal, options) => (await pick(await runs())(ctx, args, signal, options)) as never,
  };
}

/** `data.load-volume`'s entry params by the source and server given (v5's `DownloadDensity`, flat). */
function densityParams(config: StructFeatureContext['config'], v: Readonly<Record<string, unknown>>) {
  const sources = config.data.volume.sources;
  const ids = Object.keys(sources);
  const given = typeof v.source === 'string' ? volumeSourceId(v.source) : undefined;
  const sourceId =
    given && Object.hasOwn(sources, given) ? given : Object.hasOwn(sources, 'pdb-xray') ? 'pdb-xray' : ids[0];
  const source = sources[sourceId] ?? sources[ids[0]];
  const servers = entryServers(source);
  const named = typeof v.provider === 'string' && v.provider ? v.provider : undefined;
  const server = servers[serverOf(servers, named, config.data.providers.pdb) ?? ''];
  const options = ids.map((k): [string, string] => [k, sources[k].label]);
  const known = (given: unknown, list: readonly string[]) => given === undefined || list.includes(given as string);
  const choice = server?.choice;
  return {
    source: optional(
      // an alias (`xray`) or an unknown source is the check's to resolve or refuse
      known(v.source, ids)
        ? PD.Select(Object.hasOwn(sources, 'pdb-xray') ? 'pdb-xray' : ids[0], options, { label: 'Source' })
        : PD.Text(''),
    ),
    id: optional(PD.Text(source?.id?.example ?? '', { label: source?.id?.label ?? 'Id' })),
    provider: optional(
      hasServerChoice(servers) && known(named, Object.keys(servers))
        ? PD.Select(
            serverOf(servers, undefined, config.data.providers.pdb) ?? '',
            Object.entries(servers).map(([k, s]): [string, string] => [k, s.label]),
            { label: 'Server' },
          )
        : PD.Text('', { isHidden: !hasServerChoice(servers) }),
    ),
    ...(choice
      ? {
          [choice.arg]: optional(
            PD.Select(
              choice.default,
              Object.entries(choice.files).map(([k, f]): [string, string] => [k, f.label ?? k]),
              { label: choice.label },
            ),
          ),
        }
      : {}),
    ...(Object.values(servers).some((s) => s.file?.url.includes('{detail}'))
      ? { detail: optional(PD.Numeric(3, { min: 0, max: 6, step: 1 }, { label: 'Detail' })) }
      : {}),
  };
}

export function volumeCommands(ctx: StructFeatureContext): StructCommand[] {
  const { config } = ctx;
  return [
    lazily<LoadVolumeArgs, LoadResult>(
      ctx,
      {
        id: 'data.load-volume',
        loads: (args) => loadSubject(args, ctx.config),
        before: async (args, c, signal, options) =>
          (await runs()).beforeLoad(ctx, args, { signal, options, ...(c.assets ? { assets: c.assets } : {}) }),
        title: 'Load density',
        description: "An entry's map, or EMDB",
        icon: 'volume',
        alias: ['map', 'emdb'],
        // after the structure loads while nothing is loaded (plugin › Commands, Priority and aliases)
        priority: whileNothingLoaded(10),
        // the few a person sets inline (a map's type, a server's choice), the rest under Options (commands §2.2)
        primary: ['source', 'id', 'type'],
        category: 'Data',
        effect: 'commit',
        reshapesScene: true,
        // v5's `DownloadDensity`, flat: the source, the id, the server, its choice and the detail (plugin › Loading)
        params: (_c, v) => ({
          ...densityParams(config, v),
          url: optional(PD.Text('')),
          file: optional(PD.Value<LoadFile>({ name: '', bytes: new Uint8Array(0) })),
          data: optional(PD.Value<string | Uint8Array>('')),
          format: optional(PD.Text('auto')),
          binary: optional(PD.Value<boolean | 'auto'>('auto')),
          isoLevel: optional(isoParam()),
          mode: optional(
            PD.Select<'auto' | 'whole'>(
              'auto',
              [
                ['auto', 'Refuse a map past the size limit'],
                ['whole', 'Read it whole'],
              ],
              { label: 'Large maps' },
            ),
          ),
          entry: optional(PD.Numeric(0, { min: 0, step: 1 })),
          label: optional(PD.Text('')),
          copy: optional(PD.Boolean(false)),
        }),
        reshapes: ['source', 'provider'],
        check: checks<LoadVolumeArgs>((args) => {
          const problem = loadSourceProblem(args) ?? isoLevelProblem(args.isoLevel);
          if (problem || args.id === undefined) return problem;
          const sources = config.data.volume.sources;
          // v5's default; the plugin's earlier ids accepted (`VolumeSourceAliases`)
          const source = volumeSourceId(args.source ?? 'pdb-xray');
          if (!Object.hasOwn(sources, source)) {
            const code = 'struct.data.unknown-source';
            const known = Object.keys(sources);
            return {
              message: codeMessage(code, { source, known: known.join(', ') }),
              code,
              field: 'source',
              allowed: known,
            };
          }
          const servers = entryServers(sources[source]);
          if (args.provider && hasServerChoice(servers) && !Object.hasOwn(servers, args.provider)) {
            const code = 'struct.data.unknown-provider';
            const known = Object.keys(servers);
            const message = codeMessage(code, { provider: args.provider, known: known.join(', ') });
            return { message, code, field: 'provider', allowed: known };
          }
          return undefined;
        }),
      },
      (m) => m.loadVolume,
    ),
    lazily<{ volume: Ref; type: VolumeReprType; params?: object }, { ref: Ref }>(
      ctx,
      {
        ...commit,
        id: 'volume.add-representation',
        title: 'Add volume representation',
        reshapesScene: true,
        params: () => ({
          volume: PD.Text(''),
          type: PD.Select<VolumeReprType>('isosurface', PD.arrayToOptions(ReprTypes)),
          params: optional(PD.Value<object>({})),
        }),
      },
      (m) => m.addRepresentation,
    ),
    lazily<SetVolumeRepresentationArgs, void>(
      ctx,
      {
        ...commit,
        id: 'volume.set-representation',
        title: 'Set volume representation',
        // a slider's drag (a gesture) is one step
        coalesce: 'volume.set-representation',
        params: () => ({
          ...refParam(),
          type: optional(PD.Select<VolumeReprType>('isosurface', PD.arrayToOptions(ReprTypes))),
          params: optional(PD.Value<object>({})),
          path: optional(PD.Text('')),
          value: optional(PD.Value<unknown>(undefined)),
        }),
      },
      (m) => m.setRepresentation,
    ),
    lazily<{ ref: Ref; value: number; unit: 'sigma' | 'absolute' }, void>(
      ctx,
      {
        ...commit,
        id: 'volume.set-isovalue',
        title: 'Set iso level',
        coalesce: 'volume.set-isovalue',
        params: () => ({
          ...refParam(),
          value: PD.Numeric(1.5),
          unit: PD.Select<'sigma' | 'absolute'>('sigma', PD.arrayToOptions(['sigma', 'absolute'] as const)),
        }),
      },
      (m) => m.setIsoValue,
    ),
    lazily<{ ref: Ref; visible: boolean }, void>(
      ctx,
      {
        ...commit,
        id: 'volume.set-visibility',
        title: 'Show or hide a volume',
        params: () => ({ ...refParam(), visible: PD.Boolean(true) }),
      },
      (m) => m.setVisibility,
    ),
    lazily<{ ref: Ref }, void>(
      ctx,
      { ...commit, id: 'volume.remove', title: 'Remove volume', reshapesScene: true, params: refParam },
      (m) => m.remove,
    ),
    lazily<SetStreamingArgs, void>(
      ctx,
      {
        ...commit,
        id: 'volume.set-streaming',
        title: 'Density streaming',
        check: checks<SetStreamingArgs>((args) => {
          const b = args.box as SetStreamingArgs['box'] | null;
          if (b === undefined) return undefined;
          // corners sent with another view would be dropped: said, never ignored
          if (args.view !== undefined && args.view !== 'box') {
            const code = 'struct.volume.box-view';
            return { message: codeMessage(code, { view: args.view }), code, field: 'box' };
          }
          const corner = (c: unknown) =>
            Array.isArray(c) && c.length === 3 && c.every((x) => typeof x === 'number' && Number.isFinite(x));
          // a box has a size: each side of the first corner below the second's
          if (b && corner(b.min) && corner(b.max) && b.min.every((x, i) => x < b.max[i])) return undefined;
          const code = 'struct.volume.bad-box';
          return { message: codeMessage(code), code, field: 'box' };
        }),
        // a channel's drag is one step (a transaction's sends carry one gesture, plugin › History)
        coalesce: 'volume.set-streaming',
        reshapesScene: true,
        // the headers read before the lane, the region after it
        before: async (args, c, signal, options) =>
          args.on === false ? undefined : (await runs()).beforeStreaming(ctx, args, c.assets, signal, options),
        params: () => ({
          structure: PD.Text(''),
          on: optional(PD.Boolean(true)),
          view: optional(
            PD.Select<NonNullable<SetStreamingArgs['view']>>(
              'auto',
              PD.arrayToOptions(['auto', 'selection', 'camera-target', 'cell', 'box'] as const),
            ),
          ),
          radius: optional(PD.Numeric(5, { min: 0, max: 50 })),
          detail: optional(PD.Numeric(3, { min: 0, step: 1 })),
          box: optional(
            PD.Value<{ min: readonly number[]; max: readonly number[] }>({ min: [0, 0, 0], max: [0, 0, 0] }),
          ),
          dynamicDetail: optional(PD.Numeric(0, { min: 0, step: 1 })),
          selectionDetail: optional(PD.Numeric(6, { min: 0, step: 1 })),
          channels: optional(PD.Value<StreamChannels>({})),
          retry: optional(PD.Boolean(false)),
        }),
      },
      (m) => m.setStreaming,
    ),
    lazily<{ structure: Ref }, void>(
      ctx,
      {
        ...commit,
        id: 'volume.boxify-streaming',
        title: 'Make the density box permanent',
        params: () => ({ structure: PD.Text('') }),
      },
      (m) => m.boxifyStreaming,
    ),
    lazily<{ ref: Ref; source: Ref | null }, void>(
      ctx,
      {
        ...commit,
        id: 'volume.color-from',
        title: 'Color from another volume',
        params: () => ({ ...refParam(), source: PD.Value<Ref | null>(null) }),
      },
      (m) => m.colorFrom,
    ),
    lazily<{ ref: Ref; matrix: Mat4Input }, void>(
      ctx,
      {
        ...commit,
        id: 'volume.transform',
        title: 'Transform volume',
        params: () => ({
          ...refParam(),
          matrix: PD.Value<Mat4Input>([1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]),
        }),
      },
      (m) => m.transform,
    ),
    {
      id: 'volume.get-streaming',
      title: 'Density streaming state',
      category: 'Volume',
      effect: 'read',
      safe: true,
      record: false,
      params: () => ({ structure: PD.Text('') }),
      async run(args) {
        const { scene } = ctx.models;
        const there = scene.get(args.structure) !== undefined;
        const { getStreaming } = await runs();
        // gone while the code loaded (a scene cleared as its row asked): nothing of it streams, and nothing failed
        if (there && !scene.get(args.structure)) {
          const { structure } = args;
          const gone = { structure, offered: false, on: false, state: 'off', details: [], channels: [] } as const;
          return { changed: false, data: gone };
        }
        return getStreaming(ctx, args);
      },
    } satisfies StructCommand<{ structure: Ref }, StreamingState>,
    {
      id: 'volume.list',
      title: 'Volumes',
      category: 'Volume',
      effect: 'read',
      safe: true,
      async run() {
        const data = ctx.models.volumes.value.map((v) => ({ ref: v.ref, label: v.label }));
        return { data, message: data.length === 1 ? '1 volume' : `${data.length} volumes` };
      },
    } satisfies StructCommand<NoArgs, readonly { ref: Ref; label: string }[]>,
  ];
}

const Parts = new WeakMap<
  object,
  { model: VolumesModel; streams: StreamingScopes; regions: DensityRegionsModel; density: DensityStreams }
>();

/** The streams' read scopes of the plugin whose config this is (the runs bind and read them). */
export function streamsOf(config: object): StreamingScopes | undefined {
  return Parts.get(config)?.streams;
}

/** `models.density` of the plugin whose config this is (the runs commit their reads to it). */
export function densityOf(config: object): DensityStreams | undefined {
  return Parts.get(config)?.density;
}

export const Volume: StructFeature = {
  id: 'volume',
  title: 'Volumes',
  depends: ['data-loads', 'scene'],
  // the ops and a stream's cells; a map's reader lists its own (plugin › Session › Data)
  session: { transformers: [...transformersOf(VolumeOps), ...StreamingCells] },
  models(ctx) {
    const model = new VolumesModel(ctx.engine, ctx.config.volume.histogramBins);
    const streams = new StreamingScopes(
      ctx.engine,
      () => securityPartOf(ctx.config),
      () => readScopeOf(ctx.runs.scope()),
    );
    const regions = new DensityRegionsModel(ctx.engine);
    const density = new DensityStreams(ctx.commands.transactions, () => ctx.commands);
    Parts.set(ctx.config, { model, streams, regions, density });
    return { volumes: model.state, densityRegions: regions.state, density };
  },
  commands: volumeCommands,
  values: volumeWords,
  init(ctx) {
    const { model, streams, regions, density } = Parts.get(ctx.config)!;
    // streamed density's nodes (plugin › Volumes › Streaming)
    regions.behavior = StreamingTransformers.behavior;
    // a region that failed updates no node
    regions.onFailed = () => density._invalidate();
    const scene = ctx.models.scene as StructSceneModel;
    const kinds = [scene.registerKind(DensityKind), scene.registerKind(DensityChannelKind)];
    // the readers, representations, themes and transforms registered with the engine; the format list read again. The
    // rows' summaries: a representation's level and color, a map's voxel size
    model.summaries = Summaries;
    const unregister = VolumeEngineEntries.map((entry) => ctx.engine.register(entry));
    // streaming around the camera reads the camera model (the camera feature's, when composed), never the canvas
    const camera = (ctx.models as Partial<StructModels>).camera;
    const canvasCamera = camera
      ? streamOverCamera(ctx.engine, camera, () => ctx.views.value[0]?.size.value ?? ctx.config.camera.headlessSize)
      : undefined;
    formatsOf(ctx.config)?.refresh();
    const sub = ctx.engineData.subscribe((change) => {
      model.update(change);
      streams.update(change);
      regions.update(change);
      // a removed structure's entry goes; Undo, a restore: the streams read again (a run's own reads commit as they end)
      density._prune(change.removed);
      density._invalidate();
    });
    return () => {
      sub.unsubscribe();
      // a stream's reads in flight end, its queued ones are refused: nothing reads after the plugin
      streams.dispose();
      canvasCamera?.();
      for (const u of unregister) u();
      formatsOf(ctx.config)?.refresh();
      model.dispose();
      regions.dispose();
      for (const off of kinds) off();
      Parts.delete(ctx.config);
    };
  },
};
