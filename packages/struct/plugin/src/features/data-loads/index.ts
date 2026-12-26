/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `data-loads` feature (plugin › Loading): the `data.load-*` commands, `plugin.models.formats` (the format
// registry) and `plugin.models.loadActions` (Home's wells). Every load is a commit run: one step, its checkpoint
// restored on a failure (EC-51), its reads judged by its run's origin; what it composes (a preset, a session, a
// MolViewSpec) joins its group. A load that made something emits `loaded`. What a load runs is `load/runs.ts` and
// the pipeline, loaded at the first load: here only the commands' declarations and their checks.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Asset } from '@molstar/core/util/assets';
import { PluginStateObject as SO } from '@molstar/engine/state/objects';
import type { Cmd } from '../../commands/table.js';
import { whileNothingLoaded } from '../../commands/adapter.js';
import type { PreparedRun, StructCommand } from '../../commands/types.js';
import { LoadFormats } from '../../load/formats.js';
import { lazyChunk } from '../../load/made.js';
import { DefaultDataFormat, FormatRegistry } from '../../load/registry.js';
import type { AheadRun } from '../../load/ahead.js';
import type { LoadHost } from '../../load/runs.js';
import { loadSubject } from '../../load/subject.js';
import type {
  DownloadArgs,
  DownloadResult,
  LoadAction,
  LoadDataArgs,
  LoadEntryArgs,
  LoadFilesArgs,
  LoadFilesResult,
  LoadResult,
  LoadTrajectoryArgs,
  LoadUrlArgs,
  AddTrajectoryArgs,
  RegisteredFormat,
  TrajectorySource,
} from '../../load/types.js';
import { entryServers, hasServerChoice } from '../../load/entries.js';
import { optional } from '../../models/scene-edit.js';
import { codeMessage } from '../../reporting/codes.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { loadRows } from './menu-rows.js';
import {
  choice,
  downloadParams,
  entryParams,
  formatParam,
  structureParams,
  trajectoryParams,
  urlFormatParam,
} from './params.js';
import { redactText } from '../../security/text.js';

/** What a load runs: loaded at the first load. */
const runs = lazyChunk(() => import('../../load/runs.js'));
const ahead = lazyChunk(() => import('../../load/ahead.js'));

declare module '../../commands/types.js' {
  interface StructModels {
    /** What the plugin reads now (plugin › Loading › Formats). */
    readonly formats: ReadonlyState<readonly RegisteredFormat[]>;
    /** The load actions Home draws as wells (plugin › Loading › Actions). */
    readonly loadActions: ReadonlyState<readonly LoadAction[]>;
  }
}

declare module '../../commands/table.js' {
  interface StructCommandTable {
    'data.load-entry': Cmd<LoadEntryArgs, LoadResult>;
    'data.load-url': Cmd<LoadUrlArgs, LoadResult>;
    'data.load-data': Cmd<LoadDataArgs, LoadResult>;
    /** v5's `Download`: a URL's data node, nothing read from it. */
    'data.download': Cmd<DownloadArgs, DownloadResult>;
    /** The one files dispatcher (sessions, MolViewSpec, data). */
    'data.load-files': Cmd<LoadFilesArgs, LoadFilesResult>;
    'data.load-trajectory': Cmd<LoadTrajectoryArgs, LoadResult>;
    /** v5's `AddTrajectory`: a model or topology and coordinates the tree has, by their refs, as a trajectory. */
    'data.add-trajectory': Cmd<AddTrajectoryArgs, LoadResult>;
    /** An engine action of the load-action registry, by its id or name. */
    'data.run-action': Cmd<{ action: string; params?: object }, LoadResult>;
  }
}

const action = (command: string, title: string, description: string, order: number): LoadAction => ({
  command,
  title,
  description,
  order,
});

/** The built-in load actions, in Home's order; each listed when its command is composed (plugin › Loading › Actions). */
export const BuiltInLoadActions: readonly LoadAction[] = [
  action(
    'data.load-entry',
    'Load structure',
    'From PDB, PDB-IHM, SWISS-MODEL, AlphaFold DB, Model Archive or PubChem',
    10,
  ),
  action('data.load-files', 'Open files', 'Structures, sessions, MolViewSpec and more', 20),
  action('data.load-volume', 'Load density', "An entry's map, or EMDB", 30),
  action('data.load-url', 'Load file', 'Open a structure, density or session from an address', 40),
  action('data.load-trajectory', 'Load trajectory', 'A model and its coordinates', 50),
  // v5's names, but this one is "Load data": Load file opens what it reads, this keeps the bytes (v5's `Download`
  // transformer at the tree's root); pasted data is its own well
  action('data.download', 'Load data', 'Raw text or bytes from an address, as a data node to build on', 60),
  action('data.load-data', 'Paste data', 'Text or base64 data with its format', 70),
];

const DataLoad = { category: 'Data', effect: 'commit' as const, reshapesScene: true };

/** A built-in load action's description: the command's own, as Home's well says it (one wording). */
const describe = (id: string) => BuiltInLoadActions.find((a) => a.command === id)!.description;

/** A format's read params (a particle list's source form): the loads of a file, a URL or data take them. */
const readParams = () => ({ params: optional(PD.Value<object>({})) });

type Refusal = { message: string; code: string; field: string; allowed?: readonly string[] } | undefined;

/** A `check` over a command's own args (ui's is over a record). */
const checks = <A>(fn: (args: A) => Refusal) => fn as unknown as NonNullable<StructCommand['check']>;

/** `struct.data.source`: a load takes exactly one source (EC-244). */
function sourceProblem(field: string, problem: string): Refusal {
  return { message: codeMessage('struct.data.source', { problem }), code: 'struct.data.source', field };
}

/** A URL param's text: a run gets its value as text from code, as an `Asset.Url` from a form and from its default. */
const urlText = (url: string | Asset.Url | undefined): string | undefined =>
  typeof url === 'object' && url !== null ? url.url : url;

/** A load's args with each URL as its text (its own, a trajectory part's), as the runs read them. */
function withUrlText<A extends object>(args: A): A {
  const out = { ...args } as Record<string, unknown>;
  if ('url' in out) out.url = urlText(out.url as string | Asset.Url | undefined);
  for (const part of ['model', 'coordinates', 'box']) {
    const p = out[part] as TrajectorySource | undefined;
    if (p && typeof p === 'object' && 'url' in p) out[part] = { ...p, url: urlText(p.url) };
  }
  return out as A;
}

/** One part of a trajectory: a URL or a file, exactly one. */
function partProblem(name: string, part: TrajectorySource | undefined) {
  const given = part ? [urlText(part.url), part.file].filter((x) => x !== undefined && x !== null && x !== '') : [];
  if (given.length === 1) return undefined;
  return sourceProblem(name, given.length ? `${name}: one source, not url and file` : `${name}: a URL or a file`);
}

/** A load command: its declaration here, its run from `load/runs.ts`, what it reads before the lane `load/ahead.ts`. */
function load<A extends object, R>(
  h: LoadHost,
  def: Omit<StructCommand<A, R>, 'run' | 'category' | 'effect'>,
  run: (
    m: Awaited<ReturnType<typeof runs>>,
  ) => (h: LoadHost, args: A, signal: AbortSignal, o: object) => Promise<object>,
  reads?: (
    m: Awaited<ReturnType<typeof ahead>>,
  ) => (h: LoadHost, args: A, run: AheadRun) => Promise<PreparedRun | undefined>,
): StructCommand<A, R> {
  return {
    ...DataLoad,
    loads: (args) => loadSubject(withUrlText(args), h.ctx.config),
    ...def,
    ...(reads
      ? {
          before: async (args, c, signal, options) => {
            const placements = h.ctx.engine.canvas3d?.camera.placements;
            const run = { signal, options, ...(c.assets ? { assets: c.assets } : {}) };
            const prepared = await reads(await ahead())(h, withUrlText(args), run);
            if (prepared) prepared.placements = placements;
            return prepared;
          },
        }
      : {}),
    run: async (args, _c, signal, options) => (await run(await runs())(h, withUrlText(args), signal, options)) as never,
  };
}

export function dataLoadCommands(ctx: StructFeatureContext, formats: FormatRegistry): StructCommand[] {
  const { config } = ctx;
  const h: LoadHost = { ctx, formats };
  // a session's file shows another scene, as `session.open` does (plugin › Loading › A load under way)
  const isSession = (name: string, format: string | undefined) =>
    (format && format !== 'auto' ? formats.get(format) : formats.detectByName(name))?.category === 'session';
  // the commands' params read the config, the registry, the presets and the engine's bond providers (plugin › Loading ›
  // Params)
  const bonds = () => ctx.engine.bondProviders.getParam(undefined) as PD.Any;
  return [
    load<LoadEntryArgs, LoadResult>(
      h,
      {
        id: 'data.load-entry',
        title: 'Load structure',
        description: describe('data.load-entry'),
        icon: 'structure',
        alias: ['fetch', 'load', 'open', 'download'],
        // loading first while nothing is loaded (plugin › Commands, Priority and aliases)
        priority: whileNothingLoaded(40),
        // the few a person sets inline, the rest under Options (commands §2.2)
        primary: ['source', 'ids'],
        // v5's `DownloadStructure`, flat: its params follow the source and the server (plugin › Loading › Params)
        params: (c, v) => entryParams(c, config, v, bonds()),
        reshapes: ['source', 'provider'],
        check: checks<LoadEntryArgs>((args) => {
          const source = args.source ?? 'pdb';
          const entries = config.data.entries;
          if (!Object.hasOwn(entries, source)) {
            const code = 'struct.data.unknown-source';
            const known = Object.keys(entries);
            const message = codeMessage(code, { source, known: known.join(', ') });
            return { message, code, field: 'source', allowed: known };
          }
          // a provider names one of the source's servers, never a silent fallback
          const servers = entryServers(entries[source]);
          if (args.provider && hasServerChoice(servers) && !Object.hasOwn(servers, args.provider)) {
            const code = 'struct.data.unknown-provider';
            const known = Object.keys(servers);
            const message = codeMessage(code, { provider: args.provider, known: known.join(', ') });
            return { message, code, field: 'provider', allowed: known };
          }
          const all = (typeof args.ids === 'string' ? [args.ids] : args.ids).flatMap((t) => t.split(/[\s,;]+/));
          const ids = all.filter(Boolean);
          if (!ids.length) return sourceProblem('ids', 'no ids to load');
          // an id never changes the template's path, query or host (letters, digits, `_`, `.`, `-`; never `..`)
          const bad = ids.find((id) => !/^[A-Za-z0-9_.-]+$/.test(id) || id.includes('..'));
          if (bad === undefined) return undefined;
          return { message: codeMessage('struct.data.bad-id', { id: bad }), code: 'struct.data.bad-id', field: 'ids' };
        }),
      },
      (m) => m.runEntry,
      (m) => m.entryAhead,
    ),
    load<LoadUrlArgs, LoadResult>(
      h,
      {
        id: 'data.load-url',
        replacesScene: (args) => !!args.url && isSession(urlText(args.url)!.split(/[?#]/)[0], args.format),
        title: 'Load file',
        description: describe('data.load-url'),
        icon: 'link',
        alias: ['url'],
        priority: whileNothingLoaded(20),
        primary: ['url', 'format'],
        // v5's `DownloadFile` and `DownloadStructure`'s URL source: its URL, format, `isBinary` (`binary`, false the
        // default, `auto` an added option: detection) and `visuals`
        params: (c, v) => ({
          url: PD.Url('', { label: 'URL', isRequired: true }),
          format: optional(urlFormatParam(formats, v.format)),
          binary: optional(
            choice(
              v.binary,
              PD.Select<boolean | 'auto'>(
                false,
                [
                  [false, 'No'],
                  [true, 'Yes'],
                  ['auto', 'Auto'],
                ],
                { label: 'Is Binary' },
              ),
            ),
          ),
          ...structureParams(c, config.presets.defaultRepresentation, v, bonds()),
          ...readParams(),
        }),
        reshapes: ['preset', 'hierarchy', 'format'],
        check: checks<LoadUrlArgs>((args) => (urlText(args.url) ? undefined : sourceProblem('url', 'a URL to load'))),
      },
      (m) => m.runUrl,
      (m) => m.urlAhead,
    ),
    load<LoadDataArgs, LoadResult>(
      h,
      {
        id: 'data.load-data',
        title: 'Paste data',
        description: describe('data.load-data'),
        primary: ['data', 'format'],
        params: (c, v) => ({
          data:
            typeof v.data === 'string' || v.data === undefined
              ? PD.Text('', { label: 'Data', multiline: true, description: 'Text, or base64 for a binary format.' })
              : PD.Value<string | Uint8Array>(''),
          // optional, so that the run knows whether it was given
          format: optional(formatParam(formats, v.format, DefaultDataFormat)),
          binary: optional(
            PD.Boolean(false, { label: 'Base64', description: 'The data is base64 text of a binary file.' }),
          ),
          ...structureParams(c, config.presets.defaultRepresentation, v, bonds()),
          ...readParams(),
        }),
        reshapes: ['preset', 'hierarchy', 'format', 'data'],
        check: checks<LoadDataArgs>((args) => (args.data.length ? undefined : sourceProblem('data', 'data to load'))),
      },
      (m) => m.runData,
    ),
    load<DownloadArgs, DownloadResult>(
      h,
      {
        id: 'data.download',
        title: 'Load data',
        description: describe('data.download'),
        primary: ['url'],
        // v5's `Download` transformer at the tree's root: url, label, isBinary, asResponse, decompress
        params: () => downloadParams(),
        check: checks<DownloadArgs>((args) =>
          urlText(args.url) ? undefined : sourceProblem('url', 'a URL to download'),
        ),
      },
      (m) => m.runDownload,
      (m) => m.downloadAhead,
    ),
    load<LoadFilesArgs, LoadFilesResult>(
      h,
      {
        id: 'data.load-files',
        replacesScene: (args) => !!args.files?.some((f) => isSession(f.name, args.format)),
        title: 'Open files',
        description: describe('data.load-files'),
        icon: 'folder-open',
        alias: ['upload'],
        priority: whileNothingLoaded(30),
        primary: ['format'],
        // v5's `OpenFiles`: its `format` (auto or one) and `visuals`
        params: (c, v) => ({
          files: PD.Value<LoadFilesArgs['files']>([], { label: 'Files' }),
          format: optional(formatParam(formats, v.format)),
          ...structureParams(c, config.presets.defaultRepresentation, v, bonds()),
          ...readParams(),
        }),
        reshapes: ['preset', 'hierarchy', 'format'],
        check: checks<LoadFilesArgs>((args) =>
          args.files.length ? undefined : sourceProblem('files', 'files to open'),
        ),
      },
      (m) => m.runFiles,
    ),
    load<LoadTrajectoryArgs, LoadResult>(
      h,
      {
        id: 'data.load-trajectory',
        title: 'Load trajectory',
        description: describe('data.load-trajectory'),
        // v5's `LoadTrajectory`: a model (URL, format, binary) and coordinates (URL, format), or files
        // (plugin › Loading › Params)
        params: () => trajectoryParams(formats),
        check: checks<LoadTrajectoryArgs>(
          (args) =>
            partProblem('model', args.model) ??
            partProblem('coordinates', args.coordinates) ??
            (args.box ? partProblem('box', args.box) : undefined),
        ),
      },
      (m) => m.runTrajectory,
      (m) => m.trajectoryAhead,
    ),
    load<AddTrajectoryArgs, LoadResult>(
      h,
      {
        id: 'data.add-trajectory',
        // (of what is there: an edit)
        loads: () => undefined,
        title: 'Add trajectory',
        description: 'A trajectory from a model or topology and coordinates already loaded',
        // v5's `AddTrajectory`: the tree's models and topologies, its coordinates, by label (read when the form is made)
        params: () => addTrajectoryParams(ctx),
      },
      (m) => m.runAddTrajectory,
    ),
    load<{ action: string; params?: object }, LoadResult>(
      h,
      {
        id: 'data.run-action',
        // (whatever it does, it does in the lane)
        loads: () => undefined,
        title: 'Run a load action',
        params: () => ({ action: PD.Text(''), params: optional(PD.Value<object>({})) }),
      },
      (m) => m.runAction,
    ),
  ];
}

/** The registry's sources: the engine's readers, the composed parts' formats (an eager extension's too), the lazy stubs'. */
function formatRegistry(ctx: StructFeatureContext) {
  return new FormatRegistry({
    engine: ctx.engine.dataFormats,
    features: ctx.parts.filter((f) => f.formats?.length).map((f) => ({ owner: f.id, formats: f.formats! })),
    lazy: ctx.lazy.filter((l) => l.stub.formats?.length).map((l) => ({ owner: l.id, formats: l.stub.formats! })),
  });
}

/** The load actions: the built-ins whose command is composed, then the parts' in composition order. */
function loadActionsOf(ctx: StructFeatureContext): LoadAction[] {
  const has = (id: string) => ctx.commands.commands.value.some((c) => c.id === id);
  return [...BuiltInLoadActions, ...ctx.parts.flatMap((f) => f.loadActions ?? [])].filter((a) => has(a.command));
}

/** Each plugin's registry and actions, by its composed config (made by `models`, read by `commands` and `init`). */
const Parts = new WeakMap<object, { formats: FormatRegistry; actions: State<readonly LoadAction[]> }>();

export const DataLoads: StructFeature = {
  id: 'data-loads',
  title: 'Loading',
  depends: ['data', 'scene'],
  models(ctx) {
    const formats = formatRegistry(ctx);
    const actions = new State<readonly LoadAction[]>([]);
    Parts.set(ctx.config, { formats, actions });
    return { formats: formats.formats, loadActions: actions.asReadonly };
  },
  commands(ctx) {
    return dataLoadCommands(ctx, Parts.get(ctx.config)!.formats);
  },
  menu: {
    rowsOf(text, ctx) {
      const part = Parts.get(ctx.config);
      return part ? loadRows(text, ctx, ctx.config.data.entries, part.formats) : [];
    },
  },
  init(ctx) {
    const part = Parts.get(ctx.config)!;
    // PDB and GRO registered with the engine; the format list read again
    const unregister = LoadFormats.map((entry) => ctx.engine.register(entry));
    part.formats.refresh();
    // the commands are all registered now: the actions whose command is composed
    part.actions.set(loadActionsOf(ctx));
    const sub = ctx.commands.commands.subscribe(() => part.actions.set(loadActionsOf(ctx)));
    return () => {
      for (const u of unregister) u();
      sub.unsubscribe();
      part.formats.dispose();
      Parts.delete(ctx.config);
    };
  },
};

/** The format registry of the plugin whose config this is (what another feature registers readers with refreshes). */
export function formatsOf(config: object): FormatRegistry | undefined {
  return Parts.get(config)?.formats;
}

/** `data.add-trajectory`'s params: v5's `AddTrajectory`'s two selects over what the tree holds now, and a preset. */
function addTrajectoryParams(ctx: StructFeatureContext): PD.Params {
  const cells = [...ctx.engine.state.data.cells.values()];
  const options = (...types: { is(o: unknown): boolean }[]) =>
    cells
      .filter((c) => c.obj && types.some((t) => t.is(c.obj)))
      .map((c): [string, string] => [c.transform.ref, redactText(c.obj!.label)]);
  const models = options(SO.Molecule.Model, SO.Molecule.Topology);
  const coords = options(SO.Molecule.Coordinates);
  return {
    model: PD.Select(models[0]?.[0] ?? '', models, { label: 'Model' }),
    coordinates: PD.Select(coords[0]?.[0] ?? '', coords, { label: 'Coordinates' }),
    label: optional(PD.Text('', { label: 'Label' })),
    preset: optional(PD.Value<string | { id: string; params?: object }>('auto')),
  };
}
