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
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import { lazyChunk } from '../../load/made.js';
import { FormatRegistry } from '../../load/registry.js';
import type { LoadHost } from '../../load/runs.js';
import type {
  LoadAction,
  LoadDataArgs,
  LoadEntryArgs,
  LoadFilesArgs,
  LoadFilesResult,
  LoadResult,
  LoadTrajectoryArgs,
  LoadUrlArgs,
  RegisteredFormat,
  TrajectorySource,
} from '../../load/types.js';
import { optional } from '../../models/scene-edit.js';
import { codeMessage } from '../../reporting/codes.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';

/** What a load runs: loaded at the first load. */
const runs = lazyChunk(() => import('../../load/runs.js'));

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
    /** The one files dispatcher (sessions, MolViewSpec, data). */
    'data.load-files': Cmd<LoadFilesArgs, LoadFilesResult>;
    'data.load-trajectory': Cmd<LoadTrajectoryArgs, LoadResult>;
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
  action('data.load-entry', 'Download structure', 'From PDB, PDB-IHM, AlphaFold DB or Model Archive', 10),
  action('data.load-files', 'Open files', 'Structures, sessions, MolViewSpec and more', 20),
  action('data.load-volume', 'Download density', "An entry's map, or EMDB", 30),
  action('data.load-url', 'Download file', 'A file from an address', 40),
  action('data.load-trajectory', 'Load trajectory', 'A model and its coordinates', 50),
  action('data.load-data', 'Download', 'Text or base64 data with its format', 60),
];

const DataLoad = { category: 'Data', effect: 'commit' as const, reshapesScene: true };

/** The structure options every structure load takes (plugin › Loading). */
const structureParams = () => ({
  label: optional(PD.Text('')),
  hierarchy: optional(PD.Value<string | { id: string; params?: object }>('default')),
  preset: optional(PD.Value<string | { id: string; params?: object }>('auto')),
  assembly: optional(PD.Text('')),
  models: optional(PD.Select<'frames' | 'structures'>('frames', PD.arrayToOptions(['frames', 'structures'] as const))),
  copy: optional(PD.Boolean(false)),
});

/** A format's read params (a particle list's source form): the loads of a file, a URL or data take them. */
const readParams = () => ({ params: optional(PD.Value<object>({})) });

type Refusal = { message: string; code: string; field: string; allowed?: readonly string[] } | undefined;

/** A `check` over a command's own args (ui's is over a record). */
const checks = <A>(fn: (args: A) => Refusal) => fn as unknown as NonNullable<StructCommand['check']>;

/** `struct.data.source`: a load takes exactly one source (EC-244). */
function sourceProblem(field: string, problem: string): Refusal {
  return { message: codeMessage('struct.data.source', { problem }), code: 'struct.data.source', field };
}

/** One part of a trajectory: a URL or a file, exactly one. */
function partProblem(name: string, part: TrajectorySource | undefined) {
  const given = part ? (['url', 'file'] as const).filter((k) => part[k] !== undefined && part[k] !== '') : [];
  if (given.length === 1) return undefined;
  return sourceProblem(name, given.length ? `${name}: one source, not url and file` : `${name}: a URL or a file`);
}

/** A load command: its declaration here, its run from `load/runs.ts`. */
function load<A extends object, R>(
  h: LoadHost,
  def: Omit<StructCommand<A, R>, 'run' | 'category' | 'effect'>,
  run: (
    m: Awaited<ReturnType<typeof runs>>,
  ) => (h: LoadHost, args: A, signal: AbortSignal, o: object) => Promise<object>,
): StructCommand<A, R> {
  return {
    ...DataLoad,
    ...def,
    run: async (args, _c, signal, options) => (await run(await runs())(h, args, signal, options)) as never,
  };
}

export function dataLoadCommands(ctx: StructFeatureContext, formats: FormatRegistry): StructCommand[] {
  const { config } = ctx;
  const h: LoadHost = { ctx, formats };
  return [
    load<LoadEntryArgs, LoadResult>(
      h,
      {
        id: 'data.load-entry',
        title: 'Download structure',
        params: () => ({
          ids: PD.Value<string | readonly string[]>(''),
          source: optional(PD.Text('pdb')),
          provider: optional(PD.Text('')),
          ...structureParams(),
        }),
        check: checks<LoadEntryArgs>((args) => {
          const source = args.source ?? 'pdb';
          const entries = config.data.entries;
          if (!Object.hasOwn(entries, source)) {
            const code = 'struct.data.unknown-source';
            const known = Object.keys(entries);
            const message = codeMessage(code, { source, known: known.join(', ') });
            return { message, code, field: 'source', allowed: known };
          }
          // a provider names one of the source's templates, never a silent fallback
          const urls = entries[source].url;
          const provider = args.provider || config.data.providers.pdb;
          if (typeof urls !== 'string' && !Object.hasOwn(urls, provider)) {
            const code = 'struct.data.unknown-provider';
            const known = Object.keys(urls);
            const message = codeMessage(code, { provider, known: known.join(', ') });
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
    ),
    load<LoadUrlArgs, LoadResult>(
      h,
      {
        id: 'data.load-url',
        title: 'Download file',
        params: () => ({
          url: PD.Text(''),
          format: optional(PD.Text('auto')),
          binary: optional(PD.Value<boolean | 'auto'>('auto')),
          ...structureParams(),
          ...readParams(),
        }),
        check: checks<LoadUrlArgs>((args) => (args.url ? undefined : sourceProblem('url', 'a URL to load'))),
      },
      (m) => m.runUrl,
    ),
    load<LoadDataArgs, LoadResult>(
      h,
      {
        id: 'data.load-data',
        title: 'Download',
        params: () => ({
          data: PD.Value<string | Uint8Array>(''),
          format: PD.Text(''),
          binary: optional(PD.Boolean(false)),
          ...structureParams(),
          ...readParams(),
        }),
        check: checks<LoadDataArgs>((args) => (args.data.length ? undefined : sourceProblem('data', 'data to load'))),
      },
      (m) => m.runData,
    ),
    load<LoadFilesArgs, LoadFilesResult>(
      h,
      {
        id: 'data.load-files',
        title: 'Open files',
        params: () => ({
          files: PD.Value<LoadFilesArgs['files']>([]),
          format: optional(PD.Text('auto')),
          ...structureParams(),
          ...readParams(),
        }),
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
        params: () => ({
          model: PD.Value<TrajectorySource>({ url: '' }),
          coordinates: PD.Value<TrajectorySource>({ url: '' }),
          box: optional(PD.Value<TrajectorySource>({ url: '' })),
          label: optional(PD.Text('')),
          preset: optional(PD.Value<string | { id: string; params?: object }>('auto')),
          copy: optional(PD.Boolean(false)),
        }),
        check: checks<LoadTrajectoryArgs>(
          (args) =>
            partProblem('model', args.model) ??
            partProblem('coordinates', args.coordinates) ??
            (args.box ? partProblem('box', args.box) : undefined),
        ),
      },
      (m) => m.runTrajectory,
    ),
    load<{ action: string; params?: object }, LoadResult>(
      h,
      {
        id: 'data.run-action',
        title: 'Run a load action',
        params: () => ({ action: PD.Text(''), params: optional(PD.Value<object>({})) }),
      },
      (m) => m.runAction,
    ),
  ];
}

/** The registry's sources: the engine's readers, the composed features' formats, the lazy stubs'. */
function formatRegistry(ctx: StructFeatureContext) {
  return new FormatRegistry({
    engine: ctx.engine.dataFormats,
    features: ctx.composed.filter((f) => f.formats?.length).map((f) => ({ owner: f.id, formats: f.formats! })),
    lazy: ctx.lazy.filter((l) => l.stub.formats?.length).map((l) => ({ owner: l.id, formats: l.stub.formats! })),
  });
}

/** The load actions: the built-ins whose command is composed, then the features' in composition order. */
function loadActionsOf(ctx: StructFeatureContext): LoadAction[] {
  const has = (id: string) => ctx.commands.commands.value.some((c) => c.id === id);
  return [...BuiltInLoadActions, ...ctx.composed.flatMap((f) => f.loadActions ?? [])].filter((a) => has(a.command));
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
  async init(ctx) {
    const part = Parts.get(ctx.config)!;
    // PDB and GRO from their own chunk, registered with the engine; the format list read again
    const { LoadFormats } = await import('../../load/formats.js');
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
