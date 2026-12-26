/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Zenodo's Struct* plugin part, loaded (the package's `_spec`, Plugin part): `zenodo.list` reads a record through the
// run's asset manager (the read policy judges it) and says what each file can be loaded as, by the plugin's formats
// (v5's `createImportParams`: a structure, a trajectory's topology or coordinates, a volume, a ZIP); `zenodo.load`
// loads one through the plugin's own load commands (v5's actions' counterparts), in its step. Imported only by the
// stub's `load`.

import { Asset } from '@molstar/core/util/assets';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import {
  codedError,
  type StructCommand,
  type StructExtension,
  type StructExtensionContext,
  type StructModels,
} from '@molstar/struct-plugin';
import type { RegisteredFormat } from '@molstar/struct-plugin/extension';
import {
  type ListArgs,
  type LoadArgs,
  recordIdOf,
  ZenodoCommandIds as Ids,
  type ZenodoFile,
  type ZenodoFileKind,
  ZenodoId,
  type ZenodoListing,
  ZenodoRecordsApi,
} from './types.js';

/** A record's file as Zenodo's API lists it (v5's `ZenodoFile`; `type` is the extension, absent in newer records). */
interface RecordFile {
  readonly key: string;
  readonly size: number;
  readonly type?: string;
  readonly links: { readonly self: string; readonly [k: string]: string };
}

interface RecordJson {
  readonly id: number | string;
  readonly metadata?: { readonly title?: string };
  readonly files?: readonly RecordFile[];
}

const extensionOf = (f: RecordFile) => (f.type || f.key.slice(f.key.lastIndexOf('.') + 1)).toLowerCase();

/** What a file can be loaded as and its reader, by the plugin's formats (v5's `createImportParams`). */
export function classify(f: RecordFile, formats: readonly RegisteredFormat[]): ZenodoFile {
  const ext = extensionOf(f);
  const base = { name: f.key, size: f.size, url: f.links.self };
  if (ext === 'zip') return { ...base, kinds: ['compressed'], format: 'zip', binary: true };
  const by = (category: RegisteredFormat['category']) =>
    formats.find((x) => x.category === category && x.extensions.includes(ext));
  const as = (format: RegisteredFormat, kinds: ZenodoFileKind[]): ZenodoFile => ({
    ...base,
    kinds,
    format: format.id,
    binary: format.binary,
  });
  const structure = by('structure');
  if (structure) return as(structure, ['structure', 'topology']);
  const volume = by('volume');
  if (volume) return as(volume, ['volume']);
  const topology = by('trajectory-topology');
  if (topology) return as(topology, ['topology']);
  const coordinates = by('coordinates');
  if (coordinates) return as(coordinates, ['coordinates']);
  return { ...base, kinds: [] };
}

const message = (e: unknown) => (e instanceof Error ? e.message : String(e));

function commands(ctx: StructExtensionContext): StructCommand[] {
  // the plugin's formats (the data-loads feature's `models.formats`); a composition without it reads no files
  const formats = (): readonly RegisteredFormat[] => {
    const registry: StructModels['formats'] | undefined = ctx.models.formats;
    if (!registry)
      throw codedError(
        'struct.data.load-failed',
        'Zenodo files are read by the plugin’s loads: compose the data loads feature',
      );
    return registry.value;
  };

  const list: StructCommand<ListArgs, ZenodoListing> = {
    id: Ids.list,
    title: 'List a Zenodo record’s files',
    category: 'Zenodo',
    effect: 'read',
    params: () => ({ record: PD.Text('', { description: 'Zenodo ID.' }) }),
    async run(args, run, signal) {
      const all = formats();
      const id = recordIdOf(args.record ?? '');
      if (!id)
        throw codedError(
          'struct.data.load-failed',
          `"${args.record}" is not a Zenodo record: give its id, DOI or link`,
        );
      if (!run.assets)
        throw codedError('struct.data.load-failed', 'No read policy to ask Zenodo: compose the security feature');
      const url = `${ZenodoRecordsApi}/${id}`;
      let json: RecordJson;
      try {
        const r = await run.assets.resolve(Asset.getUrlAsset(run.assets, url), 'json', { signal }).run();
        json = r.data as RecordJson;
        r.dispose();
      } catch (e) {
        if (signal.aborted) throw e;
        const text = message(e);
        throw codedError(
          'struct.data.load-failed',
          /\b404\b|not found/i.test(text)
            ? `Zenodo has no record ${id}`
            : `Could not read Zenodo record ${id}: ${text}`,
        );
      }
      const files = (json.files ?? []).map((f) => classify(f, all));
      const data: ZenodoListing = { id: `${json.id ?? id}`, title: json.metadata?.title ?? '', files };
      const readable = files.filter((f) => f.kinds.length).length;
      return {
        data,
        changed: false,
        message: files.length
          ? `Zenodo record ${data.id}: ${files.length} file${files.length === 1 ? '' : 's'}, ${readable} readable`
          : `Zenodo record ${data.id} lists no files`,
      };
    },
  };

  const load: StructCommand<LoadArgs> = {
    id: Ids.load,
    title: 'Load a file from Zenodo',
    category: 'Zenodo',
    effect: 'commit',
    params: () => ({
      kind: PD.Select('structure', PD.arrayToOptions(['structure', 'trajectory', 'volume', 'compressed'] as const)),
      url: PD.Text(''),
      format: PD.Text(''),
      binary: PD.Boolean(false),
      // a trajectory's two parts (`kind: 'trajectory'`): the topology's url, format and binary, the coordinates' url and format
      topology: PD.Value<object | undefined>(undefined),
      coordinates: PD.Value<object | undefined>(undefined),
    }),
    async run(args, _run, signal, options) {
      // the plugin's own loads (v5's actions' counterparts) in a group of this run: its origin, its read scope, its step;
      // each kind's args the load's own params (a trajectory's coordinates take no `binary`: their format says it)
      const [id, a] =
        args.kind === 'trajectory'
          ? [
              'data.load-trajectory',
              {
                model: { url: args.topology.url, format: args.topology.format, binary: args.topology.binary },
                coordinates: { url: args.coordinates.url, format: args.coordinates.format },
              },
            ]
          : args.kind === 'volume'
            ? ['data.load-volume', { url: args.url, format: args.format, binary: args.binary }]
            : args.kind === 'compressed'
              ? ['data.load-url', { url: args.url, format: 'zip', binary: true }]
              : ['data.load-url', { url: args.url, format: args.format, binary: args.binary }];
      let said = '';
      const r = await ctx.commands.group(
        'Load from Zenodo',
        async (group) => {
          const done = await group.run(id, a);
          if (!done.ok) throw codedError((done.detail?.code as never) ?? 'struct.data.load-failed', done.message);
          said = done.message ?? '';
          return done.value;
        },
        undefined,
        {
          signal: options?.signal ?? signal,
          ...(options?.origin ? { origin: options.origin } : {}),
          ...(options?.scope ? { scope: options.scope } : {}),
        },
      );
      if (!r.ok) throw codedError((r.detail?.code as never) ?? 'struct.data.load-failed', r.message);
      return { data: r.value, changed: true, message: said || r.message };
    },
  };
  return [list, load] as StructCommand[];
}

/** Zenodo, loaded: what the stub (`Zenodo`) declares. */
export const ZenodoLoaded: StructExtension = {
  id: ZenodoId,
  title: 'Zenodo',
  commands,
};
