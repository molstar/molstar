/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What each load action's well asks (viewer › Home): its params, the check on what is typed before anything runs, and
// the arguments of its command. The built-in seven are written here from the plugin's own lists (sources, providers,
// presets, formats are read, never named); an extension's action takes its command's own params.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructPlugin } from '@molstar/struct-plugin';

/** A check on what is typed: the form's path of the field and the message that stays at it (visual-language B9). */
export interface FieldCheck {
  readonly path: string;
  readonly message: string;
}

/** One kind of well: its params for the plugin as composed, its check, its command's arguments. */
export interface WellSpec {
  readonly label: string;
  /** Fields the form is made from again when this changes (the formats a plugin reads). */
  readonly signature?: (plugin: StructPlugin) => string;
  params(plugin: StructPlugin): PD.Params;
  check?(values: Record<string, any>): FieldCheck | undefined;
  /** The path of the field that names what is loaded: a failed load is said there too. */
  source?(values: Record<string, any>): string;
  args(values: Record<string, any>, plugin: StructPlugin): object;
}

const text = (v: unknown) => (typeof v === 'string' ? v.trim() : '');

type Values = Record<string, any>;

/** What a well's form lists that the plugin may register later: its formats. */
const formatSignature = (plugin: StructPlugin) => plugin.models.formats.value.map((f) => f.id).join(',');

/** A load command's params as the plugin defines them for `values` (plugin › Loading › Params): the one source. */
function commandParams(plugin: StructPlugin, id: string, values: object = {}): PD.Params {
  const def = plugin.commands.get(id);
  return (def?.params?.(plugin.commands.context.value, values as never) ?? {}) as PD.Params;
}

/**
 * A text field of a param the command takes wider (a list of ids, bytes): its label, description and default, held
 * (an optional id would show empty: the density's `1tqn`).
 */
function asText(p: PD.Any | undefined, extra: object = {}): PD.Text {
  if (p?.type === 'text') return held(p) as PD.Text;
  return PD.Text(typeof p?.defaultValue === 'string' ? p.defaultValue : '', {
    ...(p?.label ? { label: p.label } : {}),
    ...(p?.description ? { description: p.description } : {}),
    ...extra,
  });
}

/** A command's optional param as a form holds it: with its default as the value (a field shows what it reads). */
function held(p: PD.Any): PD.Any {
  if (!p.isOptional) return p;
  const { isOptional: _, ...rest } = p as PD.Any & { isOptional?: boolean };
  return rest as PD.Any;
}

/** The params a form draws: never a value (the API's wider kinds) or a hidden param. */
function drawn(params: PD.Params, skip: readonly string[] = []): PD.Params {
  const out: PD.Params = {};
  for (const [k, p] of Object.entries(params))
    if (!skip.includes(k) && p.type !== 'value' && !p.isHidden) out[k] = held(p);
  return out;
}

/** v5's names for the options' params, where they differ from the command's args. */
const V5Names: Readonly<Record<string, string>> = { preset: 'representation' };
const ArgNames: Readonly<Record<string, string>> = { representation: 'preset' };

/** The structure options as v5's `options` group (folded): v5's `type`, `representation`, `asTrajectory` first. */
function optionsGroup(params: PD.Params, skip: readonly string[]): PD.Group<any> {
  const own = drawn(params, ['copy', 'params', ...skip]);
  const first = ['type', 'preset', 'asTrajectory'].filter((k) => own[k]);
  const ordered: PD.Params = {};
  for (const k of [...first, ...Object.keys(own).filter((k) => !first.includes(k))]) ordered[V5Names[k] ?? k] = own[k];
  return PD.Group(ordered, { label: 'Options', isExpanded: false });
}

/** The options' args: each the person changed from its default (`representation` is the `preset`). */
function optionsArgs(params: PD.Group<any> | undefined, values: Values | undefined): Values {
  const out: Values = {};
  if (!params || !values) return out;
  for (const [k, p] of Object.entries(params.params as PD.Params)) {
    const v = values[k];
    if (v === undefined || (typeof v === 'string' && !v.trim())) continue;
    if (PD.isParamEqual(p, v, p.defaultValue)) continue;
    out[ArgNames[k] ?? k] = typeof v === 'string' ? v.trim() : v;
  }
  return out;
}

/** The params a source's group has beside its id and the options: the server and its choice. */
const EntryKeys = ['source', 'ids', 'provider'];

/**
 * `data.load-entry` in v5's shape (`DownloadStructure`): `source` mapped to each source's group, its `provider` (the id
 * as its pivot, the server mapped to its choice, or the source's choice) or its `id`, and its `options`; every param
 * the command's for that source and server.
 */
function entryForm(plugin: StructPlugin): PD.Params {
  const base = commandParams(plugin, 'data.load-entry');
  const sourceParam = base.source as PD.Select<string>;
  const cases: Record<string, PD.Any> = {};
  for (const [source, label] of sourceParam.options) {
    const p = commandParams(plugin, 'data.load-entry', { source });
    // what every server shares: the params for a server the source lacks carry no server's choice
    const common = Object.keys(commandParams(plugin, 'data.load-entry', { source, provider: '\u0000' }));
    const id = asText(p.ids);
    const extras = (q: PD.Params) => drawn(q, [...common, ...EntryKeys]);
    const server = p.provider?.type === 'select' ? (p.provider as PD.Select<string>) : undefined;
    let head: PD.Params;
    if (server && server.options.length > 1) {
      const servers: Record<string, PD.Any> = {};
      for (const [name, serverLabel] of server.options) {
        const q = commandParams(plugin, 'data.load-entry', { source, provider: name });
        servers[name] = PD.Group(extras(q), { label: serverLabel, isFlat: true });
      }
      const mapped = PD.MappedStatic(server.defaultValue, servers, {
        options: [...server.options] as [string, string][],
        label: 'Server',
      });
      head = { provider: PD.Group({ id, server: mapped }, { pivot: 'id', label: 'Provider' }) };
    } else {
      const q = server ? commandParams(plugin, 'data.load-entry', { source, provider: server.defaultValue }) : p;
      const choice = extras(q);
      head = Object.keys(choice).length
        ? { provider: PD.Group({ id, ...choice }, { pivot: 'id', label: 'Provider' }) }
        : { id };
    }
    const description = sourceParam.options.length ? (p.source?.description ?? undefined) : undefined;
    // the server's choice (a variant, an encoding) is the provider's, never the options' again
    const choices = Object.keys(p).filter((k) => !common.includes(k));
    cases[source] = PD.Group(
      { ...head, options: optionsGroup(p, [...EntryKeys, ...choices]) },
      { isFlat: true, label, ...(description ? { description } : {}) },
    );
  }
  return {
    source: PD.MappedStatic(sourceParam.defaultValue, cases, {
      options: [...sourceParam.options] as [string, string][],
      label: 'Source',
    }),
  };
}

/** The entry's args from v5's shape: the source, the ids, the server and its choice, the changed options. */
function entryArgs(v: Values, plugin: StructPlugin): object {
  const source = v.source as { name: string; params: Values };
  const p = source.params;
  const provider = p.provider as Values | undefined;
  const ids = text(provider ? provider.id : p.id);
  const out: Values = { source: source.name, ids };
  if (provider?.server) {
    out.provider = provider.server.name;
    Object.assign(out, provider.server.params);
  } else if (provider) {
    for (const [k, x] of Object.entries(provider)) if (k !== 'id') out[k] = x;
  }
  const form = entryForm(plugin).source as PD.Mapped<any>;
  const options = (form.map(source.name) as PD.Group<any>).params.options as PD.Group<any>;
  return { ...out, ...optionsArgs(options, p.options) };
}

/** The path of the entry's id field for the source picked (the check's). */
function entryIdPath(v: Values): string {
  const source = v.source as { name: string; params: Values };
  return source.params.provider ? `source:${source.name}/provider/id` : `source:${source.name}/id`;
}

/** A load's own fields first, every other param of its command in Options (folded). */
/** A command's args named otherwise in v5's action (`binary` is v5's `isBinary`), by the form's name. */
const V5Head: Readonly<Record<string, string>> = { binary: 'isBinary' };
const headName = (k: string) => V5Head[k] ?? k;

/** A load's own fields first (as v5's action has them, by v5's names), every other param of its command in Options. */
function arranged(params: PD.Params, main: readonly string[]): PD.Params {
  const head: PD.Params = {};
  for (const k of main) if (params[k]) head[headName(k)] = held(params[k]);
  return { ...head, options: optionsGroup(params, main) };
}

/** The args of an arranged form: its own fields as v5's action sends them, the options when changed. */
function arrangedArgs(v: Values, plugin: StructPlugin, id: string, main: readonly string[]): Values {
  const params = arranged(commandParams(plugin, id), main);
  const out: Values = {};
  for (const k of main) {
    const x = v[headName(k)];
    if (x === undefined || x === null || (typeof x === 'string' && !x.trim())) continue;
    out[k] = typeof x === 'string' && k !== 'data' ? x.trim() : x;
  }
  return { ...out, ...optionsArgs(params.options as PD.Group<any>, v.options) };
}

const required = (path: string, message: string) => (values: Values) =>
  text(values[path]) ? undefined : { path, message };

/** A picked file's DOM `File` (a `PD.File`'s value is the asset). */
const fileOf = (x: unknown) => (x as { file?: File } | null | undefined)?.file;

const urlOf = (x: unknown) =>
  typeof x === 'string' ? x.trim() : ((x as { url?: string } | undefined)?.url ?? '').trim();

function partArgs(v: Values | undefined): Values {
  const out: Values = { url: urlOf(v?.url) };
  if (v?.format && v.format !== 'auto') out.format = v.format;
  if (v?.isBinary) out.binary = true;
  return out;
}

/**
 * `data.load-volume` in v5's shape (`DownloadDensity`): `source` mapped to each source's group, its `provider` (the id
 * as its pivot, the server) and the source's own (the map's type, the detail); the plugin's `mode` in Options.
 */
function volumeForm(plugin: StructPlugin): PD.Params {
  const base = commandParams(plugin, 'data.load-volume');
  const sourceParam = base.source as PD.Select<string>;
  const cases: Record<string, PD.Any> = {};
  for (const [source, label] of sourceParam.options) {
    const p = commandParams(plugin, 'data.load-volume', { source });
    const provider: PD.Params = { id: asText(p.id) };
    if (p.provider?.type === 'select') provider.server = held(p.provider);
    const own: PD.Params = {};
    for (const k of ['type', 'detail']) if (p[k]) own[k] = held(p[k]);
    const group: PD.Params = { provider: PD.Group(provider, { pivot: 'id', label: 'Provider' }), ...own };
    if (p.mode) group.options = PD.Group({ mode: held(p.mode) }, { label: 'Options', isExpanded: false });
    cases[source] = PD.Group(group, { isFlat: true, label });
  }
  return {
    source: PD.MappedStatic(sourceParam.defaultValue, cases, {
      options: [...sourceParam.options] as [string, string][],
      label: 'Source',
    }),
  };
}

/** v5's `DownloadFile`: its URL, format, `isBinary` and `visuals`. */
const UrlMain = ['url', 'format', 'binary', 'visuals'];
const DataMain = ['data', 'format'];

/** The path of the map's id field for the source picked. */
const volumeIdPath = (v: Values) => `source:${(v.source as { name: string }).name}/provider/id`;

/** The built-in actions by command: each its command's params, arranged as v5's action (plugin › Loading › Params). */
export const BuiltInWells: Readonly<Record<string, WellSpec>> = {
  'data.load-entry': {
    label: 'Download',
    params: (plugin) => entryForm(plugin),
    check: (v) => {
      const path = entryIdPath(v);
      const source = v.source as { params: Values };
      const ids = source.params.provider ? source.params.provider.id : source.params.id;
      return text(ids) ? undefined : { path, message: 'Enter an entry id, for example 1cbs; several: 1cbs 4hhb.' };
    },
    source: entryIdPath,
    args: entryArgs,
  },
  'data.load-files': {
    label: 'Open',
    signature: formatSignature,
    params: (plugin) => ({
      // the picker and the drop target: choosing or dropping files opens them at once (the view runs it)
      files: PD.FileList({ multiple: true, label: 'Files' }),
      options: optionsGroup(commandParams(plugin, 'data.load-files'), ['files']),
    }),
    args: (v, plugin) => optionsArgs(optionsGroup(commandParams(plugin, 'data.load-files'), ['files']), v.options),
  },
  'data.load-volume': {
    label: 'Download',
    params: (plugin) => volumeForm(plugin),
    check: (v) => {
      const source = v.source as { params: Values };
      return text(source.params.provider?.id) ? undefined : { path: volumeIdPath(v), message: 'Enter an entry id.' };
    },
    source: volumeIdPath,
    args: (v) => {
      const source = v.source as { name: string; params: Values };
      const { provider, options, ...rest } = source.params;
      const out: Values = { source: source.name, id: text(provider?.id), ...rest };
      if (provider?.server) out.provider = provider.server;
      if (options?.mode && options.mode !== 'auto') out.mode = options.mode;
      return out;
    },
  },
  'data.load-url': {
    label: 'Load',
    signature: formatSignature,
    params: (plugin) => arranged(commandParams(plugin, 'data.load-url'), UrlMain),
    check: (v) => (urlOf(v.url) ? undefined : { path: 'url', message: 'Enter the address of a file.' }),
    source: () => 'url',
    args: (v, plugin) => {
      const out = arrangedArgs({ ...v, url: urlOf(v.url) }, plugin, 'data.load-url', UrlMain);
      if (out.format === 'auto') delete out.format;
      return out;
    },
  },
  'data.load-trajectory': {
    label: 'Load',
    signature: formatSignature,
    // v5's `LoadTrajectory`: the command's parts arranged as its source, files (its default) or URLs, and nothing else;
    // the command's periodic box is a host's: v5 gives a trajectory its boxes from an .xsc opened after it (Open files)
    params: (plugin) => {
      const p = commandParams(plugin, 'data.load-trajectory');
      const part = (name: string) => (p[name] as PD.Group<PD.Params>).params;
      const urls = (name: string) => {
        const own = part(name);
        const out: PD.Params = { url: held(own.url), format: held(own.format) };
        if (own.binary) out.isBinary = held(own.binary);
        return PD.Group(out, { label: p[name].label, isExpanded: true });
      };
      const file = (name: string) => held(part(name).file);
      return {
        source: PD.MappedStatic(
          'file',
          {
            url: PD.Group({ model: urls('model'), coordinates: urls('coordinates') }, { isFlat: true }),
            file: PD.Group({ model: file('model'), coordinates: file('coordinates') }, { isFlat: true }),
          },
          {
            options: [
              ['url', 'URL'],
              ['file', 'File'],
            ],
            label: 'Source',
          },
        ),
      };
    },
    check: (v) => {
      const source = v.source as { name: string; params: Values };
      const at = (part: string) => `source:${source.name}/${part}${source.name === 'url' ? '/url' : ''}`;
      const given = (x: unknown) => (source.name === 'url' ? !!urlOf((x as Values | undefined)?.url) : !!fileOf(x));
      if (!given(source.params.model)) return { path: at('model'), message: 'Enter or pick a model.' };
      if (!given(source.params.coordinates))
        return { path: at('coordinates'), message: 'Enter or pick the coordinates.' };
      return undefined;
    },
    args: (v) => {
      const source = v.source as { name: string; params: Values };
      const part = (x: unknown) => (source.name === 'url' ? partArgs(x as Values) : { file: fileOf(x)! });
      return { model: part(source.params.model), coordinates: part(source.params.coordinates) };
    },
  },
  'data.download': {
    label: 'Download data',
    // v5's `Download` transformer, flat as v5 draws it: url (its example), label, isBinary (hidden while asResponse),
    // asResponse, decompress
    params: (plugin) => drawn(commandParams(plugin, 'data.download')),
    check: (v) => (urlOf(v.url) ? undefined : { path: 'url', message: 'Enter the address of a file.' }),
    source: () => 'url',
    args: (v, plugin) => {
      const params = drawn(commandParams(plugin, 'data.download'));
      const out: Values = { url: urlOf(v.url) };
      for (const k of ['label', 'isBinary', 'asResponse', 'decompress']) {
        const x = typeof v[k] === 'string' ? v[k].trim() : v[k];
        if (x === undefined || x === '' || PD.isParamEqual(params[k], x, params[k].defaultValue)) continue;
        out[k] = x;
      }
      return out;
    },
  },
  'data.load-data': {
    label: 'Load',
    signature: formatSignature,
    params: (plugin) => arranged(commandParams(plugin, 'data.load-data'), DataMain),
    check: required('data', 'Paste the data to load.'),
    source: () => 'data',
    args: (v, plugin) => ({ ...arrangedArgs(v, plugin, 'data.load-data', DataMain), data: String(v.data) }),
  },
};

/** The readable formats by category, with their extensions: the picker's help ("Structures: .cif .pdb · …"). */
export function formatSummary(plugin: StructPlugin): string {
  const byCategory = new Map<string, string[]>();
  for (const f of plugin.models.formats.value) {
    const list = byCategory.get(f.category) ?? [];
    for (const e of f.extensions) if (!list.includes(`.${e}`)) list.push(`.${e}`);
    byCategory.set(f.category, list);
  }
  return [...byCategory].map(([c, e]) => `${CategoryLabels[c] ?? c}: ${e.join(' ')}`).join(' · ');
}

const CategoryLabels: Readonly<Record<string, string>> = {
  structure: 'Structures',
  'trajectory-topology': 'Topologies',
  coordinates: 'Trajectories',
  volume: 'Volumes',
  particles: 'Particles',
  shape: 'Shapes',
  session: 'Sessions',
  mvs: 'MolViewSpec',
  svs: 'SeqViewSpec',
  script: 'Scripts',
  other: 'Other',
};
