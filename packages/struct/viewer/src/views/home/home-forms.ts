/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What each load action's well asks (viewer › Home): its params, the check on what is typed before anything runs, and
// the arguments of its command. The built-in six are written here from the plugin's own lists (sources, providers,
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
  args(values: Record<string, any>, plugin: StructPlugin): object;
}

const text = (v: unknown) => (typeof v === 'string' ? v.trim() : '');
const some = <T extends object>(o: T): Partial<T> =>
  Object.fromEntries(Object.entries(o).filter(([, v]) => v !== undefined && v !== '')) as Partial<T>;

/** The formats the plugin reads now, as a select's options (`auto` first). */
function formatOptions(plugin: StructPlugin, auto = true): [string, string][] {
  const seen = new Set<string>();
  const options: [string, string][] = auto ? [['auto', 'Automatic']] : [];
  for (const f of plugin.models.formats.value) {
    if (seen.has(f.id)) continue;
    seen.add(f.id);
    options.push([f.id, f.label]);
  }
  return options;
}

const formatSignature = (plugin: StructPlugin) => plugin.models.formats.value.map((f) => f.id).join(',');

/** The representation presets the plugin composes, after `Automatic`. */
function presetOptions(plugin: StructPlugin): [string, string][] {
  return [
    ['auto', 'Automatic'],
    ...plugin.models.presets.catalog.value
      .filter((p) => p.kind === 'representation')
      .map((p): [string, string] => [p.id, p.title]),
  ];
}

/** Every database server a source's templates name (`pdbe`, `rcsb`), the plugin's default first. */
function providerOptions(plugin: StructPlugin): [string, string][] {
  const names = new Set<string>([plugin.config.data.providers.pdb]);
  for (const e of Object.values(plugin.config.data.entries))
    if (typeof e.url !== 'string') for (const k of Object.keys(e.url)) names.add(k);
  return [...names].map((n) => [n, n === 'pdbe' ? 'PDBe' : n === 'rcsb' ? 'RCSB PDB' : n]);
}

const structureOptions = (plugin: StructPlugin) => ({
  label: PD.Text('', { label: 'Label', description: 'A name for what is loaded; empty for its own.' }),
  assembly: PD.Text('', { label: 'Assembly', description: 'An assembly id; empty for the first.' }),
  preset: PD.Select('auto', presetOptions(plugin), { label: 'Preset' }),
});

const structureArgs = (v: Record<string, any>) =>
  some({
    label: text(v.options?.label),
    assembly: text(v.options?.assembly),
    preset: v.options?.preset && v.options.preset !== 'auto' ? (v.options.preset as string) : undefined,
  });

const required = (path: string, message: string) => (values: Record<string, any>) =>
  text(values[path]) ? undefined : { path, message };

/** The built-in actions by command. */
export const BuiltInWells: Readonly<Record<string, WellSpec>> = {
  'data.load-entry': {
    label: 'Download',
    params: (plugin) => ({
      source: PD.Select(
        'pdb',
        Object.entries(plugin.config.data.entries).map(([id, e]): [string, string] => [id, e.label]),
        { label: 'Source' },
      ),
      ids: PD.Text('', { label: 'Ids', description: 'One or several ids, separated by commas or spaces.' }),
      provider: PD.Group(
        { server: PD.Select(plugin.config.data.providers.pdb, providerOptions(plugin), { label: 'Server' }) },
        { label: 'Provider' },
      ),
      options: PD.Group(structureOptions(plugin), { label: 'Options' }),
    }),
    check: (v) =>
      text(v.ids) ? undefined : { path: 'ids', message: 'Enter an entry id, for example 1cbs; several: 1cbs 4hhb.' },
    args: (v) => ({
      ids: text(v.ids),
      source: v.source as string,
      provider: v.provider?.server as string,
      ...structureArgs(v),
    }),
  },
  'data.load-files': {
    label: 'Open',
    signature: formatSignature,
    params: (plugin) => ({
      // the picker and the drop target: choosing or dropping files opens them at once (the view runs it)
      files: PD.FileList({
        multiple: true,
        label: 'Files',
        description: `Readable: ${formatSummary(plugin)}.`,
      }),
      options: PD.Group(
        {
          format: PD.Select('auto', formatOptions(plugin), { label: 'Format' }),
          label: PD.Text('', { label: 'Label' }),
          assembly: PD.Text('', { label: 'Assembly', description: 'An assembly id; empty for the first.' }),
        },
        { label: 'Options' },
      ),
    }),
    args: (v) =>
      some({
        format: v.options?.format && v.options.format !== 'auto' ? (v.options.format as string) : undefined,
        label: text(v.options?.label),
        assembly: text(v.options?.assembly),
      }),
  },
  'data.load-volume': {
    label: 'Download',
    params: (plugin) => ({
      source: PD.Select(
        'xray',
        Object.entries(plugin.config.data.volume?.sources ?? {}).map(([id, s]): [string, string] => [id, s.label]),
        { label: 'Source' },
      ),
      id: PD.Text('', { label: 'Id' }),
      options: PD.Group(
        {
          mode: PD.Select(
            'auto',
            [
              ['auto', 'Refuse a map past the size limit'],
              ['whole', 'Read it whole'],
            ],
            { label: 'Large maps' },
          ),
        },
        { label: 'Options' },
      ),
    }),
    check: (v) => (text(v.id) ? undefined : { path: 'id', message: 'Enter an entry id.' }),
    args: (v) => ({ source: v.source as string, id: text(v.id), mode: v.options?.mode as string }),
  },
  'data.load-url': {
    label: 'Load',
    signature: formatSignature,
    params: (plugin) => ({
      url: PD.Text('', { label: 'URL' }),
      format: PD.Select('auto', formatOptions(plugin), { label: 'Format' }),
      options: PD.Group(
        {
          binary: PD.Select(
            'auto',
            [
              ['auto', 'Automatic'],
              ['binary', 'Binary'],
              ['text', 'Text'],
            ],
            { label: 'Content' },
          ),
          ...structureOptions(plugin),
        },
        { label: 'Options' },
      ),
    }),
    check: required('url', 'Enter the address of a file.'),
    args: (v) => ({
      url: text(v.url),
      ...(v.format && v.format !== 'auto' ? { format: v.format as string } : {}),
      ...(v.options?.binary && v.options.binary !== 'auto' ? { binary: v.options.binary === 'binary' } : {}),
      ...structureArgs(v),
    }),
  },
  'data.load-trajectory': {
    label: 'Load',
    params: () => ({
      model: PD.Text('', { label: 'Model URL', description: 'A model or a topology.' }),
      coordinates: PD.Text('', { label: 'Coordinates URL' }),
      options: PD.Group(
        { box: PD.Text('', { label: 'Periodic box URL', description: 'A periodic boxes file (NAMD .xsc).' }) },
        { label: 'Options' },
      ),
    }),
    check: (v) =>
      !text(v.model)
        ? { path: 'model', message: 'Enter the address of a model.' }
        : !text(v.coordinates)
          ? { path: 'coordinates', message: 'Enter the address of the coordinates.' }
          : undefined,
    args: (v) => ({
      model: { url: text(v.model) },
      coordinates: { url: text(v.coordinates) },
      ...(text(v.options?.box) ? { box: { url: text(v.options.box) } } : {}),
    }),
  },
  'data.load-data': {
    label: 'Load',
    signature: formatSignature,
    params: (plugin) => ({
      data: PD.Text('', { label: 'Data', multiline: true, description: 'Text, or base64 for a binary format.' }),
      format: PD.Select('mmcif', formatOptions(plugin, false), { label: 'Format' }),
      options: PD.Group(
        {
          binary: PD.Boolean(false, { label: 'Base64', description: 'The data is base64 text of a binary file.' }),
          label: PD.Text('', { label: 'Label' }),
        },
        { label: 'Options' },
      ),
    }),
    check: required('data', 'Paste the data to load.'),
    args: (v) => ({
      data: String(v.data),
      format: v.format as string,
      ...(v.options?.binary ? { binary: true } : {}),
      ...some({ label: text(v.options?.label) }),
    }),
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
