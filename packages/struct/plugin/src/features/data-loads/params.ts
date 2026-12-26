/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The loads' params (plugin › Loading › Params): v5's actions' params, flat, with v5's labels, descriptions and
// defaults, read from the config, the format registry and the presets. They are the one definition a form draws (Home's
// wells arrange them in v5's shape) and a host's args are checked against. A value a form would not offer (a list of
// ids, a preset with its params, a source the config lacks) widens its param, so the command's own check refuses it
// with its own code.

import { Vec3 } from '@molstar/core/math/linear-algebra';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructCommandContext } from '../../commands/types.js';
import type { DataConfig } from '../../load/config.js';
import { entryServers, hasServerChoice, serverOf } from '../../load/entries.js';
import type { FormatRegistry } from '../../load/registry.js';
import { HierarchyPresets } from '../../load/types.js';
import { optional } from '../../models/scene-edit.js';

type Values = Readonly<Record<string, unknown>>;

/** `select` while `given` is one of its options (or not given); else a value its command's check judges. */
export function choice(given: unknown, select: PD.Select<any>): PD.Any {
  if (given === undefined || select.options.some(([o]) => o === given)) return select;
  return PD.Value<unknown>(select.defaultValue, { label: select.label, description: select.description });
}

/** v5's common structure params (`RootStructureDefinition`'s): `bonds` the engine's bond providers' choice. */
const commonStructure = (bonds?: PD.Any): PD.Params => ({
  dynamicBonds: optional(
    PD.Boolean(false, {
      description:
        'Ensure bonds are recalculated upon model changes. Also enables calculation of inter-unit bonds in water molecules and ions.',
    }),
  ),
  mergeBySymmetry: optional(
    PD.Boolean(false, {
      description: 'Merge structure units that share the same symmetry operator into a single unit.',
    }),
  ),
  ...(bonds ? { bonds: optional(bonds) } : {}),
});

const ijk = { x: 'I', y: 'J', z: 'K' };

/** v5's symmetry-assembly generators: each its operators (an index, a shift) and its asym ids; editable lists. */
const generators = () =>
  PD.ObjectList(
    {
      operators: PD.ObjectList(
        {
          index: PD.Select(0, [] as [number, string][]),
          shift: PD.Vec3(Vec3(), { step: 1 }, { label: 'IJK', fieldLabels: ijk }),
        },
        (e) => `${e.index + 1}_${e.shift.map((a) => a + 5).join('')}`,
        { defaultValue: [] as { index: number; shift: Vec3 }[] },
      ),
      asymIds: PD.MultiSelect([] as string[], [] as [string, string][]),
    },
    (e) => `${e.asymIds.length} asym ids, ${e.operators.length} operators`,
    { defaultValue: [] as { operators: { index: number; shift: Vec3 }[]; asymIds: string[] }[] },
  );

/**
 * v5's structure type before a model is read (`RootStructureDefinition.getParams(undefined, 'auto', plugin).type`):
 * auto, model, symmetry mates, symmetry by indices or by assembly, each with v5's common params (the bonds the engine's
 * providers); an assembly is `assembly` (no model, no ids to list).
 */
export function structureTypeParam(bonds?: PD.Any) {
  return PD.MappedStatic(
    'auto',
    {
      auto: PD.Group(commonStructure(bonds)),
      model: PD.Group(commonStructure(bonds)),
      'symmetry-mates': PD.Group(
        { radius: PD.Numeric(5, { min: 0, max: 50, step: 1 }), ...commonStructure(bonds) },
        { isFlat: true },
      ),
      symmetry: PD.Group(
        {
          ijkMin: PD.Vec3(Vec3.create(-1, -1, -1), { step: 1 }, { label: 'Min IJK', fieldLabels: ijk }),
          ijkMax: PD.Vec3(Vec3.create(1, 1, 1), { step: 1 }, { label: 'Max IJK', fieldLabels: ijk }),
          ...commonStructure(bonds),
        },
        { isFlat: true },
      ),
      'symmetry-assembly': PD.Group({ generators: generators(), ...commonStructure(bonds) }, { isFlat: true }),
    },
    {
      options: [
        ['auto', 'Auto'],
        ['model', 'Model'],
        ['symmetry-mates', 'Symmetry Mates'],
        ['symmetry', 'Symmetry (indices)'],
        ['symmetry-assembly', 'Symmetry (assembly)'],
      ],
    },
  );
}

const HierarchyNames: Readonly<Record<(typeof HierarchyPresets)[number], string>> = {
  default: 'First assembly',
  model: 'First model',
  'all-models': 'All models',
};

/** The hierarchy presets a load takes: the built-in ones, then the catalog's extension ones (a `command`), by title. */
function hierarchyOptions(ctx: StructCommandContext): [string, string][] {
  type Info = { id: string; kind: string; title: string; command?: string };
  const presets = (ctx.models as { presets?: { catalog: { value: readonly Info[] } } }).presets;
  const own = (presets?.catalog.value ?? []).filter((p) => p.kind === 'hierarchy' && p.command);
  return [
    ...HierarchyPresets.map((id): [string, string] => [id, HierarchyNames[id]]),
    ...own.map((p): [string, string] => [p.id, p.title]),
  ];
}

/** The representation presets the plugin composes (the look's catalog), or none without the look. */
function presetOptions(ctx: StructCommandContext): [string, string, string?][] {
  type Info = { id: string; kind: string; title: string; group?: string };
  const presets = (ctx.models as { presets?: { catalog: { value: readonly Info[] } } }).presets;
  // v5's options keep the presets' groups (`[id, name, group]`)
  return (presets?.catalog.value ?? [])
    .filter((p) => p.kind === 'representation')
    .map((p): [string, string, string?] => (p.group ? [p.id, p.title, p.group] : [p.id, p.title]));
}

/**
 * The structure options every structure load takes: v5's `options` (`type`, the representation preset, `asTrajectory`
 * for an entry) and the plugin's own (label, hierarchy, assembly, models, a copy, visuals).
 */
export function structureParams(
  ctx: StructCommandContext,
  defaultPreset: string,
  v: Values,
  bonds?: PD.Any,
): PD.Params {
  const presets = presetOptions(ctx);
  const preset = presets.some(([id]) => id === defaultPreset) ? defaultPreset : (presets[0]?.[0] ?? defaultPreset);
  return {
    label: optional(PD.Text('', { label: 'Label', description: 'A name for what is loaded; empty for its own.' })),
    type: optional(structureTypeParam(bonds)),
    preset: optional(
      presets.length && typeof v.preset !== 'object'
        ? choice(v.preset, PD.Select(preset, presets, { label: 'Preset', description: 'How it is drawn once loaded.' }))
        : PD.Value<string | { id: string; params?: object }>(defaultPreset, { label: 'Preset' }),
    ),
    hierarchy: optional(
      typeof v.hierarchy === 'object'
        ? PD.Value<string | { id: string; params?: object }>('default')
        : choice(
            v.hierarchy,
            PD.Select('default', hierarchyOptions(ctx), {
              label: 'Build as',
              description: 'The first assembly (the model where the file has none), the first model, or every model.',
            }),
          ),
    ),
    assembly: optional(PD.Text('', { label: 'Assembly', description: 'An assembly id; empty for the first.' })),
    models: optional(
      PD.Select<'frames' | 'structures'>(
        'frames',
        [
          ['frames', 'Frames'],
          ['structures', 'Structures'],
        ],
        { label: 'Models', description: 'Models as frames of one structure, or each its own structure.' },
      ),
    ),
    copy: optional(PD.Boolean(false, { label: 'Copy', description: 'Load again what is loaded already.' })),
    visuals: optional(PD.Boolean(true, { label: 'Visuals', description: 'Add default visuals' })),
  };
}

/** The formats the registry lists (a category's, or every one), as a select's options. */
export function formatOptions(formats: FormatRegistry, categories?: readonly string[]): [string, string][] {
  const seen = new Set<string>();
  const out: [string, string][] = [];
  for (const f of formats.formats.value) {
    if (seen.has(f.id) || (categories && !categories.includes(f.category))) continue;
    seen.add(f.id);
    out.push([f.id, f.label]);
  }
  return out;
}

/** The extensions of the registry's formats of `categories`, as a file picker's `accept` (".cif,.pdb"). */
export function formatExtensions(formats: FormatRegistry, categories: readonly string[]): string {
  const out = new Set<string>();
  for (const f of formats.formats.value)
    if (categories.includes(f.category)) for (const e of f.extensions) out.add(`.${e}`);
  return [...out].join(',');
}

/** A format param: `auto` and the registry's, or a value the run's detection judges (a format not listed yet). */
export function formatParam(
  formats: FormatRegistry,
  given: unknown,
  defaultValue = 'auto',
  categories?: readonly string[],
) {
  const options = formatOptions(formats, categories);
  const all: [string, string][] = defaultValue === 'auto' ? [['auto', 'Auto'], ...options] : options;
  return choice(given, PD.Select(defaultValue, all, { label: 'Format' }));
}

/**
 * `data.load-url`'s format, v5's `DownloadFile`'s: the registry's formats (the first the default), then Zip and Gzip
 * (an archive's files, an inflated file, each opened by the files dispatcher); `auto` an added option (detection), never
 * the default. A host that names none is detected (the param is optional).
 */
export function urlFormatParam(formats: FormatRegistry, given: unknown) {
  const options: [string, string][] = [...formatOptions(formats), ['zip', 'Zip'], ['gzip', 'Gzip'], ['auto', 'Auto']];
  return choice(given, PD.Select(options[0][0], options, { label: 'Format' }));
}

/**
 * `data.load-entry`'s params by the source and the server given (v5's `DownloadStructure`, flat): the source, the ids
 * (the source's id label, description and example as the default), the server, the server's choice (PDBe's `variant`,
 * an `encoding`), `asTrajectory` and the structure options.
 */
/** What the entry params read of the config. */
type EntryConfig = Pick<DataConfig, 'data'> & { readonly presets: { readonly defaultRepresentation: string } };

export function entryParams(ctx: StructCommandContext, config: EntryConfig, v: Values, bonds?: PD.Any): PD.Params {
  const entries = config.data.entries;
  const ids = Object.keys(entries);
  const sourceId =
    typeof v.source === 'string' && Object.hasOwn(entries, v.source) ? v.source : ids.includes('pdb') ? 'pdb' : ids[0];
  const source = entries[sourceId];
  const servers = entryServers(source);
  const named = typeof v.provider === 'string' && v.provider ? v.provider : undefined;
  const serverId = serverOf(servers, named, config.data.providers.pdb);
  const server = serverId === undefined ? undefined : servers[serverId];
  const fallback = serverOf(servers, undefined, config.data.providers.pdb);
  const id = source.id ?? { label: 'Id(s)', description: 'One or more comma/space separated ids.' };
  const idParam = Array.isArray(v.ids)
    ? PD.Value<string | readonly string[]>([], { label: id.label, description: id.description, isRequired: true })
    : PD.Text(id.example ?? '', { label: id.label, description: id.description, isRequired: true });
  const choiceOf = server?.choice;
  return {
    source: optional(
      choice(
        v.source,
        PD.Select(
          ids.includes('pdb') ? 'pdb' : ids[0],
          ids.map((k): [string, string] => [k, entries[k].label]),
          {
            label: 'Source',
            ...(source.description ? { description: source.description } : {}),
          },
        ),
      ),
    ),
    ids: idParam,
    provider: optional(
      hasServerChoice(servers)
        ? choice(
            named,
            PD.Select(
              fallback ?? '',
              Object.entries(servers).map(([k, s]): [string, string] => [k, s.label]),
              {
                label: 'Server',
              },
            ),
          )
        : // a source of one template has no server to name: what is given is not read
          PD.Text('', { isHidden: true }),
    ),
    ...(choiceOf
      ? {
          [choiceOf.arg]: optional(
            PD.Select(
              choiceOf.default,
              Object.entries(choiceOf.files).map(([k, f]): [string, string] => [k, f.label ?? k]),
              { label: choiceOf.label },
            ),
          ),
        }
      : {}),
    asTrajectory: optional(
      PD.Boolean(false, { label: 'As Trajectory', description: 'Load all entries into a single trajectory.' }),
    ),
    ...structureParams(ctx, config.presets.defaultRepresentation, v, bonds),
  };
}

/**
 * A trajectory part as v5's `LoadTrajectory` takes it: a URL or a file (exactly one, the check's), the format (v5's
 * first of the part's categories the default, `auto` an added option, detection) and, for a model, whether it is
 * binary. Every field optional: a host's part is what it names (a format left out is detected).
 */
function trajectoryPart(
  formats: FormatRegistry,
  categories: readonly string[],
  label: string,
  binary: boolean,
  info: PD.Info = {},
) {
  const options = formatOptions(formats, categories);
  const params: PD.Params = {
    // v5's: a URL param (its value a URL or an asset's), a file param taking files of the part's kind (v5's `accept`)
    url: optional(PD.Url('', { label: 'URL' })),
    file: optional(PD.File({ label, accept: formatExtensions(formats, categories) })),
    format: optional(PD.Select(options[0]?.[0] ?? 'auto', [...options, ['auto', 'Auto']], { label: 'Format' })),
  };
  if (binary) params.binary = optional(PD.Boolean(false, { label: 'Is Binary' }));
  return PD.Group(params, { label, ...info });
}

/** `data.load-trajectory`'s params: v5's `LoadTrajectory`'s parts, then the plugin's own (a box, a label, a preset). */
export function trajectoryParams(formats: FormatRegistry): PD.Params {
  return {
    model: trajectoryPart(formats, ['structure', 'trajectory-topology'], 'Model', true, { isRequired: true }),
    coordinates: trajectoryPart(formats, ['coordinates'], 'Coordinates', false, { isRequired: true }),
    box: optional(
      trajectoryPart(formats, ['coordinates', 'other'], 'Periodic box', false, {
        description: 'A periodic boxes file (NAMD .xsc).',
      }),
    ),
    label: optional(PD.Text('', { label: 'Label' })),
    preset: optional(PD.Value<string | { id: string; params?: object }>('auto')),
    copy: optional(PD.Boolean(false)),
  };
}

/** v5's `Download`'s `asResponse` unset is `true` (a response the reader reads as text or binary). */
const asResponseOf = (p: { asResponse?: boolean }) => p.asResponse ?? true;

/**
 * `data.download`'s params: v5's `Download` transformer's (the tree's root's "Download"), its labels, descriptions,
 * defaults and example URL: `url`, `label`, `isBinary` (hidden while `asResponse`), `asResponse` (true), `decompress`
 * (auto). What it makes is the data node, read by nothing (plugin › Loading › Params).
 */
export function downloadParams() {
  return {
    url: PD.Url('https://www.ebi.ac.uk/pdbe/static/entry/1cbs_updated.cif', {
      description: 'Resource URL. Must be the same domain or support CORS.',
      // v5's example is where a form starts, never what a run without a URL loads
      isRequired: true,
    }),
    label: optional(PD.Text('')),
    isBinary: optional(
      PD.Boolean(false, {
        description: 'If true, download data as binary (string otherwise). Ignored with asResponse.',
        hideIf: (p: { asResponse?: boolean }) => asResponseOf(p),
      }),
    ),
    asResponse: optional(
      PD.Boolean(true, {
        description:
          'If true (the default), hold the bytes and let the parser read them as text or binary (Response Data); isBinary is ignored. False: String or Binary Data, as isBinary says.',
      }),
    ),
    decompress: optional(
      PD.Select<'auto' | 'none'>(
        'auto',
        [
          ['auto', 'Auto'],
          ['none', 'None'],
        ],
        {
          description:
            'Auto: gzip data (told by its bytes, not the name) is inflated, as a server that sends .gz files without Content-Encoding needs. None: the bytes as received.',
        },
      ),
    ),
  };
}
