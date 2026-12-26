/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Home's Zenodo section's model (the package's `_spec`, Viewer part), with no DOM: v5's `ZenodoImportUI` as states.
// The record's form (v5's "Zenodo ID."), List files (`zenodo.list`), the record's line with Clear, then v5's import
// form (a structure, a trajectory's topology and coordinates, a volume, a ZIP: each its files) and Load file
// (`zenodo.load`). Every action is a command run as the person's.

import { formatBytes } from '@molstar/core/util';
import { derive, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructResult } from '@molstar/struct-plugin';
import type { OwnAction } from '@molstar/ui/components/action/action';
import { Pending } from '@molstar/ui/components/button/pending';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import {
  type LoadArgs,
  ZenodoCommandIds as Ids,
  type ZenodoFile,
  type ZenodoFileKind,
  type ZenodoListing,
  type ZenodoSource,
} from './types.js';

/** v5's record form. */
export const RecordParams = { record: PD.Text('', { description: 'Zenodo ID.' }) };

/** A file as an import option: `url|format|binary` (v5's value) and `name (size)` (v5's label). */
const optionOf = (f: ZenodoFile): [string, string] => [
  `${f.url}|${f.format}|${f.binary}`,
  `${f.name} (${formatBytes(f.size)})`,
];
const sourceOf = (value: string): ZenodoSource => {
  const [url, format, binary] = value.split('|');
  return { url, format, binary: binary === 'true' };
};

/** v5's `createImportParams`: the import types the record's files allow, each its files; none: no type. */
export function importParams(files: readonly ZenodoFile[]) {
  const of = (k: ZenodoFileKind) => files.filter((f) => f.kinds.includes(k)).map(optionOf);
  const [structure, topology, coordinates, volume, compressed] = (
    ['structure', 'topology', 'coordinates', 'volume', 'compressed'] as const
  ).map(of);
  const params: PD.Params = {};
  let first = '';
  if (structure.length) {
    first = 'structure';
    params.structure = PD.Select(structure[0][0], structure);
  }
  if (topology.length && coordinates.length) {
    first ||= 'trajectory';
    params.trajectory = PD.Group(
      { topology: PD.Select(topology[0][0], topology), coordinates: PD.Select(coordinates[0][0], coordinates) },
      { isFlat: true },
    );
  }
  if (volume.length) {
    first ||= 'volume';
    params.volume = PD.Select(volume[0][0], volume);
  }
  if (compressed.length) {
    first ||= 'compressed';
    params.compressed = PD.Select(compressed[0][0], compressed);
  }
  return { type: PD.MappedStatic(first, Object.keys(params).length ? params : { '': PD.EmptyGroup() }) };
}

/** The import form's value as `zenodo.load`'s args (none: nothing readable). */
export function loadArgsOf(value: { name: string; params: unknown }): LoadArgs | undefined {
  const { name, params } = value;
  if (name === 'trajectory') {
    const p = params as { topology: string; coordinates: string };
    const { binary: _, ...coordinates } = sourceOf(p.coordinates);
    return { kind: 'trajectory', topology: sourceOf(p.topology), coordinates };
  }
  if (name === 'structure' || name === 'volume' || name === 'compressed')
    return { kind: name, ...sourceOf(params as string) };
  return undefined;
}

export class ZenodoSectionModel {
  readonly record = new ParamsFormModel(RecordParams);
  /** The record listed (v5's `record`), none before List files and after Clear. */
  readonly listing = new State<ZenodoListing | undefined>(undefined);
  /** v5's import form for the record's files; none without a record. */
  readonly importForm = new State<ParamsFormModel<ReturnType<typeof importParams>> | undefined>(undefined);
  /** Nothing readable in the record (v5's "No supported files"). */
  readonly empty = new State(false);
  readonly #pending = new Pending<'list' | 'load'>();
  /** List files, at work until the record is listed. */
  readonly listFiles: OwnAction = this.#pending.action('list', {
    label: 'List files',
    reason: derive(this.record.values, (v) => (v.record.trim() ? undefined : "Type a Zenodo record's id, DOI or link")),
    run: () => this.list(),
  });
  /** Load file, at work until the file is loaded. */
  readonly loading: OwnAction = this.#pending.action('load', { label: 'Load file', run: () => this.load() });

  constructor(private readonly run: (id: string, args: object) => Promise<StructResult>) {}

  /** List files: the record's files listed (`zenodo.list`); a failure is the status line's, the form kept. */
  async list(): Promise<StructResult> {
    const r = await this.run(Ids.list, { record: this.record.values.value.record });
    if (r.ok) {
      const listing = r.value as ZenodoListing;
      const params = importParams(listing.files);
      this.listing.set(listing);
      this.empty.set(!params.type.defaultValue.name);
      this.importForm.set(new ParamsFormModel(params));
    }
    return r;
  }

  /** Clear: back to the record's form (v5's `clearRecord`). */
  clear() {
    this.listing.set(undefined);
    this.importForm.set(undefined);
    this.empty.set(false);
  }

  /** Load file: the chosen file loaded (`zenodo.load`). */
  async load(): Promise<StructResult | undefined> {
    const form = this.importForm.value;
    const args = form && loadArgsOf(form.values.value.type as { name: string; params: unknown });
    if (!args) return undefined;
    return this.run(Ids.load, args);
  }
}
