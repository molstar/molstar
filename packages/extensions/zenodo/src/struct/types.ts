/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Zenodo's Struct* shapes (the package's `_spec`): ids and the commands' args and results the stub, the loaded part
// and the viewer part share. No engine code.

export const ZenodoId = 'zenodo';
export const ZenodoSectionId = 'zenodo.home';

export const ZenodoCommandIds = {
  list: 'zenodo.list',
  load: 'zenodo.load',
} as const;

/** Zenodo's records API (v5's): `<api>/<record id>`. */
export const ZenodoRecordsApi = 'https://zenodo.org/api/records';

/** What a file can be loaded as (v5's import types; a structure file is also a trajectory's topology). */
export type ZenodoFileKind = 'structure' | 'topology' | 'coordinates' | 'volume' | 'compressed';

/** A file of a record: its name, size and address, what it can be loaded as and its format (none: not readable). */
export interface ZenodoFile {
  readonly name: string;
  readonly size: number;
  readonly url: string;
  readonly kinds: readonly ZenodoFileKind[];
  readonly format?: string;
  readonly binary?: boolean;
}

/** `zenodo.list`'s result: the record's id, its title (the record's text: drawn as text) and its files. */
export interface ZenodoListing {
  readonly id: string;
  readonly title: string;
  readonly files: readonly ZenodoFile[];
}

/** `zenodo.list { record }`: an id (`1234567`), a DOI (`10.5281/zenodo.1234567`) or a link to the record. */
export interface ListArgs {
  readonly record: string;
}

/** A file to read: its address, format and encoding. */
export interface ZenodoSource {
  readonly url: string;
  readonly format: string;
  readonly binary: boolean;
}

/**
 * `zenodo.load` (v5's Import File): a structure, a volume or an archive (each of its files), or a trajectory of a
 * topology and its coordinates.
 */
export type LoadArgs =
  | ({ readonly kind: 'structure' | 'volume' | 'compressed' } & ZenodoSource)
  | {
      readonly kind: 'trajectory';
      readonly topology: ZenodoSource;
      /** No `binary`: a coordinates format says its own encoding (`data.load-trajectory`'s coordinates part). */
      readonly coordinates: Omit<ZenodoSource, 'binary'>;
    };

/** A record id from what a person typed: digits, the DOI's or the link's trailing number; none: not one. */
export function recordIdOf(text: string): string | undefined {
  const t = text.trim();
  if (/^\d+$/.test(t)) return t;
  const m = /(?:zenodo\.|\/records?\/)(\d+)(?:[/?#].*)?$/i.exec(t);
  return m?.[1];
}
