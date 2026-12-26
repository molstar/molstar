/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { locationName } from '@molstar/core/util/location-name';
import { pdbId, shortPdbId } from '@molstar/core/util/pdb-id';
import type { StructPluginConfig } from '../config.js';
import { addressName } from '../features/security/index.js';
import { oneLine } from '../security/text.js';

/** What names a load, of the loads' arguments. */
interface LoadArgs {
  readonly label?: string;
  readonly ids?: string | readonly string[];
  readonly id?: string;
  readonly url?: string | { readonly url: string };
  readonly files?: readonly { readonly name: string }[];
  readonly file?: { readonly name: string };
  readonly model?: LoadArgs;
}

const entryOf = (id: string) => (pdbId(id) ? shortPdbId(id) : id).toUpperCase();

/** What a load is of, in a few words (plugin › Loading › A load under way): its ids, its file's name, its address's. */
export const loadSubject = (args: LoadArgs, config?: StructPluginConfig): string =>
  oneLine(
    subjectOf(args, (address) => (config ? addressName(config, address) : locationName(address))),
    80,
  );

function subjectOf(args: LoadArgs, nameOf: (address: string) => string): string {
  if (args.label) return args.label;
  const ids = typeof args.ids === 'string' ? args.ids.split(/[\s,;]+/).filter(Boolean) : args.ids;
  if (ids?.length) return ids.length > 3 ? `${ids.length} entries` : ids.map(entryOf).join(', ');
  if (args.id) return entryOf(args.id);
  if (args.files?.length) return args.files.length > 1 ? `${args.files.length} files` : args.files[0].name;
  if (args.file) return args.file.name;
  if (args.model) return subjectOf(args.model, nameOf);
  return args.url ? nameOf(urlOf(args.url)) : 'Data';
}

const urlOf = (url: NonNullable<LoadArgs['url']>) => (typeof url === 'string' ? url : url.url);

/** A structure's name as names are compared: `pdb_00001cbs` and `1CBS` are one. */
export const nameKey = (name: string) => entryOf(name.trim()).toLowerCase();

/** The names (`nameKey`) what a load brings can be meant by before it is there: its label, its entries, its files. */
export function loadNames(args: LoadArgs): ReadonlySet<string> {
  const files = [...(args.files ?? []), ...(args.file ? [args.file] : [])].map((f) => f.name);
  if (args.url) files.push(locationName(urlOf(args.url)));
  const ids = typeof args.ids === 'string' ? args.ids.split(/[\s,;]+/) : (args.ids ?? []);
  const stems = files.map((f) => f.replace(/\.gz$/i, '').replace(/\.[^.]+$/, ''));
  const names = [args.label, args.id, ...ids, ...files, ...stems].flatMap((n) => (n ? [nameKey(n)] : []));
  return new Set([...names, ...(args.model ? loadNames(args.model) : [])]);
}
