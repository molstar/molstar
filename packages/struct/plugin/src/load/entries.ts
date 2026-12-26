/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Entry sources (plugin › Loading › Entries): what an entry load reads, by its source, its server and the server's
// choice (PDBe's variant, an encoding), and the file's URL. Pure, no engine: the loads' params, checks and runs read it,
// and a test builds every URL offline.

import { codeMessage } from '../reporting/codes.js';
import { codedError } from '../reporting/errors.js';
import type { LogAction } from '../reporting/log.js';
import type { EntryFile, EntryServer, EntrySourceConfig } from './config.js';

/** The plain providers' labels (a source's `url` by provider). */
const ProviderLabels: Readonly<Record<string, string>> = { pdbe: 'PDBe', rcsb: 'RCSB PDB', pdbj: 'PDBj' };

/**
 * A source's servers: its `url` read as servers when it has one (one template: a single server named `''`, which no
 * provider names), else its `servers`.
 */
export function entryServers(source: EntrySourceConfig): Readonly<Record<string, EntryServer>> {
  if (typeof source.url === 'string')
    return { '': { label: source.label, file: { url: source.url, ...(source.name ? { name: source.name } : {}) } } };
  if (source.url) {
    const byProvider = Object.entries(source.url).map(([k, url]) => [
      k,
      { label: ProviderLabels[k] ?? k, file: { url } },
    ]);
    return Object.fromEntries(byProvider);
  }
  return source.servers ?? {};
}

/** Whether a load names the server (a source of one template has none to name). */
export const hasServerChoice = (servers: Readonly<Record<string, EntryServer>>) => !Object.hasOwn(servers, '');

/**
 * The server a load reads: the one it names (none of the source's: undefined, never a fallback); unnamed, `fallback`
 * (`config.data.providers.pdb`) where the source has it, else its first.
 */
export function serverOf(
  servers: Readonly<Record<string, EntryServer>>,
  named: string | undefined,
  fallback: string,
): string | undefined {
  if (!hasServerChoice(servers)) return '';
  if (named) return Object.hasOwn(servers, named) ? named : undefined;
  return Object.hasOwn(servers, fallback) ? fallback : Object.keys(servers)[0];
}

/** The file a server reads by the load's args: its one file, or its choice's (the arg, else the choice's default). */
export function fileOf(server: EntryServer, args: object): EntryFile | undefined {
  if (server.file) return server.file;
  const choice = server.choice;
  if (!choice) return undefined;
  const v = (args as Record<string, unknown>)[choice.arg];
  return choice.files[v === undefined || v === '' ? choice.default : String(v)];
}

/** An id an entry template may hold: letters, digits, `_`, `.`, `-`, never `..` (it would change the path). */
export const EntryId = /^(?!.*\.\.)[A-Za-z0-9_.-]+$/;

/** `struct.data.bad-id`: an id that would change the entry URL's path, query or host. */
export function badId(id: string) {
  const code = 'struct.data.bad-id';
  return codedError(code, codeMessage(code, { id }), undefined, undefined, { field: 'ids' });
}

/**
 * An entry's URL by a template: `{id}` as given, `{ID}` upper case, `{id_lower}` lower case, `{id_hash}` the PDB's
 * divided folder (the second and third characters from the end, lower case: right for both forms of an id), `{<name>}` a value of `values` (a map's `{detail}`).
 */
export function entryUrl(template: string, id: string, values: Readonly<Record<string, string | number>> = {}): string {
  if (!EntryId.test(id)) throw badId(id);
  let url = template
    .replaceAll('{ID}', id.toUpperCase())
    .replaceAll('{id_lower}', id.toLowerCase())
    .replaceAll('{id_hash}', id.toLowerCase().slice(-3, -1))
    .replaceAll('{id}', id);
  for (const [k, v] of Object.entries(values)) url = url.replaceAll(`{${k}}`, encodeURIComponent(String(v)));
  return url;
}

/**
 * `struct.data.entry-not-found`: a PDB entry its server does not have, and where else it may be. Nothing is asked
 * elsewhere unsaid: an integrative structure is at PDB-IHM alone, and nothing in an id tells one. `action`: what the
 * Log offers.
 */
export function entryNotFound(
  entries: Readonly<Record<string, EntrySourceConfig>>,
  id: string,
  args: { readonly provider?: string },
  fallback: string,
  action: LogAction | undefined,
) {
  const servers = entryServers(entries.pdb);
  const tried = serverOf(servers, args.provider, fallback)!;
  const other = Object.keys(servers).find((k) => k !== tried);
  const ihm = entries['pdb-ihm'];
  const elsewhere = [
    ...(other ? [`Try ${servers[other].label}: { provider: '${other}' }. `] : []),
    ...(ihm ? [`Integrative structures are at ${ihm.label}: { source: 'pdb-ihm' }. `] : []),
  ].join('');
  const code = 'struct.data.entry-not-found';
  const message = codeMessage(code, { id: id.toUpperCase(), server: servers[tried].label, elsewhere });
  return codedError(code, message, undefined, undefined, { status: 404, ...(ihm && action ? { action } : {}) });
}

/** What one id of an entry load reads: its URL (an index's, when `index` names the field), binary or not. */
export interface EntryLocation {
  readonly id: string;
  /** What the download is called, v5's ("PDBe: 1tqn (updated cif)"); the id upper case where the source says none. */
  readonly label: string;
  readonly url: string;
  readonly binary: boolean;
  readonly index?: string;
}

/**
 * Where an id of a source is read by a load's args (`provider` and the server's choice), as v5's `DownloadStructure`
 * builds it: the source's `idOf` first (it is checked after, so it never widens what an id may hold), then the
 * template. Undefined when the args name a server or a file the source lacks (the check refuses those first).
 */
export function entryLocation(
  source: EntrySourceConfig,
  id: string,
  args: { readonly provider?: string } & object,
  fallback: string,
  values?: Readonly<Record<string, string | number>>,
): EntryLocation | undefined {
  const servers = entryServers(source);
  const name = serverOf(servers, args.provider, fallback);
  const file = name === undefined ? undefined : fileOf(servers[name], args);
  if (!file) return undefined;
  if (!EntryId.test(id)) throw badId(id);
  const url = entryUrl(file.url, source.idOf ? source.idOf(id) : id, values);
  const label = source.labelOf ? source.labelOf(id) : file.name ? entryUrl(file.name, id) : id.toUpperCase();
  return { id, label, url, binary: file.binary ?? source.binary, ...(file.index ? { index: file.index } : {}) };
}
