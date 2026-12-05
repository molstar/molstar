/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// AlphaFold DB's PAE on Struct* (the package's `_spec`, Reads): which entry a structure is, where its PAE JSON is (the
// API's `paeDocUrl`, else the conventional file in the versions known), and the JSON as a matrix. Every read is a
// `read(url)` the caller makes through its run's asset manager (judged by the read policy): nothing here fetches.

/** An AlphaFold DB entry: `AF-P04637-F1`, `AF-P04637-2-F1` for an isoform, the model file's version when it said. */
export interface AfdbEntry {
  readonly id: string;
  readonly accession: string;
  readonly fragment: number;
  readonly version?: number;
}

/** An AlphaFold DB id in any text: a UniProt accession (an isoform's suffix kept) and a fragment. */
export const AfdbIdPattern = /AF-([A-Z0-9]+(?:-\d+)?)-F(\d+)/i;

/** The entry the first of `texts` naming one names (entry id, labels, file name, address: in order of trust). */
export function afdbEntryOf(texts: readonly (string | undefined)[]): AfdbEntry | undefined {
  for (const t of texts) {
    const m = t && AfdbIdPattern.exec(t);
    if (!m) continue;
    const accession = m[1].toUpperCase();
    const fragment = Number(m[2]);
    const v = /_v(\d+)(?:[^0-9]|$)/i.exec(t.slice(m.index + m[0].length));
    return { id: `AF-${accession}-F${fragment}`, accession, fragment, ...(v ? { version: Number(v[1]) } : {}) };
  }
  return undefined;
}

export const AfdbHost = 'alphafold.ebi.ac.uk';
export const afdbApiUrl = (accession: string) => `https://${AfdbHost}/api/prediction/${encodeURIComponent(accession)}`;
export const afdbPaeUrl = (entry: AfdbEntry, version: number) =>
  `https://${AfdbHost}/files/${entry.id}-predicted_aligned_error_v${version}.json`;

/** The versions the conventional address is tried in when the API does not say, after the model's own. */
const FallbackVersions = [6, 4];

const isAfdbUrl = (url: string) => {
  try {
    const u = new URL(url);
    return u.protocol === 'https:' && (u.hostname === AfdbHost || u.hostname.endsWith(`.${AfdbHost}`));
  } catch {
    return false;
  }
};
const versionOfUrl = (url: string) => {
  const v = /_v(\d+)\.json(?:$|[?#])/i.exec(url);
  return v ? Number(v[1]) : undefined;
};

/** Why a PAE could not be got: its message is for the person ("AlphaFold DB did not answer."). */
export class AfdbError extends Error {}

/**
 * The entry's PAE JSON and where it came from: the API's `paeDocUrl` for this id and fragment (an AlphaFold DB address
 * only), else the conventional file in the model's version, the API's latest and the known ones. `read` reads a URL as
 * JSON (rejecting when it cannot); a read refused by the policy rejects at once with its reason. A file of another
 * version than the model's comes with a note.
 */
export async function readAfdbPae(
  entry: AfdbEntry,
  read: (url: string) => Promise<unknown>,
  signal?: AbortSignal,
): Promise<{ url: string; json: unknown; note?: string }> {
  const tried: string[] = [];
  let unreachable: string | undefined;
  const attempt = async (url: string) => {
    if (tried.includes(url)) return undefined;
    tried.push(url);
    try {
      return { url, json: await read(url) };
    } catch (e) {
      if (signal?.aborted || isRefusal(e)) throw e;
      unreachable ??= e instanceof Error ? e.message : String(e);
      return undefined;
    }
  };
  let doc: string | undefined;
  let latest: number | undefined;
  const api = await attempt(afdbApiUrl(entry.accession));
  const found = (Array.isArray(api?.json) ? api.json : []).find(
    (e): e is Record<string, unknown> =>
      !!e && typeof e === 'object' && String((e as Record<string, unknown>).entryId).toUpperCase() === entry.id,
  );
  if (typeof found?.paeDocUrl === 'string' && isAfdbUrl(found.paeDocUrl)) doc = found.paeDocUrl;
  if (typeof found?.latestVersion === 'number') latest = found.latestVersion;
  const order = [
    ...(doc && (!entry.version || versionOfUrl(doc) === entry.version) ? [doc] : []),
    ...(entry.version ? [afdbPaeUrl(entry, entry.version)] : []),
    ...(doc ? [doc] : []),
    ...[latest, ...FallbackVersions].flatMap((v) => (v ? [afdbPaeUrl(entry, v)] : [])),
  ];
  for (const url of order) {
    const got = await attempt(url);
    if (!got) continue;
    const v = versionOfUrl(url);
    const note =
      entry.version && v && v !== entry.version
        ? `The model file is version ${entry.version}, but this PAE is version ${v}: its errors may belong to another prediction.`
        : undefined;
    return { ...got, ...(note ? { note } : {}) };
  }
  throw new AfdbError(
    unreachable && !api ? 'AlphaFold DB did not answer.' : `AlphaFold DB has no PAE for ${entry.id}.`,
  );
}

/** A read the policy refused (its code is a `struct.security.*`): never retried at another address. */
const isRefusal = (e: unknown) => String((e as { code?: unknown } | null)?.code ?? '').startsWith('struct.security.');

/**
 * AlphaFold DB's PAE JSON (a list of one object, or the object): `predicted_aligned_error` rows (row i: residue i
 * aligned on, column j: residue j scored), or the older residue pairs with their distance. Row-major `size` × `size`;
 * a message when it is not one.
 */
export function readPaeJson(json: unknown): { size: number; values: Float32Array; max: number } | string {
  const o = (Array.isArray(json) ? json[0] : json) as Record<string, unknown> | null;
  if (!o || typeof o !== 'object') return 'not an object or a list of one';
  let max = 0;
  const rows = o.predicted_aligned_error;
  if (Array.isArray(rows)) {
    const n = rows.length;
    const values = new Float32Array(n * n);
    for (let i = 0; i < n; i++) {
      const row = rows[i];
      if (!Array.isArray(row) || row.length !== n) return `row ${i} is not a list of ${n} numbers`;
      for (let j = 0; j < n; j++) {
        const v = typeof row[j] === 'number' ? row[j] : Number.NaN;
        values[i * n + j] = v;
        if (v > max) max = v;
      }
    }
    return { size: n, values, max };
  }
  const [r1, r2, d] = [o.residue1, o.residue2, o.distance];
  if (!Array.isArray(r1) || !Array.isArray(r2) || !Array.isArray(d) || r1.length !== d.length || r2.length !== d.length)
    return 'no predicted_aligned_error, and no residue1, residue2 and distance lists of one length';
  const n = Math.round(Math.sqrt(d.length));
  if (n * n !== d.length) return `${d.length} distances are not N × N`;
  const values = new Float32Array(n * n).fill(Number.NaN);
  for (let k = 0; k < d.length; k++) {
    const [i, j] = [r1[k], r2[k]];
    if (!Number.isInteger(i) || !Number.isInteger(j) || i < 1 || j < 1 || i > n || j > n)
      return `pair ${k} (residue1 ${i}, residue2 ${j}) is not two residues 1..${n}`;
    const v = typeof d[k] === 'number' ? d[k] : Number.NaN;
    values[(i - 1) * n + (j - 1)] = v;
    if (v > max) max = v;
  }
  return { size: n, values, max };
}
