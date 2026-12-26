/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What `structure(…)` reads (`_spec` §3): by the text alone an entry of a database or a file, a file's format by its
// name. Nothing is guessed from a file's bytes, and nothing that is not told is asked for elsewhere.

import { locationName } from '@molstar/core/util/location-name';
import { nearest } from '@molstar/core/util/nearest';
import { codedError } from '@molstar/struct-plugin';
import { accessionOf, entryOf } from '@molstar/struct-plugin/extension';
import type { StructureSource } from '../parts.js';

/** A structure to read: a database's entry, whose file is yet to be found, or a file. */
export type Origin = { readonly entry: { readonly id: string; readonly source: string } } | File;
interface File {
  readonly url: string;
  readonly format: string;
  /** Its bytes, yet to be read: `url` is their name only. */
  readonly blob?: Blob;
}

export interface Read {
  /** The same for the same structure, whatever is said of it. */
  readonly key: string;
  readonly origin: Origin;
  readonly type: NonNullable<StructureSource['type']>;
  readonly assembly?: string;
  /** How much of the crystal. */
  readonly symmetry?: Readonly<Record<string, unknown>>;
}

/** A file's ending and the MolViewSpec format it is. */
const Endings: Readonly<Record<string, string>> = {
  cif: 'mmcif',
  mmcif: 'mmcif',
  mcif: 'mmcif',
  bcif: 'bcif',
  pdb: 'pdb',
  ent: 'pdb',
  pdbqt: 'pdbqt',
  gro: 'gro',
  xyz: 'xyz',
  mol: 'mol',
  sdf: 'sdf',
  sd: 'sdf',
  mol2: 'mol2',
};
/** What `format` may be. */
export const Formats = [...new Set(Object.values(Endings))];

const refused = (message: string) => codedError('struct.parts.no-structure', message);
/** The format an address's name says: `.gz` looked through, what follows `?` left out. */
export function formatOf(url: string): string | undefined {
  const ending = /\.([a-z0-9]+)(?:\.gz)?$/i.exec(url.split(/[?#]/)[0])?.[1].toLowerCase();
  return ending !== undefined && Object.hasOwn(Endings, ending) ? Endings[ending] : undefined;
}

const isAddress = (text: string) => /^[a-z][a-z0-9+.-]*:/i.test(text) || text.includes('/') || !!formatOf(text);

function fileOf(url: string, format: string | undefined): File {
  if (format !== undefined) {
    const known = Formats.includes(format) ? format : Endings[format.toLowerCase()];
    if (!known) throw refused(`No format '${format}'; there is ${Formats.join(', ')}`);
    return { url, format: known };
  }
  const told = formatOf(url);
  if (told) return { url, format: told };
  throw refused(
    `Nothing in the name '${locationName(url).slice(0, 60)}' says what the file is. Write: structure({ url: '…', format: 'pdb' }); formats: ${Formats.join(', ')}`,
  );
}

function entry(text: string): Origin {
  const found = entryOf(text);
  if (found) return { entry: found };
  const t = text.trim();
  const accession = accessionOf(t);
  if (accession)
    throw refused(
      `'${t}' is a UniProt accession, a protein and not a structure. Its prediction: structure('AF-${accession}-F1')`,
    );
  throw refused(
    `'${t.slice(0, 60)}' is no structure. Write a PDB entry ('1cbs'), an AlphaFold one ('AF-P04637-F1') or a file ('./my.cif')`,
  );
}

function originOf(source: string | StructureSource): Origin {
  if (typeof source === 'string') return isAddress(source.trim()) ? fileOf(source.trim(), undefined) : entry(source);
  if (source.url !== undefined) return fileOf(String(source.url), source.format);
  if (source.entry !== undefined) {
    if (source.source === undefined) return entry(String(source.entry));
    return { entry: { id: String(source.entry), source: source.source } };
  }
  const { data } = source;
  if (data === undefined || data === null) {
    const name = ['url', 'entry', 'data'].find((k) => k in source);
    throw refused(
      `Its ${name} is ${String(data)}: not there yet? Leave the structure out until it is: file && structure(…)`,
    );
  }
  const isBlob = typeof Blob !== 'undefined' && data instanceof Blob;
  const name = isBlob && 'name' in data ? String(data.name) : undefined;
  const format = source.format ?? (name && formatOf(name));
  if (!format) throw refused(`What is the data? structure({ data, format: 'pdb' }); formats: ${Formats.join(', ')}`);
  const file = fileOf('', format);
  if (isBlob) return { ...file, url: blobName(data), blob: data };
  if (typeof data !== 'string' && !(data instanceof ArrayBuffer) && !ArrayBuffer.isView(data))
    throw refused("The data is a file's text, its bytes or the file itself: structure({ data: file, format: 'pdb' })");
  return { ...file, url: `data:application/octet-stream;base64,${base64(data)}` };
}

const BlobNames = new WeakMap<Blob, string>();
let blobs = 0;
/** One name a file: the same one given again is not another structure. */
function blobName(blob: Blob): string {
  let name = BlobNames.get(blob);
  if (!name) BlobNames.set(blob, (name = `blob ${++blobs}`));
  return name;
}

/** The file of an origin that is bytes yet to be read. */
export async function blobFile({ blob, format }: File): Promise<File> {
  return { format, url: `data:application/octet-stream;base64,${base64(await blob!.arrayBuffer())}` };
}

function base64(data: string | ArrayBuffer | ArrayBufferView): string {
  const bytes =
    typeof data === 'string'
      ? new TextEncoder().encode(data)
      : ArrayBuffer.isView(data)
        ? new Uint8Array(data.buffer, data.byteOffset, data.byteLength)
        : new Uint8Array(data);
  let text = '';
  for (let i = 0; i < bytes.length; i += 0x8000) text += String.fromCharCode(...bytes.subarray(i, i + 0x8000));
  return btoa(text);
}

const Types: readonly string[] = ['assembly', 'model', 'symmetry_mates', 'symmetry'];

/** How much of the crystal is asked for: of the type that has it, and a size that ends. */
function symmetryOf(more: Partial<StructureSource>, type: string): Record<string, unknown> | undefined {
  const { radius, ijk_min, ijk_max } = more;
  const none = (name: string, of: string) =>
    refused(`'${name}' does nothing here: it is of type: '${of}'. Write: structure({ …, type: '${of}', ${name}: … })`);
  if (radius !== undefined) {
    if (type !== 'symmetry_mates') throw none('radius', 'symmetry_mates');
    if (!(typeof radius === 'number' && radius > 0 && radius <= 100))
      throw refused(`radius: ${String(radius)} is none: how far around it, in Å, up to 100`);
  }
  for (const [name, v] of Object.entries({ ijk_min, ijk_max })) {
    if (v === undefined) continue;
    if (type !== 'symmetry') throw none(name, 'symmetry');
    const isCell = Array.isArray(v) && v.length === 3 && v.every((x) => Number.isInteger(x) && Math.abs(x) <= 5);
    if (!isCell) throw refused(`${name}: a cell of the crystal is three whole numbers from -5 to 5: [0, 0, 0]`);
  }
  const isBackward = [0, 1, 2].find((i) => (ijk_min ?? [0, 0, 0])[i] > (ijk_max ?? [0, 0, 0])[i]);
  if (isBackward !== undefined)
    throw refused(
      `ijk_min [${ijk_min ?? '0,0,0'}] is above ijk_max [${ijk_max ?? '0,0,0'}]: the cells go from the first to the last. Write: ijk_min: [-1, -1, -1], ijk_max: [1, 1, 1]`,
    );
  const given = Object.entries({ radius, ijk_min, ijk_max }).filter(([, v]) => v !== undefined);
  return given.length ? Object.fromEntries(given) : undefined;
}

/** What a structure's source says to read; what cannot be read is thrown, with the line to write. */
export function readSource(source: string | StructureSource): Read {
  const origin = originOf(source);
  const more: Partial<StructureSource> = typeof source === 'string' ? {} : source;
  // a prediction has no assembly, and asking for one would only be answered with a warning
  const isPrediction = 'entry' in origin && origin.entry.source === 'afdb';
  const type = more.type ?? (isPrediction ? 'model' : 'assembly');
  if (!Types.includes(type)) {
    const near = nearest(String(type), Types);
    throw refused(
      `There is no type '${String(type).slice(0, 40)}'${near ? `; did you mean '${near}'?` : ':'} 'assembly' is the biological one, 'model' the file as it is, 'symmetry_mates' and 'symmetry' its crystal`,
    );
  }
  const symmetry = symmetryOf(more, type);
  const assembly = type === 'assembly' && more.assembly_id !== undefined ? String(more.assembly_id) : undefined;
  const key = JSON.stringify([{ ...origin, blob: undefined }, type, assembly ?? null, ...(symmetry ? [symmetry] : [])]);
  return { key, origin, type, ...(assembly !== undefined ? { assembly } : {}), ...(symmetry ? { symmetry } : {}) };
}
