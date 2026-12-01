/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Where a ModelCIF model's PAE is, when Model Archive ships it apart from the model: a CIF file of its own listed in
// `ma_entry_associated_files`, or an entry of a zip listed there and described in `ma_associated_archive_file_details`.
// Either is the file whose content is "local pairwise QA scores". Finding it only; `struct/plugin.ts` fetches it.

import type { CifCategory, CifFrame } from '@molstar/io/reader/cif';

/** The PAE file: the CIF at `url`, or the entry `path` of the zip at `url`. */
export interface AssociatedPae {
  readonly url: string;
  readonly path?: string;
}

const PaeContent = 'local pairwise qa scores';
const CifFormats = new Set(['cif', 'bcif']);

/** A category's column as lower-case text by row; undefined for every row when the column is missing. */
function lowered(category: CifCategory, name: string): (row: number) => string | undefined {
  const field = category.getField(name);
  return field ? (row) => field.str(row).toLowerCase() : () => undefined;
}

/** `address` against `base`, or undefined when it is no URL there. */
function resolved(address: string, base: string | undefined): string | undefined {
  try {
    return new URL(address, base).href;
  } catch {
    return undefined;
  }
}

/** The model's associated PAE file, its address resolved against `base` (the model's own). */
export function associatedPaeOf(frame: CifFrame, base?: string): AssociatedPae | undefined {
  const files = frame.categories.ma_entry_associated_files;
  if (!files) return undefined;
  const url = files.getField('file_url');
  if (!url) return undefined;
  const type = lowered(files, 'file_type');
  const format = lowered(files, 'file_format');
  const content = lowered(files, 'file_content');

  // a file of its own comes first, wherever it is listed
  for (let row = 0; row < files.rowCount; row++) {
    if (type(row) !== 'file' || !CifFormats.has(format(row) ?? '') || content(row) !== PaeContent) continue;
    const href = resolved(url.str(row), base);
    if (href) return { url: href };
  }

  const entries = frame.categories.ma_associated_archive_file_details;
  const fileId = files.getField('id');
  if (!entries || !fileId) return undefined;
  const archiveId = entries.getField('archive_file_id');
  const path = entries.getField('file_path');
  if (!archiveId || !path) return undefined;
  const entryFormat = lowered(entries, 'file_format');
  const entryContent = lowered(entries, 'file_content');

  for (let e = 0; e < entries.rowCount; e++) {
    if (!CifFormats.has(entryFormat(e) ?? '') || entryContent(e) !== PaeContent) continue;
    const id = archiveId.str(e);
    for (let row = 0; row < files.rowCount; row++) {
      if (fileId.str(row) !== id || type(row) !== 'archive' || format(row) !== 'zip') continue;
      const href = resolved(url.str(row), base);
      if (href) return { url: href, path: path.str(e) };
    }
  }
  return undefined;
}
