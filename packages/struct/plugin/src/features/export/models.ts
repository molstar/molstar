/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The models' export (plugin › Canvas › Export, Models): v5's model export. Each structure is a file of its own (mmCIF
// or BinaryCIF, its categories copied whole, named by its entry); one is the file, several a zip of them. A
// selection's atoms only when asked. Multi-model and coarse structures are left out with the reason, as v5 does. A
// chunk of its own, loaded at the first export.

import type { RuntimeContext } from '@molstar/core/task';
import { utf8ByteCount, utf8Write } from '@molstar/core/util/utf8';
import { zip } from '@molstar/core/util/zip/zip';
import { Structure, StructureElement, to_mmCIF, Unit } from '@molstar/model/model/structure';
import type { StructFile } from '../../engine/ports.js';

export type ModelFormat = 'mmcif' | 'bcif';

/** What is exported: a structure's label and data (as drawn: its tip's), a selection's loci (remapped onto it). */
export interface ModelSource {
  readonly label: string;
  readonly data: Structure;
  readonly selected?: StructureElement.Loci;
}

/** A file's base name from a label: no path separators or white space. */
export function baseName(label: string): string {
  return label.trim().replace(/[^A-Za-z0-9_.-]+/g, '_') || 'structure';
}

/** Why a structure is left out (v5's rules), or undefined. */
export function skipReason(s: Structure): string | undefined {
  if (s.models.length > 1) return 'several models: a multi-model export is not supported';
  if (s.units.some((u) => !Unit.isAtomic(u))) return 'coarse: a non-atomic export is not supported';
  if (s.elementCount === 0) return 'no atoms';
  return undefined;
}

export interface ModelsExport {
  readonly file?: StructFile;
  /** The structures left out, with why. */
  readonly skipped: readonly { label: string; reason: string }[];
}

export async function modelsFile(
  runtime: RuntimeContext,
  sources: readonly ModelSource[],
  format: ModelFormat,
): Promise<ModelsExport> {
  const ext = format === 'bcif' ? 'bcif' : 'cif';
  const files: [string, Uint8Array<ArrayBuffer>][] = [];
  const skipped: { label: string; reason: string }[] = [];
  const names = new Map<string, number>();
  for (const s of sources) {
    // the selection's loci onto the structure as drawn (a transform's structure is another instance)
    const data = s.selected
      ? StructureElement.Loci.toStructure(
          s.selected.structure === s.data ? s.selected : StructureElement.Loci.remap(s.selected, s.data),
        )
      : s.data;
    const reason = skipReason(data);
    if (reason) {
      skipped.push({ label: s.label, reason });
      continue;
    }
    const name = baseName(s.label);
    const n = (names.get(name) ?? 0) + 1;
    names.set(name, n);
    const out = to_mmCIF(name, data, format === 'bcif', { copyAllCategories: true });
    files.push([`${n > 1 ? `${name}_${n}` : name}.${ext}`, typeof out === 'string' ? utf8(out) : out]);
  }
  if (files.length === 0) return { skipped };
  if (files.length === 1) {
    const [name, bytes] = files[0];
    return {
      file: { name, bytes, type: format === 'bcif' ? 'application/octet-stream' : 'chemical/x-mmcif' },
      skipped,
    };
  }
  const buffer = await zip(runtime, Object.fromEntries(files));
  return {
    file: {
      name: `structures.${ext}.zip`,
      bytes: new Uint8Array(buffer, 0, buffer.byteLength),
      type: 'application/zip',
    },
    skipped,
  };
}

function utf8(text: string): Uint8Array<ArrayBuffer> {
  const bytes = new Uint8Array(utf8ByteCount(text));
  utf8Write(bytes, 0, text);
  return bytes;
}

/** Whether a structure is one of the scene's (a type guard for the command's sources). */
export const isStructure = (s: unknown): s is Structure => s instanceof Structure;
