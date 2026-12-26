/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import {
  type StructureNumbers,
  structureNumbering,
} from '@molstar/engine/behavior/dynamic/custom-props/structure-info';
import type { PluginContext } from '@molstar/engine/context';
import type { CheckpointLevel, CheckpointSession } from '../../commands/checkpoint.js';

// Which model, structure and chains of the scene each is, what their themes color by (plugin › Themes › Several
// structures): given by the engine's `StructureInfo` before anything is drawn, but for a published document's
// (`State.UpdateOptions.isPublished`).

/** The cells of a MolViewSpec document, an app's too, by their refs. */
const isDocuments = (ref: string) => ref.startsWith('!mvs');
const isPicture = (transformer: string) => transformer.endsWith('.structure-representation-3d');

/** The places as a session keeps them: given back before its structures are made, never after (`before`). */
export function palettePlaces(engine: PluginContext): CheckpointLevel & { readonly session: CheckpointSession } {
  const numbering = structureNumbering(engine);
  numbering.isEarly = true;
  return {
    id: 'palette-places',
    // they follow the tree, which says itself that it changed; the engine keeps those of what an undo brings back
    revision: () => 0,
    checkpoint: () => undefined,
    restore: () => {},
    session: {
      kind: 'palette-places',
      item: 'place',
      param: 'place',
      include: 'scene',
      refs: true,
      items: () => {
        const { numbers, asFirst, isPlain } = numbering.open();
        // (none where an open gives them the same anyway: a document's it draws all as the first, `before`)
        const isOne = ![...numbers.values()].some((n) => n.index);
        if (isPlain && (isOne || ![...engine.state.data.cells.keys()].some(isDocuments))) return [];
        return [
          ...[...numbers].map(([id, value]) => ({ id, value })),
          ...asFirst.map((id) => ({ id, value: AsFirst })),
        ];
      },
      value: () => undefined,
      before: (items, cells) => {
        const numbers = new Map<string, StructureNumbers>();
        for (const { id, value } of items) {
          const place = read(value);
          if (place) numbers.set(id, place);
        }
        // a document's session that says nothing (one of before there were places) opens as the document does
        const asFirst = items.length
          ? items.filter((i) => i.value === AsFirst).map((i) => i.id)
          : cells.filter((c) => isDocuments(c.ref) && isPicture(c.transformer)).map((c) => c.ref);
        numbering.bringBack({ numbers, asFirst }, cells);
      },
    },
  };
}

/** A picture's: drawn before its structure had a place. */
const AsFirst = 'as-first';

const isCount = (n: unknown): n is number => Number.isInteger(n) && (n as number) >= 0 && (n as number) < 1e9;

/** A place of a file, which may say anything. */
function read(value: unknown): StructureNumbers | undefined {
  const { index, offset } = (value ?? {}) as Partial<StructureNumbers>;
  if (!isCount(index)) return undefined;
  if (offset !== undefined && !(isCount(offset?.auth) && isCount(offset?.label))) return undefined;
  return { index, ...(offset ? { offset: { auth: offset.auth, label: offset.label } } : {}) };
}
