/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `structure` format (plugin › Commands, The adapter): a loaded structure by its name or its ref, its value the ref.
// Apart from the menu's chunk: a host's run reads it before any menu exists (a name resolved to its ref).

import { fuzzyScore } from '@molstar/ui/commands/match';
import type { CommandFormat, FormatCompletion } from '@molstar/ui/commands/types';
import { sceneDisplayLabels } from '../models/scene-labels.js';
import type { SceneNode } from '../models/scene-types.js';
import type { StructCommandContext } from './types.js';

type Ctx = StructCommandContext;

/** At most this many completions: a field's list is a screenful, the rest found by typing. */
const MaxCompletions = 24;

/** The names refs were shown by: a structure removed between the choice and the run is still said by its name. */
const Named = new Map<string, string>();
const MaxNamed = 256;

/** The loaded structures, each with its name as the scene's rows show it ("1CBS", "1CBS (2)"; EC-32). */
export function structuresOf(ctx: Ctx): { ref: string; name: string; label: string }[] {
  const roots = (ctx.models as { scene?: { roots: { value: readonly SceneNode[] } } }).scene?.roots.value ?? [];
  const structures = roots.filter((n) => n.kind === 'structure');
  const names = sceneDisplayLabels(structures);
  return structures.map((n) => {
    const name = names.get(n.id) ?? n.label;
    if (Named.get(n.id) !== name) {
      if (Named.size >= MaxNamed) Named.delete(Named.keys().next().value as string);
      Named.set(n.id, name);
    }
    return { ref: n.id, name, label: n.label };
  });
}

/** The one loaded structure's ref, when exactly one is loaded (the menu's start for a `structure` field). */
export function soleStructure(ctx: Ctx): string | undefined {
  const all = structuresOf(ctx);
  return all.length === 1 ? all[0]!.ref : undefined;
}

/**
 * `structure`: a loaded structure by its name or its ref, its value the ref; the loaded ones its choices, each by its
 * name, and its value reads as the name in the sentence. Empty is the command's own default; a name not loaded is
 * not found, naming the loaded ones (a ref gone since it was picked by its name).
 */
export const StructureFormat: CommandFormat<Ctx> = {
  hint: (ctx) => (structuresOf(ctx).length ? 'A loaded structure, by its name' : 'Nothing is loaded'),
  check(text, ctx) {
    const t = text.trim();
    // none named: the command's own default (the first, the current ones)
    if (!t) return { ok: true, value: '' };
    const all = structuresOf(ctx);
    const lower = t.toLowerCase();
    const byRef = all.find((s) => s.ref === t);
    if (byRef) return { ok: true, value: byRef.ref };
    // its name as shown, else its plain label when one structure has it
    const byName = all.find((s) => s.name.toLowerCase() === lower);
    if (byName) return { ok: true, value: byName.ref };
    const byLabel = all.filter((s) => s.label.toLowerCase() === lower);
    if (byLabel.length === 1) return { ok: true, value: byLabel[0]!.ref };
    return {
      ok: false,
      notFound: true,
      code: 'struct.scene.not-found',
      message: `No structure “${Named.get(t) ?? t}”`,
      hint: all.length ? `Loaded: ${all.map((s) => s.name).join(', ')}.` : 'Nothing is loaded.',
    };
  },
  complete(text, ctx) {
    const q = text.trim();
    const rows = structuresOf(ctx).map((s) => ({ value: s.ref, label: s.name, detail: 'structure' }));
    if (!q) return rows.slice(0, MaxCompletions);
    const scored: [FormatCompletion, number][] = [];
    for (const r of rows) {
      const sc = fuzzyScore(r.label, q);
      if (sc !== undefined) scored.push([r, sc]);
    }
    scored.sort((a, b) => b[1] - a[1]);
    return scored.slice(0, MaxCompletions).map(([r]) => r);
  },
  label: (value, ctx) => structuresOf(ctx).find((s) => s.ref === value)?.name ?? Named.get(value),
};
