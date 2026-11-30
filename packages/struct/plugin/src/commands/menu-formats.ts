/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The command menu's formats port (plugin › Commands › Menu): what a field with a `format` reads as, the same port for
// the sentence's completions and `run`'s check (`@molstar/ui` commands §2.2). Built in: `target`, read by the target
// reader (plugin › Targets): live words, the composed keywords, named selections, examples to fill; a broken query is
// explained with its position; and `structure`, a loaded structure by its name. A part adds its own through `StructFeature.menu.formats`. The menu model's chunk: the
// manager's port reads these once a menu model exists.

import type { CommandFormat, CommandFormats, FormatCompletion } from '@molstar/ui/commands/types';
import { fuzzyScore } from '@molstar/ui/commands/match';
import { isCodedError } from '../reporting/errors.js';
import { sceneDisplayLabels } from '../models/scene-labels.js';
import type { SceneNode } from '../models/scene-types.js';
import type { Counts, QueryLanguage, ResolvedTarget, Target } from '../selection/types.js';
import type { StructMenuContribution } from './menu-contribution.js';
import type { StructCommandContext } from './types.js';

export type { StructMenuContext, StructMenuContribution } from './menu-contribution.js';

/** The live words a target field reads, before the keywords: the selection's with its count now (EC-13). */
function liveWords(ctx: Ctx): FormatCompletion[] {
  const summary = (ctx.models as { selection?: { summary: { value: { count: Counts } } } }).selection?.summary.value;
  const now = !summary ? '' : summary.count.atoms ? ` · ${countText(summary.count)}` : ' · nothing selected';
  return [
    { value: 'selection', label: 'selection', detail: `the current selection${now}` },
    { value: 'focus', label: 'focus', detail: 'the focused part' },
    { value: 'all', label: 'all', detail: 'everything' },
  ];
}

/** Shown on an empty field: forms to adapt (taken as text for editing, never run as they are). */
const Examples: readonly FormatCompletion[] = [
  { value: 'A:12-40', label: 'A:12-40', detail: 'an address: chain A, residues 12 to 40', fill: true },
  { value: 'A:12-40.CA', label: 'A:12-40.CA', detail: 'an address with an atom name', fill: true },
];

/** At most this many completions: a field's list is a screenful, the rest found by typing. */
const MaxCompletions = 24;

type Ctx = StructCommandContext;
type Scene = {
  get?(ref: string): { label: string } | undefined;
  node?(ref: string): { value: { label: string } | undefined };
};

/** A structure's label for a row ("1CBS"), else its ref. */
function labelOf(ctx: Ctx, ref: string): string {
  const scene = (ctx.models as { scene?: Scene }).scene;
  return scene?.node?.(ref).value?.label ?? ref;
}

const countText = (c: Counts) =>
  `${c.residues} residue${c.residues === 1 ? '' : 's'} · ${c.atoms} atom${c.atoms === 1 ? '' : 's'}`;

/** The text read, by the control's language when it is a query not naming its own; its value as the reader prints. */
function readText(text: string, ctx: Ctx, language?: string): { target: Target; value: string } {
  const t = text.trim();
  const target = ctx.targets.read(t);
  const reread =
    language && 'query' in target.select && !/^[a-z][a-z-]*:\s/i.test(t)
      ? ctx.targets.read(t, { language: language as QueryLanguage })
      : target;
  return { target: reread, value: reread === target ? t : (ctx.targets.print(reread) ?? t) };
}

/** Reads, but names nothing (EC-5): a keyword, an address, a query or a name; the live forms and nodes never. */
function selectsNothing(target: Target, ctx: Ctx): ResolvedTarget | undefined {
  const a = target.select;
  if (!('keyword' in a || 'address' in a || 'query' in a || 'expression' in a)) return undefined;
  let r: ResolvedTarget;
  try {
    r = ctx.targets.resolve(target);
  } catch {
    // no structure to look in: what is loaded is the command's `when` (EC-6)
    return undefined;
  }
  return r.byStructure.size === 0 ? r : undefined;
}

/**
 * One row per text a row inserts, the first kept: a live word and a keyword of one name (`all`), a named selection named
 * as a keyword, a query read back as a row the reader also lists.
 */
function once(rows: readonly FormatCompletion[]): FormatCompletion[] {
  const seen = new Set<string>();
  return rows.filter((r) => !seen.has(r.value) && !!seen.add(r.value));
}

/** `target`: the target reader's text forms (plugin › Targets): a query's language as its second control (EC-5). */
export const TargetFormat: CommandFormat<Ctx> = {
  hint: () => 'A keyword, an address (A:12-40), a named selection or a query',
  control(text, ctx) {
    const t = text.trim();
    if (!t || /^[a-z][a-z-]*:\s/i.test(t)) return undefined;
    try {
      if (!('query' in ctx.targets.read(t).select)) return undefined;
    } catch (e) {
      // a broken query is a query still: its language may be the fix
      if (!isCodedError(e) || e.code !== 'struct.target.invalid-query') return undefined;
    }
    return {
      label: 'Language',
      options: ctx.targets.languages.map((l) => [l.id, l.title] as const),
      default: ctx.targets.defaultLanguage,
    };
  },
  check(text, ctx, language) {
    let read: { target: Target; value: string };
    try {
      read = readText(text, ctx, language);
    } catch (e) {
      const message = e instanceof Error ? e.message : String(e);
      // a name that reads two ways (a named selection and a keyword) is readable: say how to choose
      if (isCodedError(e) && e.code === 'struct.target.ambiguous')
        return { ok: false, message, hint: 'Rename the selection, or write the keyword in another case' };
      return { ok: false, message, ...(isCodedError(e) && e.detail ? { hint: e.detail } : {}) };
    }
    const nothing = selectsNothing(read.target, ctx);
    if (nothing) {
      const where = [...new Set((Array.isArray(read.target.structures) ? read.target.structures : []) as string[])];
      return {
        ok: false,
        notFound: true,
        message: `Nothing matches “${text.trim()}”`,
        hint: where.length
          ? `Searched ${where.map((r) => labelOf(ctx, r)).join(', ')}.`
          : 'Searched the current structures.',
      };
    }
    return { ok: true, value: read.value };
  },
  complete(text, ctx, language) {
    const named = (ctx.models as { selection?: { named: { value: readonly { name: string }[] } } }).selection;
    const all: FormatCompletion[] = [
      ...liveWords(ctx),
      ...(named?.named.value ?? []).map((n) => ({ value: n.name, label: n.name, detail: 'named selection' })),
      ...ctx.targets.keywords.map((k) => ({ value: k.name, label: k.name, detail: k.description })),
    ];
    const q = text.trim();
    if (!q) return once([...all.slice(0, MaxCompletions - Examples.length), ...Examples]);
    const scored: [FormatCompletion, number][] = [];
    for (const c of all) {
      const s = fuzzyScore(c.label, q);
      if (s !== undefined) scored.push([c, s]);
    }
    scored.sort((a, b) => b[1] - a[1]);
    return once([...readRows(q, ctx, language), ...scored.slice(0, MaxCompletions).map(([c]) => c)]);
  },
};

/** The loaded structures, each with its name as the scene's rows show it ("1CBS", "1CBS (2)"; EC-32). */
function structuresOf(ctx: Ctx): { ref: string; name: string; label: string }[] {
  const roots = (ctx.models as { scene?: { roots: { value: readonly SceneNode[] } } }).scene?.roots.value ?? [];
  const structures = roots.filter((n) => n.kind === 'structure');
  const names = sceneDisplayLabels(structures);
  return structures.map((n) => ({ ref: n.id, name: names.get(n.id) ?? n.label, label: n.label }));
}

/**
 * `structure`: a loaded structure by its name or its ref, its value the ref (plugin › Commands, The adapter); the
 * loaded ones its choices, each by its name, and its value reads as the name in the sentence.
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
      message: `No structure “${t}”`,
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
  label: (value, ctx) => structuresOf(ctx).find((s) => s.ref === value)?.name,
};

/**
 * What the text reads as: a query explained (its language, what it selects); in two structures or more, one row per
 * structure, each the target in that one (`@<ref>: <target>`, EC-5).
 */
function readRows(text: string, ctx: Ctx, language?: string): FormatCompletion[] {
  let read: { target: Target; value: string };
  let r: ResolvedTarget;
  try {
    read = readText(text, ctx, language);
    r = ctx.targets.resolve(read.target);
  } catch {
    return [];
  }
  const a = read.target.select;
  const out: FormatCompletion[] = [];
  if ('query' in a && r.byStructure.size) {
    const title = ctx.targets.languages.find((l) => l.id === a.language)?.title ?? a.language;
    const where = [...r.byStructure.keys()].map((ref) => labelOf(ctx, ref)).join(', ');
    out.push({
      value: read.value,
      label: text,
      detail: `${title} · ${countText(r.count)}`,
      explanation: `Read as a ${title} query: ${a.query}\nSelects ${countText(r.count)} in ${where}.`,
    });
  }
  if (r.byStructure.size > 1 && !Array.isArray(read.target.structures)) {
    // two of one name read "1CBS" and "1CBS (2)" (EC-32)
    const seen = new Map<string, number>();
    for (const [ref, { count }] of r.byStructure) {
      const one = ctx.targets.print({ ...read.target, structures: [ref] });
      const label = labelOf(ctx, ref);
      const n = (seen.get(label) ?? 0) + 1;
      seen.set(label, n);
      const name = n > 1 ? `${label} (${n})` : label;
      if (one) out.push({ value: one, label: `${name} · ${text}`, detail: countText(count) });
    }
  }
  return out;
}

/**
 * The formats port: the built-in `target`, then each part's (a name twice was refused when the part was composed or
 * loaded: `struct.compose.duplicate-format`, the menu host's).
 */
export function menuFormats(
  parts: readonly { readonly id: string; readonly menu?: StructMenuContribution }[],
): CommandFormats<StructCommandContext> {
  const byName = new Map<string, CommandFormat<StructCommandContext>>([
    ['target', TargetFormat],
    ['structure', StructureFormat],
  ]);
  for (const part of parts)
    for (const [name, format] of Object.entries(part.menu?.formats ?? {}))
      if (!byName.has(name)) byName.set(name, format);
  return { get: (name) => byName.get(name) };
}
