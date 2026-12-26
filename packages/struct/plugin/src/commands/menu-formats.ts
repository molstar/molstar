/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The command menu's formats port (plugin › Commands › Menu): what a field with a `format` reads as, the same port for
// the sentence's completions and `run`'s check (`@molstar/ui` commands §2.2). Built in: `target`, read by the target
// reader (plugin › Targets): live words, the composed keywords, named selections, examples to fill; a broken query is
// explained with its position; and `structure` (`structure-format.ts`), a loaded structure by its name. A part adds
// its own through `StructFeature.menu.formats`. The menu model's chunk: the manager's port reads these once a menu model
// exists (`structure` before one too).

import type { CommandFormat, CommandFormats, FormatCompletion } from '@molstar/ui/commands/types';
import { rankBy } from '@molstar/ui/text/match';
import { isCodedError } from '../reporting/errors.js';
import { nothingWords, numbersWords, otherAs, readAs } from '../selection/numbers-read.js';
import type { Counts, QueryLanguage, ResolvedTarget, Target } from '../selection/types.js';
import type { StructMenuContribution } from './menu-contribution.js';
import { SceneFormats } from './structure-format.js';
import { nodeWords, targetWords } from './target-words.js';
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

/** A target's text as a person reads it: a node it names by its row's name. */
const nameOf = (text: string, ctx: Ctx) => targetWords(text, nodeWords(ctx.models.scene));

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
      // its detail is for whoever makes the page (plugin › Errors)
      return { ok: false, message };
    }
    const nothing = selectsNothing(read.target, ctx);
    if (nothing) {
      const numbers = ctx.targets.numbersRead(ctx.targets.resolveLoci(read.target));
      const where = [...new Set((Array.isArray(read.target.structures) ? read.target.structures : []) as string[])];
      return {
        ok: false,
        notFound: true,
        message: `Nothing matches “${nameOf(text, ctx)}”`,
        hint:
          (where.length
            ? `Searched ${where.map((r) => labelOf(ctx, r)).join(', ')}.`
            : 'Searched the current structures.') +
          (numbers ? ` Read ${numbers.selects ? 'by' : 'as'} ${numbersWords(numbers)}.` : ''),
      };
    }
    return { ok: true, value: read.value };
  },
  // a node by its row's name (`@ref`), the ref what is sent; any other text as it is
  label: (value, ctx) => (value.startsWith('@') ? nameOf(value, ctx) : undefined),
  complete(text, ctx, language) {
    const named = (ctx.models as { selection?: { named: { value: readonly { name: string }[] } } }).selection;
    const all: FormatCompletion[] = [
      ...liveWords(ctx),
      ...(named?.named.value ?? []).map((n) => ({ value: n.name, label: n.name, detail: 'named selection' })),
      ...ctx.targets.keywords.map((k) => ({ value: k.name, label: k.name, detail: k.description })),
    ];
    const q = text.trim();
    if (!q) return once([...all.slice(0, MaxCompletions - Examples.length), ...Examples]);
    const found = rankBy(all, q, (c) => c.label);
    return once([...readRows(q, ctx, language), ...found.slice(0, MaxCompletions)]);
  },
};

/**
 * What the text reads as: a query explained (its language, what it selects); in two structures or more, one row per
 * structure, each the target in that one (`@<ref>: <target>`, EC-5). An address the two numberings read
 * differently: a row with how it is read, and one with the same digits (or letter) in the other, each with what it selects.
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
  const loci = ctx.targets.resolveLoci(read.target);
  const nothing = r.byStructure.size ? nothingWords(ctx.targets.emptyParts(loci)) : '';
  if (nothing) out.push({ value: read.value, label: text, detail: `${nothing} · ${countText(r.count)}` });
  const numbers = ctx.targets.numbersRead(loci);
  if (numbers) {
    if (r.byStructure.size && !nothing)
      out.push({ value: read.value, label: text, detail: `${readAs(numbers)} · ${countText(r.count)}` });
    const { other } = numbers;
    const o = other && ctx.targets.resolve({ ...read.target, select: ctx.targets.read(other).select });
    if (o && o.byStructure.size) {
      const value = ctx.targets.print(o.target) ?? other;
      out.push({ value, label: other, detail: `${otherAs(numbers)} · ${countText(o.count)}` });
    }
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
  const byName = new Map<string, CommandFormat<StructCommandContext>>([['target', TargetFormat], ...SceneFormats]);
  for (const part of parts)
    for (const [name, format] of Object.entries(part.menu?.formats ?? {}))
      if (!byName.has(name)) byName.set(name, format);
  return { get: (name) => byName.get(name) };
}
