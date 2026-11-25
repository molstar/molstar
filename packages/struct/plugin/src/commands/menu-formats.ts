/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The command menu's formats port (plugin › Commands › Menu): what a field with a `format` reads as, the same port for
// the sentence's completions and `run`'s check (`@molstar/ui` commands §2.2). Built in: `target`, read by the target
// reader (plugin › Targets): live words, the composed keywords, named selections, examples to fill; a broken query is
// explained with its position. A part adds its own through `StructFeature.menu.formats`; a name twice fails creation.

import type { CommandFormat, CommandFormats, CommandMenuPrefix, FormatCompletion } from '@molstar/ui/commands/types';
import { fuzzyScore } from '@molstar/ui/commands/match';
import { codeMessage } from '../reporting/codes.js';
import { codedError, isCodedError } from '../reporting/errors.js';
import type { StructCommandManager } from './table.js';
import type { StructCommandContext } from './types.js';

/** What a part's prefixes are made with: the context commands run in, and the commands. */
export interface StructMenuContext extends StructCommandContext {
  readonly commands: StructCommandManager;
}

/** A part's command menu contributions (`StructFeature.menu`): DOM-free, the viewer draws them. */
export interface StructMenuContribution {
  /** Field formats by name (a command's `fields[param].format`): checked by `run`, completed by the sentence. */
  readonly formats?: Readonly<Record<string, CommandFormat<StructCommandContext>>>;
  /** Prefixes that turn the menu into another list (`@` a scene node, a dialect's word); the first part's char wins. */
  prefixes?(ctx: StructMenuContext): readonly CommandMenuPrefix[];
}

/** The live words a target field reads, before the keywords. */
const LiveWords: readonly FormatCompletion[] = [
  { value: 'selection', label: 'selection', detail: 'the current selection' },
  { value: 'focus', label: 'focus', detail: 'the focused part' },
  { value: 'all', label: 'all', detail: 'everything' },
];

/** Shown on an empty field: forms to adapt (taken as text for editing, never run as they are). */
const Examples: readonly FormatCompletion[] = [
  { value: 'A:12-40', label: 'A:12-40', detail: 'an address: chain A, residues 12 to 40', fill: true },
  { value: 'A:12-40.CA', label: 'A:12-40.CA', detail: 'an address with an atom name', fill: true },
];

/** At most this many completions: a field's list is a screenful, the rest found by typing. */
const MaxCompletions = 24;

/** `target`: the target reader's text forms (plugin › Targets). */
export const TargetFormat: CommandFormat<StructCommandContext> = {
  hint: () => 'A keyword, an address (A:12-40), a named selection or a query',
  check(text, ctx) {
    try {
      ctx.targets.read(text);
      return { ok: true, value: text.trim() };
    } catch (e) {
      const message = e instanceof Error ? e.message : String(e);
      // a name that reads two ways (a named selection and a keyword) is readable: say how to choose
      if (isCodedError(e) && e.code === 'struct.target.ambiguous')
        return { ok: false, message, hint: 'Rename the selection, or write the keyword in another case' };
      return { ok: false, message, ...(isCodedError(e) && e.detail ? { hint: e.detail } : {}) };
    }
  },
  complete(text, ctx) {
    const named = (ctx.models as { selection?: { named: { value: readonly { name: string }[] } } }).selection;
    const all: FormatCompletion[] = [
      ...LiveWords,
      ...(named?.named.value ?? []).map((n) => ({ value: n.name, label: n.name, detail: 'named selection' })),
      ...ctx.targets.keywords.map((k) => ({ value: k.name, label: k.name, detail: k.description })),
    ];
    const q = text.trim();
    if (!q) return [...all.slice(0, MaxCompletions - Examples.length), ...Examples];
    const scored: [FormatCompletion, number][] = [];
    for (const c of all) {
      const s = fuzzyScore(c.label, q);
      if (s !== undefined) scored.push([c, s]);
    }
    scored.sort((a, b) => b[1] - a[1]);
    return scored.slice(0, MaxCompletions).map(([c]) => c);
  },
};

/** The formats port: the built-in `target`, then each part's (a name twice: `struct.compose.duplicate-format`). */
export function menuFormats(
  parts: readonly { readonly id: string; readonly menu?: StructMenuContribution }[],
): CommandFormats<StructCommandContext> {
  const byName = new Map<string, [owner: string, format: CommandFormat<StructCommandContext>]>([
    ['target', ['core', TargetFormat]],
  ]);
  for (const part of parts) {
    for (const [name, format] of Object.entries(part.menu?.formats ?? {})) {
      const taken = byName.get(name);
      if (taken) {
        const code = 'struct.compose.duplicate-format';
        throw codedError(code, codeMessage(code, { name, a: taken[0], b: part.id }), undefined, undefined, {
          name,
          owners: [taken[0], part.id],
        });
      }
      byName.set(name, [part.id, format]);
    }
  }
  return { get: (name) => byName.get(name)?.[1] };
}
