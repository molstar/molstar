/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { codeMessage } from '../reporting/codes.js';
import { codedError } from '../reporting/errors.js';
import { importWords } from '../reporting/import-words.js';
import { plainText } from '../security/text.js';
import { MolScriptLanguage } from './molscript.js';
import type { AddedWords } from './word-registry.js';
import type { QueryLanguage, QueryLanguageEntry } from './types.js';

// Why a query's text does not compile, said as a coded error.

/** The languages the feature `QueryLanguages` brings, by name: known here without it, to say that it is missing. */
export const LanguageTitles: Readonly<Record<string, string>> = {
  pymol: 'PyMOL',
  vmd: 'VMD',
  jmol: 'Jmol',
  chimerax: 'ChimeraX',
};

/** A residue by its name in each language, for a bare name nothing reads. */
const ResidueQueries: Readonly<Record<string, (name: string) => string>> = {
  pymol: (name) => `resn ${name}`,
  vmd: (name) => `resname ${name}`,
  jmol: (name) => `[${name}]`,
  chimerax: (name) => `:${name}`,
};

/** What to write for a word nothing has: the call that adds it, with the word in it. */
export function howToAdd({ word, compared }: { readonly word: string; readonly compared: boolean }): string {
  const name = word.toLowerCase();
  const what = compared ? "values: [{ chain: 'A', residue: 45, value: 0.9 }]" : "select: '…'";
  return `A page can add it: await plugin.targets.addWords('page', [{ name: '${name}', about: '…', ${what} }])`;
}

/**
 * Text of a language (the configured one, or its prefix's) where no feature brings it: said so, never read as
 * MolScript, whose error is about another language than the one written (`data.error`). What composes it is the page's
 * to know: the detail.
 */
export function notComposed(text: string, language: QueryLanguage, composed: Iterable<string>) {
  const r = MolScriptLanguage.compile(text);
  const code = 'struct.target.no-language';
  const title = LanguageTitles[language];
  const message = codeMessage(code, {
    language: title ?? language,
    text: plainText(text, 80).text,
  });
  const add = title && `Add the feature: ${importWords('QueryLanguages', '@molstar/struct-plugin/default')}`;
  return codedError(code, message, add, undefined, {
    language,
    text,
    ...(add ? { add } : {}),
    ...('error' in r ? { error: r.error } : {}),
    allowed: [...composed],
  });
}

/** What a language's `compile` answers for a text it does not read. */
type Unread = Extract<ReturnType<QueryLanguageEntry['compile']>, { readonly error: string }>;

/** What a broken query is told about: the text, its language, and what is composed and added. */
export interface QueryErrorContext {
  readonly text: string;
  readonly language: QueryLanguage;
  readonly entry: QueryLanguageEntry;
  readonly words: AddedWords | undefined;
  /** The names being added while the words' chunk loads. */
  readonly adding: ReadonlySet<string>;
  readonly languages: readonly string[];
  readonly readsAsChimeraX: (text: string) => boolean;
}

/** The error of a query's text that did not compile. */
export function queryError(r: Unread, context: QueryErrorContext) {
  const { text, language, entry, words, adding: pending, languages, readsAsChimeraX } = context;
  const at = r.offset === undefined ? '' : ` at ${r.offset + 1}`;
  const command = r.unknown && words?.get(r.unknown.word)?.word;
  if (command && 'run' in command)
    return codedError(
      'struct.target.invalid-query',
      `${entry.title} query${at}: '${command.name}' is a command, not a selection`,
      undefined,
      undefined,
      { language, text },
    );
  // a word nothing has: how to add it is the page's to know, never the reader's (plugin › Errors)
  const adding = r.unknown && pending.has(r.unknown.word.toLowerCase());
  const add = adding ? 'It is being added: await plugin.targets.addWords(…) first' : r.unknown && howToAdd(r.unknown);
  // the whole text one short name: a residue's, which no structure here has (`#residueName`)
  const residue =
    r.unknown?.word.toLowerCase() === text.toLowerCase() && /^(?:[A-Z0-9]{2,5}|[a-z0-9]{2,3})$/.test(text);
  const byName = residue && ResidueQueries[language]?.(text.toUpperCase());
  const within = languages.find((id) => new RegExp(`\\W${id}\\s*:(?!:)`, 'i').test(text));
  if (within)
    return codedError(
      'struct.target.invalid-query',
      `${entry.title} query${at}: '${within}:' starts a whole text, it is not a part of one`,
      undefined,
      undefined,
      { language, text },
    );
  if (language !== 'chimerax' && readsAsChimeraX(text)) {
    const said = `This is ChimeraX's: write chimerax: ${text}`;
    return codedError(
      'struct.target.invalid-query',
      `${entry.title} query${at}: ${r.error}. ${said}`,
      undefined,
      undefined,
      {
        language,
        text,
        ...(r.offset === undefined ? {} : { offset: r.offset }),
      },
    );
  }
  return codedError(
    'struct.target.invalid-query',
    `${entry.title} query${at}: ${r.error}${byName ? `${/[.?!]$/.test(r.error) ? '' : '.'} A residue by its name: ${byName}` : ''}`,
    add || undefined,
    undefined,
    {
      language,
      text,
      ...(r.offset === undefined ? {} : { offset: r.offset }),
      ...(r.unknown ? { unknown: r.unknown.word, add } : {}),
    },
  );
}
