/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructFeature } from '../spec.js';
import type { Expression } from '@molstar/struct-query-language/language/expression';
import type { LanguageWords } from '@molstar/struct-query-language/transpilers/words';
import type { AddedWord, OwnedWord } from './added-words.js';
import { BuiltInKeywords } from './keywords.js';
import { MolScriptLanguage } from './molscript.js';
import type { AddedWords } from './word-registry.js';
import type { QueryLanguage, QueryLanguageEntry, Ref, ScriptExpression, Target, TargetKeyword } from './types.js';
import { SecondaryStructureSymbol } from './address-forms.js';

/** What the vocabulary asks of the reader that owns it. */
export interface VocabularyHost {
  /** An added word's text compiled: it names no selection. */
  compileWord(source: string, language: QueryLanguage): ScriptExpression;
  /** For no structure (a word checked as it is added): the first one's. */
  models(): ReturnType<ConstructorParameters<typeof AddedWords>[0]['models']>;
  loadedModels(): ReturnType<ConstructorParameters<typeof AddedWords>[0]['loaded']>;
  /** `fn`, what it compiles being for `structure`. */
  for<T>(structure: Ref, fn: () => T): T;
  /** The selection saved by a name. */
  namedTarget(name: string): Target | undefined;
  namedExpression(name: string): ScriptExpression | undefined;
  /** A residue's name as a loaded structure writes it. */
  residueName(name: string): string | undefined;
  /** The keywords changed: a text compiled before may name one. */
  changed(): void;
  /** Words were added again. */
  addedAgain(names: readonly string[]): void;
}

/**
 * The composed keywords and languages, and the words added to them (plugin › Targets › Added words): what a text may
 * name.
 */
export class TargetVocabulary {
  #keywordList: readonly TargetKeyword[] = [];
  readonly languages: readonly QueryLanguageEntry[];

  /** The composed keywords, without the added words. */
  readonly #composed: ReadonlyMap<string, TargetKeyword>;
  /** The added words, once there is one (its chunk); reading a text never waits for it. */
  #words: AddedWords | undefined;
  /** The names being added while that chunk loads. */
  readonly #adding = new Set<string>();

  /** The keywords by lower-case name, with the added words that select. */
  readonly byName = new Map<string, TargetKeyword>();
  /** The composed languages by id. */
  readonly byId = new Map<string, QueryLanguageEntry>();

  constructor(
    parts: readonly StructFeature[],
    private readonly host: VocabularyHost,
  ) {
    const keywords = [...BuiltInKeywords];
    const languages: QueryLanguageEntry[] = [MolScriptLanguage];
    for (const part of parts) {
      keywords.push(...(part.targets?.keywords ?? []));
      languages.push(...(part.targets?.languages ?? []));
    }
    for (const k of keywords) this.byName.set(k.name.toLowerCase(), k);
    for (const l of languages) this.byId.set(l.id, l);
    this.languages = [...this.byId.values()];
    this.#composed = new Map(this.byName);
    this.#keywordList = [...new Set(this.byName.values())];
  }

  /** The keywords composed, and the words added that select. */
  get keywords(): readonly TargetKeyword[] {
    return this.#keywordList;
  }

  get list(): readonly OwnedWord[] {
    return this.#words?.list ?? [];
  }

  /** The added words' registry, once there is one. */
  get added(): AddedWords | undefined {
    return this.#words;
  }

  /** Whether a word of this name is being added. */
  get adding(): ReadonlySet<string> {
    return this.#adding;
  }

  async add(owner: string, words: readonly AddedWord[]): Promise<() => void> {
    const adding = words.map((w) => String(w?.name).toLowerCase());
    for (const n of adding) this.#adding.add(n);
    try {
      const { AddedWords } = await import('./word-registry.js');
      this.#words ??= new AddedWords({
        compile: (source, language) => (typeof source === 'string' ? this.host.compileWord(source, language) : source),
        languages: () => this.languages,
        keyword: (name) => this.#composed.has(name),
        models: () => this.host.models(),
        loaded: () => this.host.loadedModels(),
      });
    } finally {
      for (const n of adding) this.#adding.delete(n);
    }
    const again = words.filter((w) => !('run' in w) && this.#words!.get(String(w?.name))?.owner === owner);
    const remove = this.#words.add(owner, words);
    this.#list();
    if (again.length) this.host.addedAgain(again.map((w) => w.name));
    return () => {
      remove();
      this.#list();
    };
  }

  /** The word added by a name, an alias too. */
  word(name: string): OwnedWord | undefined {
    return this.#words?.get(name.trim());
  }

  /**
   * The words a language's text may use beside its own; `also`: names one may have been misspelled from; `structure`: the
   * one the text is compiled for, whose values a function's are.
   */
  wordsOf(language: QueryLanguage, also: Iterable<string> = [], structure?: Ref): LanguageWords {
    // no word yet: names one may have been misspelled from all the same
    const added = this.#words?.of(language, also) ?? { get: () => undefined, names: [...also] };
    const words = this.#withNames(language, added);
    if (structure === undefined) return words;
    const within =
      <A extends unknown[], R>(fn: (...args: A) => R) =>
      (...args: A) =>
        this.host.for(structure, () => fn(...args));
    return {
      get(name) {
        const w = words.get(name);
        return (
          w && {
            ...(w.isName && { isName: w.isName }),
            ...(w.select && { select: within(w.select) }),
            ...(w.compare && { compare: within(w.compare) }),
          }
        );
      },
      names: words.names,
      get live() {
        return words.live;
      },
    };
  }

  /** VMD's and Jmol's grammars ask for no names: a saved one is a word there, where it is none of the language's. */
  #withNames(language: QueryLanguage, words: LanguageWords): LanguageWords {
    const entry = this.byId.get(language);
    if (!entry || !['vmd', 'jmol'].includes(entry.id)) return words;
    let live = false;
    return {
      get: (name) => {
        const word = words.get(name);
        if (word || !this.host.namedTarget(name)) return word;
        // Jmol reads any short word as a residue's name (its grammar keeps its own words): free where none has it
        if (entry.id === 'jmol' ? this.host.residueName(name) : 'expression' in entry.compile(name)) return undefined;
        return {
          isName: true,
          select: () => {
            live = true;
            return this.host.namedExpression(name) as Expression;
          },
        };
      },
      names: words.names,
      get live() {
        return live || !!words.live;
      },
    };
  }

  /** The keywords again, once the words changed; a text compiled before may name one. */
  #list() {
    this.host.changed();
    this.byName.clear();
    for (const [n, k] of this.#composed) this.byName.set(n, k);
    const words = this.#words?.keywords(this.#composed.get('helix')?.ensure, (e) =>
      JSON.stringify(e).includes(SecondaryStructureSymbol),
    );
    for (const [n, k] of words ?? []) this.byName.set(n, k);
    this.#keywordList = [...new Set(this.byName.values())];
  }
}
