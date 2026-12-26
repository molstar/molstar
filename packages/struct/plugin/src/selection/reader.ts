/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The target reader (plugin › Targets): text read into a `Target` (keywords, addresses, node refs, queries in the
// composed languages, parsed once, a broken query explained with its position, EC-5), the normal form and its key, the
// text back, and resolution per current structure, cached by (key, structure version) (plugin › Targets › Resolution).
// The core's: every composition has it; features add keywords and languages (`StructFeature.targets`).

import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import type { PluginContext } from '@molstar/engine/context';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { StructureSelection } from '@molstar/model/model/structure/query';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { Script } from '@molstar/model/script/script';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { shortPdbId } from '@molstar/core/util/pdb-id';
import type { StructPluginConfig } from '../config.js';
import { codeMessage } from '../reporting/codes.js';
import { codedError } from '../reporting/errors.js';
import { importWords } from '../reporting/import-words.js';
import type { StructIssue } from '../reporting/log.js';
import { plainText } from '../security/text.js';
import type { StructSceneModel } from '../models/scene.js';
import { noStructure, structuresThatCame } from '../models/scene-current.js';
import { namedStructures } from '../models/scene-labels.js';
import { entitiesRowSelect } from '../models/scene-facts.js';
import { inOther, type NumbersRead, numbersRead } from './numbers-read.js';
import type { StructFeature } from '../spec.js';
import { componentTargetOf, drawnTargetOf } from '../features/component/target.js';
import type { Expression } from '@molstar/struct-query-language/language/expression';
import type { LanguageWords } from '@molstar/struct-query-language/transpilers/words';
import type { AddedWord, OwnedWord } from './added-words.js';
import { AnyResidueName, compileParsedAddress, type ParsedAddress, parseAddress, printAddress } from './address.js';
import { BuiltInKeywords, keywordName } from './keywords.js';
import { MolScriptLanguage } from './molscript.js';
import { shortName } from './names.js';
import { type Place, type PlaceComponent, placeAddress, placeTarget, structuresNamed } from './place.js';
import { type NamedStructure, readTargetData, structuresCalled } from './where.js';
import { isOfResidues, ofResidues } from './places.js';
import type { AddedWords } from './word-registry.js';
import { countWords } from './words.js';
import type {
  Address,
  Counts,
  QueryLanguage,
  QueryLanguageEntry,
  Ref,
  ResolvedTarget,
  ScriptExpression,
  Target,
  TargetInput,
  TargetKeyword,
  TargetReader,
} from './types.js';

declare module '../spec.js' {
  interface StructFeature {
    /** Keywords and query languages it adds to the target reader (plugin › Targets). */
    readonly targets?: {
      readonly keywords?: readonly TargetKeyword[];
      readonly languages?: readonly QueryLanguageEntry[];
    };
    /** Words it adds to the languages and the commands (plugin › Targets › Added words). */
    readonly words?: readonly AddedWord[];
  }
}

declare module '../commands/types.js' {
  interface StructCommandContext {
    /** The target reader (`plugin.targets`), with the plugin's own resolution of atoms. */
    readonly targets: StructTargetReader;
  }
}

/** What resolution reads beside the scene: the live selection and focus, by structure (their models'). */
export interface LiveSources {
  selectionLoci?(ref: Ref): StructureElement.Loci | undefined;
  focusTarget?(): Target | undefined;
  selectionTarget?(): Target;
  /** Why the live selection has no atoms in words, when it holds parts of other kinds ("Select atoms first: …"). */
  selectionNoAtoms?(): string | undefined;
  /** The selection saved by a name, in any case unless `exact`. */
  named?(name: string, exact?: boolean): Target | undefined;
}

/** A target resolved to the engine's atoms, per structure (internal: the features' form). */
export interface LociResolution {
  readonly target: Target;
  readonly key: string;
  readonly rule: ResolvedTarget['rule'];
  /** Each structure in scope with its atoms (empty ones too). */
  readonly loci: ReadonlyMap<Ref, StructureElement.Loci>;
}

/** Text that is meant as MolScript, right or not: its symbols have dots (`(sel.atom.…`, `(structure-query.…`). */
const MolScriptHead = /^\(\s*(?!polymer\.)[a-z][\w-]*\.[\w-]+/;

/** The languages the feature `QueryLanguages` brings, by name: known here without it, to say that it is missing. */
const LanguageTitles: Readonly<Record<string, string>> = {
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

/** What opens a file's models each as a structure of its own (`structure.apply-hierarchy`), as the viewer says it. */
const ModelsApart = "the structure's Hierarchy preset, All Models (the Scene panel, its Source),";

const Empty: Counts = { atoms: 0, residues: 0, chains: 0 };

/** Atoms, residues and chains (a chain per unit: symmetry mates count apart); computed when read, never per toggle. */
export function countsOf(loci: StructureElement.Loci): Counts {
  if (StructureElement.Loci.isEmpty(loci)) return Empty;
  let atoms = 0;
  let residues = 0;
  let chains = 0;
  for (const { unit, indices } of loci.elements) {
    const n = OrderedSet.size(indices);
    atoms += n;
    if (!Unit.isAtomic(unit)) {
      residues += n;
      chains += 1;
      continue;
    }
    let lastResidue = -1;
    let lastChain = -1;
    for (let i = 0; i < n; i++) {
      const e = unit.elements[OrderedSet.getAt(indices, i)];
      const r = unit.residueIndex[e];
      const c = unit.chainIndex[e];
      if (r !== lastResidue) residues++;
      if (c !== lastChain) chains++;
      lastResidue = r;
      lastChain = c;
    }
  }
  return { atoms, residues, chains };
}

export function addCounts(a: Counts, b: Counts): Counts {
  return { atoms: a.atoms + b.atoms, residues: a.residues + b.residues, chains: a.chains + b.chains };
}

/** A stable JSON key (typed arrays as arrays). */
export function stableKey(value: unknown): string {
  return JSON.stringify(value, (_, v) => (ArrayBuffer.isView(v) ? Array.from(v as unknown as ArrayLike<number>) : v));
}

const structureIds = new WeakMap<Structure, number>();
let nextStructureId = 0;
/** A structure version's id: its object (a switch makes a new one). */
function versionOf(s: Structure) {
  let id = structureIds.get(s);
  if (id === undefined) structureIds.set(s, (id = nextStructureId++));
  return id;
}

/** A structure's hash as a bundle's `structureHash` names it. */
export function structureHash(s: Structure): string {
  return String(s.hashCode);
}

export interface TargetReaderOptions {
  readonly config: StructPluginConfig;
  readonly parts: readonly StructFeature[];
  readonly engine: PluginContext;
  /** The scene model, once a feature made it. */
  readonly scene: () => StructSceneModel | undefined;
  /** The plugin's log and issues; none: nothing is said. */
  readonly report?: (issue: StructIssue) => void;
}

/** MolQL's name of what `helix`, `ss H` and `structure H` read. */
const SecondaryStructureSymbol = (MS.ammp('secondaryStructureFlags') as { head: { name: string } }).head.name;

/** An address list no longer than this is written (`addressOf`): past it nobody reads it. */
const PrintedRanges = 16;

export class StructTargetReader implements TargetReader {
  #keywordList: readonly TargetKeyword[] = [];
  readonly languages: readonly QueryLanguageEntry[];
  readonly #keywords = new Map<string, TargetKeyword>();
  /** The composed keywords, without the added words. */
  readonly #composed: ReadonlyMap<string, TargetKeyword>;
  /** The added words, once there is one (its chunk); reading a text never waits for it. */
  #words: AddedWords | undefined;
  /** The names being added while that chunk loads. */
  readonly #adding = new Set<string>();
  readonly #languages = new Map<string, QueryLanguageEntry>();
  /** Resolved atoms by structure and key: they go with the structure (Undo makes another), which nothing here holds. */
  readonly #cache = new WeakMap<Structure, Map<string, StructureElement.Loci>>();
  /** What is in it by `<key>@<structure version>`, least recently used first. */
  readonly #cachedKeys = new Map<string, { readonly of: WeakRef<Structure>; readonly key: string }>();
  /** Compiled queries by language and text. */
  readonly #compiled = new Map<string, ScriptExpression>();
  readonly #options: TargetReaderOptions;
  /** The structure a text is being compiled for: whose number, selection and functions' values it reads. */
  /** What is read meanwhile, for each that listens (`hear`). */
  readonly #heard = new Set<Set<unknown>>();
  #ref: Ref | undefined;
  #live: LiveSources = {};

  /** The selection and focus models join resolution (their features' `models`); returns the disconnect. */
  connect(sources: LiveSources): () => void {
    this.#live = { ...this.#live, ...sources };
    return () => {
      const live: Record<string, unknown> = { ...this.#live };
      for (const k of Object.keys(sources)) delete live[k];
      this.#live = live as LiveSources;
    };
  }

  constructor(options: TargetReaderOptions) {
    this.#options = options;
    const keywords = [...BuiltInKeywords];
    const languages: QueryLanguageEntry[] = [MolScriptLanguage];
    for (const part of options.parts) {
      keywords.push(...(part.targets?.keywords ?? []));
      languages.push(...(part.targets?.languages ?? []));
    }
    for (const k of keywords) this.#keywords.set(k.name.toLowerCase(), k);
    for (const l of languages) this.#languages.set(l.id, l);
    this.languages = [...this.#languages.values()];
    this.#composed = new Map(this.#keywords);
    this.#keywordList = [...new Set(this.#keywords.values())];
  }

  /** The keywords composed, and the words added that select. */
  get keywords(): readonly TargetKeyword[] {
    return this.#keywordList;
  }

  get words(): readonly OwnedWord[] {
    return this.#words?.list ?? [];
  }

  async addWords(owner: string, words: readonly AddedWord[]): Promise<() => void> {
    const adding = words.map((w) => String(w?.name).toLowerCase());
    for (const n of adding) this.#adding.add(n);
    try {
      const { AddedWords } = await import('./word-registry.js');
      this.#words ??= new AddedWords({
        compile: (source, language) =>
          typeof source === 'string' ? this.#compileText(source, language, false).expression : source,
        languages: () => this.languages,
        keyword: (name) => this.#composed.has(name),
        // for no structure (a word checked as it is added): the first one's
        models: () => this.#modelsOf(this.#ref ?? this.#open()[0]),
        loaded: () => this.#open().flatMap((ref) => this.#modelsOf(ref)),
      });
    } finally {
      for (const n of adding) this.#adding.delete(n);
    }
    const again = words.filter((w) => !('run' in w) && this.#words!.get(String(w?.name))?.owner === owner);
    const remove = this.#words.add(owner, words);
    this.#list();
    if (again.length) this.#sayOlder(again.map((w) => w.name));
    return () => {
      remove();
      this.#list();
    };
  }

  /** Words added again: what was drawn with them keeps the atoms it had, which nothing on the page says. */
  #sayOlder(names: readonly string[]) {
    const scene = this.#options.scene();
    let older = 0;
    for (const ref of this.#open())
      for (const c of scene!.children(ref, 'components').value) {
        const made = componentTargetOf(this.#options.engine, c.id)?.select;
        const drawn = made && drawnTargetOf(this.#options.engine, c.id, (a) => this.compile(a, ref))!.select;
        if (drawn && 'expression' in drawn && !('expression' in made)) older++;
      }
    if (!older) return;
    const what = older === 1 ? 'A component' : `${older} components`;
    this.#options.report?.({
      code: 'struct.component.older-word',
      severity: 'info',
      message: `${what} drawn before ${names.map((n) => `'${n}'`).join(', ')} changed ${older === 1 ? 'keeps its' : 'keep their'} atoms: draw again to follow the word`,
      source: 'targets',
    });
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
        this.#for(structure, () => fn(...args));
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
    const entry = this.#languages.get(language);
    if (!entry || !['vmd', 'jmol'].includes(entry.id)) return words;
    let live = false;
    return {
      get: (name) => {
        const word = words.get(name);
        if (word || !this.#namedTarget(name)) return word;
        // Jmol reads any short word as a residue's name (its grammar keeps its own words): free where none has it
        if (entry.id === 'jmol' ? this.#residueName(name) : 'expression' in entry.compile(name)) return undefined;
        return {
          isName: true,
          select: () => {
            live = true;
            return this.#namedExpression(name) as Expression;
          },
        };
      },
      names: words.names,
      get live() {
        return live || !!words.live;
      },
    };
  }

  /** The selection saved by a name: as it was written, else in any case, where a keyword is not called so. */
  #namedTarget(name: string): Target | undefined {
    const { named } = this.#live;
    return named?.(name, true) ?? (keywordName(name, (n) => this.#keywords.has(n)) ? undefined : named?.(name));
  }

  /** `fn`, what it compiles being for `structure`. */
  #for<T>(structure: Ref, fn: () => T): T {
    const outer = this.#ref;
    this.#ref = structure;
    try {
      return fn();
    } finally {
      this.#ref = outer;
    }
  }

  /** The keywords again, once the words changed; a text compiled before may name one. */
  #list() {
    this.#compiled.clear();
    this.#keywords.clear();
    for (const [n, k] of this.#composed) this.#keywords.set(n, k);
    const words = this.#words?.keywords(this.#composed.get('helix')?.ensure, (e) =>
      JSON.stringify(e).includes(SecondaryStructureSymbol),
    );
    for (const [n, k] of words ?? []) this.#keywords.set(n, k);
    this.#keywordList = [...new Set(this.#keywords.values())];
  }

  /** The structures loaded, in the scene's order. */
  #open(): readonly Ref[] {
    const scene = this.#options.scene();
    return scene ? structuresThatCame(scene) : [];
  }

  #modelsOf(ref: Ref | undefined) {
    return (ref !== undefined && this.#options.scene()?.structureData(ref)?.models) || [];
  }

  get #config() {
    return this.#options.config.targets;
  }

  /** The language of query text that names none: the configured one where composed, else MolScript. */
  get defaultLanguage(): QueryLanguage {
    const id = this.#config.defaultLanguage;
    return this.#languages.has(id) ? id : 'molscript';
  }

  /** Which numbers a resolved address was read in, where its chains have two (plugin › Targets › Resolution). */
  numbersRead(r: LociResolution): NumbersRead | undefined {
    const { select } = r.target;
    const { numbering } = this.#config;
    const loci = [...r.loci.values()];
    const said = numbersRead(
      select,
      numbering,
      loci.map((l) => l.structure),
    );
    if (said || !loci.every((l) => StructureElement.Loci.isEmpty(l))) return said;
    // nothing there: a letter that is a chain in the other numbering only
    const o = inOther(select, numbering);
    const count = o && this.resolve({ ...r.target, select: { address: o.other } }).count.atoms;
    return count ? { ...o, numbers: false, chains: [], selects: `${count} atom${count === 1 ? '' : 's'}` } : undefined;
  }

  /** The inputs read as targets until `end` (a run's: plugin › Commands › Runner, What a target leaves out). */
  hear(): { has(input: unknown): boolean; end(): void } {
    const heard = new Set<unknown>();
    this.#heard.add(heard);
    return {
      has: (input) => heard.has(typeof input === 'string' ? input.trim() : input),
      end: () => void this.#heard.delete(heard),
    };
  }

  /** The parts of an address list that select nothing in any of its structures, as text that reads alone. */
  emptyParts(r: LociResolution): readonly string[] {
    const { select } = r.target;
    if (!('address' in select)) return [];
    const parsed = parseAddress(select.address, select.numbering ?? this.#config.numbering, AnyResidueName);
    if (!parsed || parsed.items.length < 2) return [];
    const { numbering } = parsed;
    const structures = [...r.loci.keys()];
    const empty = parsed.texts.filter((address) =>
      [...this.resolveLoci({ structures, select: { address, numbering } }).loci.values()].every((l) =>
        StructureElement.Loci.isEmpty(l),
      ),
    );
    return [
      ...new Set(numbering === 'label' && this.#config.numbering !== 'label' ? empty.map((t) => `label:${t}`) : empty),
    ];
  }

  // --- reading -------------------------------------------------------------------------------------------------------

  read(text: string, options?: { language?: QueryLanguage }): Target {
    const t = text.trim();
    for (const h of this.#heard) h.add(t);
    if (!t) throw codedError('struct.target.unreadable', 'Nothing to read: give a target');
    if (options?.language) return this.#query(t, options.language);
    // `@<structure>: <target>`: the target in that structure only (a completion row per structure, EC-5)
    const within = /^@([^\s:]+):\s+(\S.*)$/s.exec(t);
    if (within) return { ...this.read(within[2]!), structures: this.#refsOf(within[1]!) };
    // `<language>: <query>`: a query in a composed language (the menu's language control)
    const qualified = /^([a-z][a-z-]*):\s+(\S.*)$/is.exec(t);
    const language = qualified && this.#languageId(qualified[1]!);
    if (language) return this.#query(qualified![2]!, language);
    // a language that is known and not composed: said by its own name, not the default one's
    const absent = qualified?.[1]!.toLowerCase();
    if (absent && Object.hasOwn(LanguageTitles, absent))
      throw this.#notComposed(qualified![2]!, absent as QueryLanguage);
    // `<structure>: <target>`, as the scene names it: `1CBS: A:45`, `#1: ligand` (plugin › Targets › Names of structures)
    const [, called, rest] = /^([^:]{1,80}):\s+(\S.*)$/s.exec(t) ?? [];
    const structures = called ? structuresCalled(called, this.#structures()) : [];
    if (structures.length) return { ...this.read(rest!), structures };
    // (an entry's id begins no query of any language: one not loaded is said so)
    if (called && /^(?:\d[a-z\d]{3}|pdb_[a-z\d]{8})$/i.test(called)) structuresNamed(called, this.#structures());
    // `#1` alone: all of it (in ChimeraX's own language that language's)
    if (/^#\d+(\.\d+)*$/.test(called ?? t) && this.#config.defaultLanguage !== 'chimerax') {
      return { structures: structuresNamed(called ?? t, this.#structures()), select: { all: true } };
    }
    const lower = t.toLowerCase();
    if (lower === 'selection') return { select: { selection: true } };
    if (lower === 'focus') return { select: { live: 'focus' } };
    if (lower === 'all' || lower === 'everything') return { select: { all: true } };
    if (t.startsWith('@')) return { select: { node: t.slice(1) } };
    const keyword = keywordName(t, (n) => this.#keywords.has(n));
    // a word with a value reads as the query it is, never as a chain of its name
    const valued = !keyword && !!this.#words?.get(t) && this.defaultLanguage !== 'molscript';
    const address = !keyword && !valued && parseAddress(t, this.#config.numbering);
    const plain: Target | undefined = keyword
      ? { select: { keyword } }
      : address
        ? { select: { address: t } }
        : undefined;
    const named = plain ? this.#live.named?.(t, true) : this.#namedTarget(t);
    // a name that also reads as a keyword or an address is never silently shadowed: both readings are offered
    if (named && plain) {
      throw codedError(
        'struct.target.ambiguous',
        `'${t}' is a named selection and a ${keyword ? 'keyword' : 'address'}`,
        undefined,
        undefined,
        { readings: [named, plain] },
      );
    }
    if (named) return named;
    // a node's ref, as `scene.describe` and a load's answer have it
    if (!keyword && this.#isNode(t)) return { select: { node: t } };
    if (address) this.#addressExpression(t, address);
    if (plain) return plain;
    // a parenthesis starts MolScript and a group of any other language: MolScript where it reads as such (its symbols)
    const configured = this.#config.defaultLanguage;
    if (t.startsWith('(') && configured !== 'molscript') {
      if (MolScriptHead.test(t) || 'expression' in MolScriptLanguage.compile(t)) return this.#query(t, 'molscript');
    }
    try {
      if (!this.#languages.has(configured)) throw this.#notComposed(t, configured);
      return this.#query(t, configured);
    } catch (e) {
      // nothing else reads it: a residue's bare name, alone or in an address list, where a structure has one
      const names = parseAddress(t, this.#config.numbering, (name) => this.#residueName(name));
      if (names)
        return {
          select: { address: names.texts.join(', '), ...(/^label\s*:/i.test(t) ? { numbering: 'label' } : {}) },
        };
      throw e;
    }
  }

  /** Whether a text is a structure's or a component's ref (one as short as a chain's name is that name). */
  #isNode(text: string): boolean {
    const kind = text.length > 4 ? this.#options.scene()?.get(text)?.kind : undefined;
    return kind === 'structure' || kind === 'component';
  }

  /** What a structure's name calls; one that is not there as it is (it may be gone: what resolves it says so). */
  #refsOf(name: string): readonly Ref[] {
    const refs = structuresCalled(name, this.#structures());
    return refs.length ? refs : [name];
  }

  /** A residue's name as a loaded structure writes it, in any case typed. */
  #residueName(name: string): string | undefined {
    const upper = name.toUpperCase();
    const has = (n: string) =>
      this.#open().some((ref) => this.#modelsOf(ref).some((m) => m.properties.chemicalComponentMap.has(n)));
    return has(upper) ? upper : has(name) ? name : undefined;
  }

  /**
   * Text of a language (the configured one, or its prefix's) where no feature brings it: said so, never read as
   * MolScript, whose error is about another language than the one written (`data.error`). What composes it is the page's
   * to know: the detail.
   */
  #notComposed(text: string, language: QueryLanguage) {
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
      allowed: [...this.#languages.keys()],
    });
  }

  #addressExpression(text: string, parsed: ParsedAddress): ScriptExpression {
    try {
      return compileParsedAddress(parsed);
    } catch (e) {
      throw codedError('struct.target.unreadable', `'${text}': ${(e as Error).message}`, undefined, e);
    }
  }

  /** A composed language's id for a name as typed (`PyMOL`, `mol-script`), if one is. */
  #languageId(name: string): QueryLanguage | undefined {
    const id = name.toLowerCase() === 'mol-script' ? 'molscript' : name.toLowerCase();
    return this.#languages.has(id) ? (id as QueryLanguage) : undefined;
  }

  /** A target param's value: text read, a `Target` as given. */
  readInput(input: TargetInput): Target {
    if (typeof input === 'string') return this.read(input);
    for (const h of this.#heard) h.add(input);
    return readTargetData(input, {
      text: (text) => this.read(text),
      place: placeAddress,
      named: (structure) => structuresNamed(structure, this.#structures()),
      refs: (structure) => (this.#options.scene()?.get(structure) ? [structure] : this.#refsOf(structure)),
      current: () => this.#options.scene()?.resolveStructures(undefined).refs ?? [],
    });
  }

  #query(text: string, language: QueryLanguage): Target {
    const id = language === 'mol-script' ? 'molscript' : language;
    const select = { query: text, language: id };
    // a text that names structures by their numbers is of those, whichever are current
    const open = this.#languages.get(id)?.perStructure?.(text) === 'numbers' ? this.#open() : [];
    if (!open.length) {
      this.compileQuery(text, id, this.#open()[0]);
      return { select };
    }
    const named = open.filter((ref) => !isNone(this.compileQuery(text, id, ref)));
    return { structures: named.length ? named : open, select };
  }

  /**
   * Query text compiled (never run): an unknown language or a broken query is `invalid`, with its offset. `structure`:
   * for the text that is another in each (`#perStructure`); without it, the only one there is. `names`: a caller's own
   * (a script's), before the scene's.
   */
  compileQuery(
    text: string,
    language: QueryLanguage,
    structure?: Ref,
    names?: (name: string) => ScriptExpression | undefined,
  ): ScriptExpression {
    const id = language === 'mol-script' ? 'molscript' : language;
    const entry = this.#languages.get(id);
    if (!entry) {
      throw codedError(
        'struct.target.unknown-language',
        `No query language '${language}' is composed`,
        undefined,
        undefined,
        {
          language,
          allowed: [...this.#languages.keys()],
        },
      );
    }
    // memoized by (language, text), unless the text named a named selection (those change)
    // or reads a function's values (`AddedWords`), which follow what is loaded
    const memo = `${id}\u0000${text}`;
    const hit = this.#compiled.get(memo);
    if (hit) return hit;
    const of = structure ?? this.#only({ query: text, language: id });
    const compile = () => this.#compileText(text, id, names ?? true);
    const { expression, kept } = of === undefined ? compile() : this.#for(of, compile);
    if (kept) this.#keep(memo, expression);
    return expression;
  }

  #keep(memo: string, expression: ScriptExpression) {
    this.#compiled.set(memo, expression);
    if (this.#compiled.size > this.#config.cache.size) this.#compiled.delete(this.#compiled.keys().next().value!);
  }

  /**
   * Whether an address is other atoms in each structure for what its text reads: the structures' numbers and the
   * selection (ChimeraX's `#1`, `sel`), an added function's values, a named selection of some of them. It is compiled for each, where it is resolved
   * (`#lociIn`) or stored (`snapshot`).
   */
  #perStructure(a: Address): boolean {
    if ('per' in a) return true;
    if ('keyword' in a) return !!this.#keywords.get(a.keyword.toLowerCase())?.perStructure;
    if (!('query' in a)) return false;
    const language = a.language ?? this.defaultLanguage;
    if (this.#languages.get(language)?.perStructure?.(a.query)) return true;
    if (this.#compiled.has(`${language}\u0000${a.query}`)) return false;
    try {
      const compile = () => this.#compileText(a.query, language, true);
      const first = this.#ref ?? this.#open()[0];
      const { expression, kept, live } = first === undefined ? compile() : this.#for(first, compile);
      if (kept) this.#keep(`${language}\u0000${a.query}`, expression);
      return live;
    } catch {
      return false;
    }
  }

  /** The structure an address that is another in each is compiled for when none is said: the only one there is. */
  #only(a: Address): Ref | undefined {
    if (this.#ref !== undefined) return this.#ref;
    const open = this.#open();
    if (open.length > 1 && this.#perStructure(a))
      throw codedError(
        'struct.target.ambiguous',
        'It is other atoms in each structure: name one',
        undefined,
        undefined,
        {
          structures: open,
          allowed: open,
        },
      );
    return open[0];
  }

  /** Whether any of an address is other atoms in each structure for what it reads there. */
  isPerStructure(a: Address): boolean {
    if (this.#perStructure(a)) return true;
    if ('combine' in a) return a.of.some((p) => this.isPerStructure(p));
    if ('around' in a) return this.isPerStructure(a.around);
    return false;
  }

  /** What a text for one structure is told of what is open (ChimeraX's `#1`, `sel`). */
  #sceneFor(ref: Ref) {
    const scene = this.#options.scene()!;
    const open = new Map<
      number,
      { number: number; name: string; submodels: Set<number>; of: number; areStructures: boolean }
    >();
    for (const r of this.#open()) {
      const { number = 0, sub, models = [], of = 1 } = scene.modelsOf(r) ?? {};
      const m = open.get(number);
      if (m) for (const i of models) m.submodels.add(i);
      else
        open.set(number, {
          number,
          name: scene.get(r)?.label ?? r,
          submodels: new Set(models),
          of,
          areStructures: sub !== undefined,
        });
    }
    const own = scene.modelsOf(ref);
    return {
      models: { list: [...open.values()], current: own?.number ?? 0, submodel: own?.sub, apart: ModelsApart },
      selection: () => {
        const loci = this.#live.selectionLoci?.(ref);
        return (
          loci && !StructureElement.Loci.isEmpty(loci)
            ? StructureElement.Loci.toExpression(loci)
            : MS.struct.generator.empty()
        ) as ScriptExpression;
      },
    };
  }

  /**
   * `names`: whether the text may name a selection or an entry (an added word's own may not), or a caller's before
   * them.
   */
  #compileText(
    text: string,
    language: QueryLanguage,
    names: boolean | ((name: string) => ScriptExpression | undefined),
  ): { readonly expression: ScriptExpression; readonly kept: boolean; readonly live: boolean } {
    const entry = this.#languages.get(language);
    if (!entry) throw this.#notComposed(text, language);
    let named = false;
    let limited = false;
    const words = this.wordsOf(
      language,
      this.#keywordList.map((k) => k.name),
    );
    const read = () =>
      entry.compile(text, {
        resolveName: (name) => {
          named = true;
          if (!names) return this.keywordExpression(name);
          const given = names === true ? undefined : names(name);
          if (given) return given;
          limited ||= Array.isArray(this.#namedTarget(name)?.structures);
          return this.#namedExpression(name);
        },
        words,
        ...(names && this.#ref !== undefined && entry.perStructure ? this.#sceneFor(this.#ref) : {}),
      });
    const { value: r, live: reads } = this.#words?.tracked(read) ?? { value: read(), live: false };
    const live = reads || limited || !!words.live;
    if ('expression' in r)
      return { expression: r.expression, kept: !named && !live && !entry.perStructure?.(text), live };
    const at = r.offset === undefined ? '' : ` at ${r.offset + 1}`;
    const command = r.unknown && this.#words?.get(r.unknown.word)?.word;
    if (command && 'run' in command)
      throw codedError(
        'struct.target.invalid-query',
        `${entry.title} query${at}: '${command.name}' is a command, not a selection`,
        undefined,
        undefined,
        { language, text },
      );
    // a word nothing has: how to add it is the page's to know, never the reader's (plugin › Errors)
    const adding = r.unknown && this.#adding.has(r.unknown.word.toLowerCase());
    const add = adding ? 'It is being added: await plugin.targets.addWords(…) first' : r.unknown && howToAdd(r.unknown);
    // the whole text one short name: a residue's, which no structure here has (`#residueName`)
    const residue =
      r.unknown?.word.toLowerCase() === text.toLowerCase() && /^(?:[A-Z0-9]{2,5}|[a-z0-9]{2,3})$/.test(text);
    const byName = residue && ResidueQueries[language]?.(text.toUpperCase());
    const within = [...this.#languages.keys()].find((id) => new RegExp(`\\W${id}\\s*:(?!:)`, 'i').test(text));
    if (within)
      throw codedError(
        'struct.target.invalid-query',
        `${entry.title} query${at}: '${within}:' starts a whole text, it is not a part of one`,
        undefined,
        undefined,
        { language, text },
      );
    if (language !== 'chimerax' && this.readsAsChimeraX(text)) {
      const said = `This is ChimeraX's: write chimerax: ${text}`;
      throw codedError(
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
    throw codedError(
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

  /** Whether any text of an address names structures by their numbers in the scene (ChimeraX's `#1`). */
  readsNumbers(a: Address): boolean {
    if ('query' in a)
      return this.#languages.get(a.language ?? this.defaultLanguage)?.perStructure?.(a.query) === 'numbers';
    if ('combine' in a) return a.of.some((p) => this.readsNumbers(p));
    return 'around' in a && this.readsNumbers(a.around);
  }

  /** Whether ChimeraX reads a text written with its symbols and finds atoms: said where another language does not. */
  readsAsChimeraX(text: string): boolean {
    if (!this.#languages.has('chimerax') || !/[#/:@]/.test(text)) return false;
    try {
      const { loci } = this.resolveLoci({ structures: this.#open(), select: { query: text, language: 'chimerax' } });
      return [...loci.values()].some((l) => !StructureElement.Loci.isEmpty(l));
    } catch {
      return false;
    }
  }

  /** A node nothing has; `@CA` may be ChimeraX's atoms. */
  #noNode(ref: string): Error {
    const atoms = this.readsAsChimeraX(`@${ref}`);
    return codedError(
      'struct.scene.not-found',
      `No structure or component '${ref}'${atoms ? `. For atoms of that name write chimerax: @${ref}` : ''}`,
    );
  }

  /**
   * A name in a query's text: a named selection, an entry of the scene (`1cbs`), else a keyword (`protein`, `water`:
   * the words of a target alone, inside a query too). Not a keyword that reads the selection, or one a command attaches
   * a property for first (`helix`): a query's text is compiled before either is known.
   */
  #namedExpression(name: string): ScriptExpression | undefined {
    const t = this.#namedTarget(name);
    if (t) {
      // its atoms, in the structures it was saved in
      if (Array.isArray(t.structures)) {
        const open = this.#open();
        if (!t.structures.some((ref) => open.includes(ref)))
          throw codedError('struct.target.no-structure', `The structure '${name}' is in is no longer there`);
        if (this.#ref !== undefined && !t.structures.includes(this.#ref))
          return MS.struct.generator.empty() as ScriptExpression;
      }
      // (read for its mistakes alone)
      if (this.#ref === undefined && this.isPerStructure(t.select))
        return MS.struct.generator.empty() as ScriptExpression;
      return this.compile(t.select);
    }
    const lower = shortPdbId(name).toLowerCase();
    const scene = this.#options.scene();
    for (const node of scene?.roots.value ?? []) {
      const id = node.kind === 'structure' ? scene!.structureData(node.id)?.models[0]?.entryId : undefined;
      if (!id || shortPdbId(id).toLowerCase() !== lower) continue;
      return MS.struct.generator.atomGroups({
        'entity-test': MS.core.rel.eq([MS.acp('modelEntryId'), id]),
      }) as ScriptExpression;
    }
    return this.keywordExpression(name);
  }

  /** A keyword's expression, where a text may use it: none that reads the selection or needs a property attached. */
  keywordExpression(name: string): ScriptExpression | undefined {
    const k = this.#keywords.get(keywordName(name, (n) => this.#keywords.has(n)) ?? '');
    return k && !k.ofSelection && !k.ensure ? k.expression : undefined;
  }

  // --- normal form ---------------------------------------------------------------------------------------------------

  /**
   * An address as a MolScript expression (what a component's engine cell holds). Live forms (`selection`, `live`) are
   * replaced by `snapshot` first; a node by its component's target.
   */
  compile(address: Address, structure?: Ref): ScriptExpression {
    if (structure !== undefined && structure !== this.#ref) return this.#for(structure, () => this.compile(address));
    if ('all' in address) return MS.struct.generator.all() as ScriptExpression;
    if ('keyword' in address) {
      const k = this.#keywords.get(address.keyword.toLowerCase());
      if (!k) throw codedError('struct.target.unknown-keyword', `No keyword '${address.keyword}'`);
      if (k.ofSelection)
        throw codedError('struct.target.unreadable', 'A live target is read at run time, not compiled');
      const of = k.perStructure ? this.#only(address) : undefined;
      return of === undefined ? k.expression : this.#for(of, () => k.expression);
    }
    if ('address' in address) {
      const parsed = parseAddress(address.address, address.numbering ?? this.#config.numbering, AnyResidueName);
      if (!parsed) throw codedError('struct.target.unreadable', `'${address.address}' is not an address`);
      return this.#addressExpression(address.address, parsed);
    }
    if ('query' in address) return this.compileQuery(address.query, address.language ?? this.defaultLanguage);
    if ('expression' in address) return address.expression;
    if ('bundle' in address) return StructureElement.Bundle.toExpression(address.bundle) as ScriptExpression;
    if ('node' in address) {
      const t = this.#nodeTarget(address.node);
      return t === 'structure' ? this.compile({ all: true }) : this.compile(t.select);
    }
    if ('per' in address) {
      const of = this.#only(address);
      const own = of === undefined ? undefined : address.per[of];
      return own ? this.compile(own) : (MS.struct.generator.empty() as ScriptExpression);
    }
    if ('combine' in address) {
      const parts = address.of.map((a) => this.compile(a));
      if (address.combine === 'union') return MS.struct.combinator.merge(parts as never) as ScriptExpression;
      if (parts.length === 0) return MS.struct.generator.empty() as ScriptExpression;
      const by = address.combine === 'intersect' ? MS.struct.modifier.intersectBy : MS.struct.modifier.exceptBy;
      return parts.slice(1).reduce((e, p) => by({ 0: e as never, by: p as never }) as ScriptExpression, parts[0]);
    }
    if ('around' in address) {
      return MS.struct.modifier.includeSurroundings({
        0: this.compile(address.around) as never,
        radius: address.radius,
        'as-whole-residues': address.wholeResidues ?? true,
      }) as ScriptExpression;
    }
    throw codedError('struct.target.unreadable', 'A live target is read at run time, not compiled');
  }

  /**
   * The target with its live parts read now (EC-279): the selection's `asTarget()`, the focus's target, a node's own
   * target (a structure's all, a component's). What a saved
   * place (a component, a named selection) stores; never a live reference.
   */
  snapshot(target: Target): Target {
    for (const h of this.#heard) h.add(target);
    const live = this.#live;
    // the structures the live parts were read in: a node's, the selection's own; undefined once one is unbounded
    let within: Ref[] | undefined = [];
    const keep = (refs: readonly Ref[] | 'current' | undefined) => {
      if (!within) return;
      if (!Array.isArray(refs)) within = undefined;
      else for (const r of refs) if (!within.includes(r)) within.push(r);
    };
    const named = Array.isArray(target.structures) ? (target.structures as readonly Ref[]) : undefined;
    /** What is another in each structure, read in each. */
    const each = (refs: readonly Ref[], of: (ref: Ref) => Address): Address => {
      keep(refs);
      if (refs.length === 1) return of(refs[0]);
      return refs.length
        ? { per: Object.fromEntries(refs.map((ref) => [ref, of(ref)])) }
        : { combine: 'union', of: [] };
    };
    const fix = (a: Address): Address => {
      if ('selection' in a || ('live' in a && a.live === 'selection')) {
        const t = live.selectionTarget?.();
        if (!t || isNothing(t.select))
          throw codedError('struct.selection.empty', live.selectionNoAtoms?.() ?? 'Select something first');
        if ('per' in t.select) return fix(t.select);
        keep(t.structures);
        return t.select;
      }
      if ('live' in a) {
        const t = live.focusTarget?.();
        if (!t) throw codedError('struct.focus.none', 'Nothing is focused');
        if ('per' in t.select) return fix(t.select);
        keep(t.structures);
        return t.select;
      }
      // a node: its own target now (a structure's all, a component's selection), never its ref, which a rebuild
      // replaces (the stale "No structure or component")
      if ('node' in a) {
        const t = this.#nodeTarget(a.node);
        const structure = this.#options.scene()?.structureOf(a.node);
        keep(structure ? [structure] : undefined);
        return t === 'structure' ? { all: true } : t.select;
      }
      // a keyword of the selection (v5's `referencesCurrent`): its expression over one structure's selection read now,
      // so a structure's query never holds another's atoms
      const k = this.#liveKeyword(a);
      if (k)
        return each(named ?? this.#selectionStructures(), (ref) => {
          const loci = live.selectionLoci?.(ref);
          const current =
            loci && !StructureElement.Loci.isEmpty(loci)
              ? (StructureElement.Loci.toExpression(loci) as ScriptExpression)
              : (MS.struct.generator.empty() as ScriptExpression);
          return { expression: withCurrent(k.expression, current) };
        });
      if ('per' in a) {
        const of = named ? named.filter((ref) => Object.hasOwn(a.per, ref)) : Object.keys(a.per);
        return of.length === Object.keys(a.per).length && of.length > 1 ? (keep(of), a) : each(of, (ref) => a.per[ref]);
      }
      // a text that is other atoms in each structure: what it is in this one
      if (this.#perStructure(a)) {
        // (nothing selected anywhere is said, not stored)
        if ('query' in a && this.#languages.get(a.language)?.perStructure?.(a.query) === 'selection')
          this.#selectionStructures();
        const refs = this.#scopes(target);
        if (!refs.length) throw noStructure();
        return each(refs, (ref) => ({ expression: this.compile(a, ref) }));
      }
      if ('combine' in a) return { combine: a.combine, of: a.of.map(fix) };
      if ('around' in a) return { ...a, around: fix(a.around) };
      return a;
    };
    const select = fix(target.select);
    if (select === target.select) return target;
    // the target's own structures, else those its live parts were read in (a node's, inside a `combine` too), so a
    // node's selection never reaches the other structures
    const structures = target.structures ?? (within && within.length ? within : undefined);
    // what it was typed as, which its expression no longer says
    const label =
      target.label ?? (this.#perStructure(target.select) ? this.print({ select: target.select }) : undefined);
    return { ...(structures ? { structures } : {}), select, ...(label ? { label } : {}) };
  }

  /**
   * The target as a query (plugin › Themes › Layers: a layer holds a query, never atoms): its live parts read now
   * (`snapshot`); exact atoms (a bundle: a pick's, `scene.pick`) written per structure as their element-level
   * expression (the engine's loci → expression), as the live selection's parts are. `per`: each structure's own query,
   * so one structure's atoms never select another's.
   */
  asQuery(target: Target): { target: Target; structures?: readonly Ref[]; per?: ReadonlyMap<Ref, Target> } {
    const held = this.snapshot(target);
    const each = this.snapshotPer(held);
    const atoms = holdsAtoms(held.select);
    if (!each && !atoms) return { target: held };
    const per = new Map<Ref, Target>();
    for (const [ref, part] of atoms ? [] : each!)
      per.set(ref, { select: { expression: this.compile(part.select, ref) } });
    if (atoms)
      for (const [ref, loci] of this.resolveLoci(held).loci) {
        if (StructureElement.Loci.isEmpty(loci)) continue;
        per.set(ref, { select: { expression: StructureElement.Loci.toExpression(loci) as ScriptExpression } });
      }
    if (per.size === 0) throw codedError('struct.target.not-found', 'The target selects nothing');
    const structures = [...per.keys()];
    return { target: per.get(structures[0])!, structures, per };
  }

  /**
   * The target stored for each structure, where it is other atoms in each of several (`per`: the selection over two, a
   * text with `#1` or a saved name in it), without those it is nothing in; undefined otherwise.
   */
  snapshotPer(target: Target): ReadonlyMap<Ref, Target> | undefined {
    const held = this.snapshot(target);
    if (!holdsPer(held.select)) return undefined;
    const open = this.#open();
    const refs = (Array.isArray(held.structures) ? (held.structures as readonly Ref[]) : open).filter((ref) =>
      open.includes(ref),
    );
    if (!refs.length) throw noStructure(held.structures as readonly Ref[]);
    const { loci } = this.resolveLoci({ structures: refs, select: held.select });
    const there = refs.filter((ref) => !StructureElement.Loci.isEmpty(loci.get(ref)!));
    const label = held.label === undefined ? {} : { label: held.label };
    return new Map(
      (there.length ? there : refs).map((ref) => [
        ref,
        { ...this.snapshot({ structures: [ref], select: held.select }), ...label },
      ]),
    );
  }

  /** The structures the live selection is in. */
  #selectionStructures(): readonly Ref[] {
    const t = this.#live.selectionTarget?.();
    if (!t || isNothing(t.select))
      throw codedError('struct.selection.empty', this.#live.selectionNoAtoms?.() ?? 'Select something first');
    return Array.isArray(t.structures) ? t.structures : [];
  }

  /** The structures a text that is another in each is stored for: the target's, the selection's it reads, the current. */
  #scopes(target: Target): readonly Ref[] {
    if (Array.isArray(target.structures)) return target.structures as readonly Ref[];
    const selects = (a: Address): boolean => {
      if (this.#liveKeyword(a)) return true;
      if ('query' in a) return this.#languages.get(a.language)?.perStructure?.(a.query) === 'selection';
      return 'combine' in a ? a.of.some(selects) : 'around' in a && selects(a.around);
    };
    return selects(target.select) ? this.#selectionStructures() : this.#options.scene()!.resolveStructures().refs;
  }

  normalize(target: Target): Target {
    return { ...(target.structures ? { structures: target.structures } : {}), select: this.#normal(target.select) };
  }

  #normal(a: Address): Address {
    if ('selection' in a || 'live' in a || 'node' in a) return a;
    if ('bundle' in a || this.#liveKeyword(a) || this.#perStructure(a)) return a;
    if ('around' in a)
      return { around: this.#normal(a.around), radius: a.radius, wholeResidues: a.wholeResidues ?? true };
    if ('combine' in a) {
      const of: Address[] = [];
      for (const p of a.of.map((x) => this.#normal(x))) {
        // nested unions (and intersections) flattened; a subtraction keeps its order
        if (a.combine !== 'subtract' && 'combine' in p && p.combine === a.combine) of.push(...p.of);
        else of.push(p);
      }
      if (a.combine !== 'subtract') of.sort((x, y) => (stableKey(x) < stableKey(y) ? -1 : 1));
      return { combine: a.combine, of };
    }
    return { expression: this.compile(a) };
  }

  /** The canonical key: equal targets have one (F-COMP-1). */
  key(target: Target): string {
    return stableKey(this.normalize(target));
  }

  print(target: Target): string | undefined {
    // a text that names its structures by their numbers says them itself, while it reads back to them
    if (Array.isArray(target.structures) && 'query' in target.select && this.#isOfNumbered(target))
      return this.print({ select: target.select });
    // in one structure: `@<ref>: <target>`, read back by `read`
    if (Array.isArray(target.structures) && target.structures.length === 1) {
      const inner = this.print({ select: target.select });
      return inner === undefined ? undefined : `@${target.structures[0]}: ${inner}`;
    }
    const a = target.select;
    if ('all' in a) return 'all';
    if ('selection' in a) return 'selection';
    if ('live' in a) return a.live;
    if ('keyword' in a) return a.keyword;
    if ('node' in a) return `@${a.node}`;
    if ('address' in a)
      return a.numbering === 'label' && !/^label\s*:/i.test(a.address) ? `label:${a.address}` : a.address;
    if ('query' in a) {
      if (a.language === this.defaultLanguage) return a.query;
      if (a.language === 'molscript' && a.query.startsWith('(')) return a.query;
      return `${a.language}: ${a.query}`;
    }
    return undefined;
  }

  #isOfNumbered({ structures, select }: Target): boolean {
    const { query, language = this.defaultLanguage } = select as { query: string; language?: QueryLanguage };
    if (this.#languages.get(language)?.perStructure?.(query) !== 'numbers') return false;
    try {
      return sameRefs(this.#query(query, language).structures, structures);
    } catch {
      return false;
    }
  }

  place(place: Place | PlaceComponent): Target {
    return placeTarget(place, this.#structures());
  }

  #structures(): readonly NamedStructure[] {
    const scene = this.#options.scene();
    return scene ? namedStructures(scene) : [];
  }

  addressOf(input: TargetInput): string | undefined {
    const target = this.readInput(input);
    const { select } = target;
    const atoms = this.resolveLoci(target).loci;
    const parts = [...atoms].filter(([, l]) => !StructureElement.Loci.isEmpty(l));
    if (parts.length === 0) return undefined;
    const reads = (text: string) => {
      try {
        const back = this.resolveLoci(text).loci;
        return (
          parts.every(([ref]) => back.has(ref)) &&
          [...back].every(([ref, l]) => {
            const was = atoms.get(ref);
            return was ? StructureElement.Loci.areEqual(l, was) : StructureElement.Loci.isEmpty(l);
          })
        );
      } catch {
        return false;
      }
    };
    // what it was typed as, else its atoms' address: first as an address with no prefix reads
    const texts: (string | undefined)[] = [];
    if (!holdsAtoms(select) && !hasLive(select)) texts.push(this.print({ select }));
    if (parts.length === 1)
      for (const numbering of [this.#config.numbering, 'label'] as const)
        for (const copies of [false, true]) {
          const text = printAddress(parts[0][1], PrintedRanges, { numbering, copies });
          if (text) texts.push(numbering === this.#config.numbering ? text : `label:${text}`);
        }
    const named = (t: string) => `@${parts[0][0]}: ${t}`;
    for (const t of texts) if (t && reads(t)) return t;
    if (parts.length === 1) for (const t of texts) if (t && reads(named(t))) return named(t);
    return undefined;
  }

  nameOf(input: TargetInput): string {
    const { byStructure, count } = this.resolve(input);
    const parts = [...this.resolveLoci(input).loci.values()].filter((l) => !StructureElement.Loci.isEmpty(l));
    return byStructure.size === 1 ? shortName(parts[0], count, this.#config.numbering) : countWords(count);
  }

  // --- resolution ----------------------------------------------------------------------------------------------------

  resolve(input: TargetInput): ResolvedTarget {
    const r = this.resolveLoci(input);
    const byStructure = new Map<Ref, { bundle: StructureElement.Bundle; count: Counts }>();
    let count = Empty;
    for (const [ref, loci] of r.loci) {
      if (StructureElement.Loci.isEmpty(loci)) continue;
      const c = countsOf(loci);
      byStructure.set(ref, { bundle: StructureElement.Bundle.fromLoci(loci), count: c });
      count = addCounts(count, c);
    }
    return { target: r.target, key: r.key, byStructure, count, rule: r.rule };
  }

  /**
   * The atoms per structure in scope: those the target names, else the current structures (F-STRUCT-8). `single`: a
   * target meant for one structure that selects atoms in several is `struct.target.ambiguous` (`config.targets.ambiguous`
   * `ask`), naming them.
   */
  resolveLoci(input: TargetInput, options?: { single?: boolean }): LociResolution {
    const target = this.readInput(input);
    const scene = this.#options.scene();
    if (!scene) throw codedError('struct.target.no-structure', 'No structure to apply it to');
    const named = Array.isArray(target.structures) ? (target.structures as readonly Ref[]) : undefined;
    const nodeStructure = 'node' in target.select ? scene.structureOf(target.select.node) : undefined;
    if ('node' in target.select && !nodeStructure) {
      throw this.#noNode(target.select.node);
    }
    const { refs, rule } = scene.resolveStructures(nodeStructure ? [nodeStructure] : named);
    if (refs.length === 0) throw noStructure(named);
    const key = this.key(target);
    const loci = new Map<Ref, StructureElement.Loci>();
    for (const ref of refs) {
      const structure = scene.structureData(ref);
      if (structure) loci.set(ref, this.#lociIn(target.select, ref, structure, key));
    }
    if (options?.single && !named && this.#config.ambiguous === 'ask') {
      const hits = [...loci].filter(([, l]) => !StructureElement.Loci.isEmpty(l)).map(([ref]) => ref);
      if (hits.length > 1) {
        const text = this.print(target);
        const names = hits.map((ref) => `${scene.get(ref)?.label ?? ref}${text ? ` · ${text}` : ''}`);
        // what a caller may give instead: the target in one structure, as text the reader reads back
        const allowed = text ? hits.map((ref) => `@${ref}: ${text}`) : names;
        throw codedError(
          'struct.target.ambiguous',
          `It selects atoms in ${hits.length} structures: name one (${names.join(', ')})`,
          undefined,
          undefined,
          { structures: hits, allowed },
        );
      }
    }
    return { target, key, rule, loci };
  }

  #lociIn(a: Address, ref: Ref, structure: Structure, key?: string): StructureElement.Loci {
    const none = () => StructureElement.Loci.none(structure);
    const live = this.#live;
    if ('selection' in a || ('live' in a && a.live === 'selection')) return live.selectionLoci?.(ref) ?? none();
    if ('live' in a) {
      const t = live.focusTarget?.();
      return t ? this.#lociIn(t.select, ref, structure) : none();
    }
    if ('per' in a) return Object.hasOwn(a.per, ref) ? this.#lociIn(a.per[ref], ref, structure) : none();
    if (this.#perStructure(a)) return this.#lociIn({ expression: this.compile(a, ref) }, ref, structure);
    if ('bundle' in a) {
      if (a.structureHash !== undefined && a.structureHash !== structureHash(structure)) return none();
      if (a.bundle.hash !== -1 && a.bundle.hash !== structure.hashCode) return none();
      return ofResidues(StructureElement.Bundle.toLoci(a.bundle, structure), isOfResidues(a.bundle));
    }
    if ('node' in a) {
      const scene = this.#options.scene();
      if (scene?.structureOf(a.node) !== ref) return none();
      const t = this.#nodeTarget(a.node);
      return t === 'structure' ? StructureElement.Loci.all(structure) : this.#lociIn(t.select, ref, structure);
    }
    if ('combine' in a && this.#hasLive(a)) {
      const parts = a.of.map((p) => this.#lociIn(p, ref, structure));
      if (parts.length === 0) return none();
      const op =
        a.combine === 'union'
          ? StructureElement.Loci.union
          : a.combine === 'intersect'
            ? StructureElement.Loci.intersect
            : StructureElement.Loci.subtract;
      return parts.slice(1).reduce((x, y) => op(x, y), parts[0]);
    }
    if ('around' in a && this.#hasLive(a)) {
      const inner = this.#lociIn(a.around, ref, structure);
      const out = StructureElement.Loci.extendToRadius(inner, a.radius);
      return a.wholeResidues === false ? out : StructureElement.Loci.extendToWholeResidues(out);
    }
    // a keyword of the selection: v5's query with this structure's selection as its current, each time
    const ofSelection = this.#liveKeyword(a);
    if (ofSelection) {
      const loci = live.selectionLoci?.(ref);
      const current =
        loci && !StructureElement.Loci.isEmpty(loci)
          ? StructureSelection.Sequence(structure, [StructureElement.Loci.toStructure(loci)])
          : StructureSelection.Empty(structure);
      const selection = Script.getStructureSelection(ofSelection.expression as never, structure, {
        currentSelection: current,
      });
      return StructureSelection.toLociWithSourceUnits(selection);
    }
    // a compiled form: cached by key and structure version
    const own = key ?? stableKey(this.#normal(a));
    const k = `${own}@${versionOf(structure)}`;
    const hit = this.#cache.get(structure)?.get(own);
    const known = this.#cachedKeys.get(k);
    if (hit && known) {
      this.#cachedKeys.delete(k);
      this.#cachedKeys.set(k, known);
      return hit;
    }
    const expression = 'expression' in a ? a.expression : this.compile(a);
    const selection = Script.getStructureSelection(expression as never, structure);
    const loci = StructureSelection.toLociWithSourceUnits(selection);
    // what reads a property attached later (`prepare`) is not kept: the structure's version does not move with it
    if (this.#needsProperty(a)) return loci;
    let byKey = this.#cache.get(structure);
    if (!byKey) this.#cache.set(structure, (byKey = new Map()));
    byKey.set(own, loci);
    this.#cachedKeys.set(k, { of: new WeakRef(structure), key: own });
    if (this.#cachedKeys.size > this.#config.cache.size) {
      const [oldest, { of, key: gone }] = this.#cachedKeys.entries().next().value!;
      this.#cachedKeys.delete(oldest);
      const s = of.deref();
      if (s) this.#cache.get(s)?.delete(gone);
    }
    return loci;
  }

  #nodeTarget(ref: Ref): Target | 'structure' {
    const scene = this.#options.scene();
    const node = scene?.get(ref);
    if (node?.kind === 'structure') return 'structure';
    // an Entities row (an entity, a chain, a residue): its atoms by its ids (plugin › Scene › Entities)
    const row = !node && scene?.structureOf(ref) !== undefined ? entitiesRowSelect(ref) : undefined;
    if (row) return { structures: [scene!.structureOf(ref)!], select: row };
    const { engine } = this.#options;
    const t =
      node?.kind === 'component'
        ? drawnTargetOf(engine, ref, (a) => this.compile(a, scene!.structureOf(ref)))
        : undefined;
    if (!t) throw this.#noNode(ref);
    return t;
  }

  /**
   * What the target's keywords read attached to each structure in scope first (v5's `ensureCustomProperties`: `helix`
   * and `sheet`, as `ss H` in a text, the computed secondary structure), awaited by a command's run before it resolves; resolution itself is
   * synchronous and reads what is attached (plugin › Targets › Resolution).
   */
  async prepare(input: TargetInput): Promise<void> {
    let target: Target;
    try {
      target = this.readInput(input);
    } catch {
      // unreadable: the resolution says why
      return;
    }
    const ensure = new Set<NonNullable<TargetKeyword['ensure']>>();
    const walk = (a: Address) => {
      if ('keyword' in a) {
        const k = this.#keywords.get(a.keyword.toLowerCase());
        if (k?.ensure) ensure.add(k.ensure);
      } else if (this.#readsSecondaryStructure(a)) {
        const attach = this.#keywords.get('helix')?.ensure;
        if (attach) ensure.add(attach);
      } else if ('combine' in a) a.of.forEach(walk);
      else if ('around' in a) walk(a.around);
    };
    walk(target.select);
    const scene = this.#options.scene();
    if (!ensure.size || !scene) return;
    const named = Array.isArray(target.structures) ? (target.structures as readonly Ref[]) : undefined;
    const ctx = { runtime: SyncRuntimeContext, assetManager: this.#options.engine.managers.asset };
    for (const ref of scene.resolveStructures(named).refs) {
      const structure = scene.structureData(ref);
      if (structure) for (const f of ensure) await f(ctx, structure);
    }
  }

  #needsProperty(a: Address): boolean {
    if ('keyword' in a) return !!this.#keywords.get(a.keyword.toLowerCase())?.ensure;
    if ('per' in a) return Object.values(a.per).some((p) => this.#needsProperty(p));
    if ('combine' in a) return a.of.some((p) => this.#needsProperty(p));
    if ('around' in a) return this.#needsProperty(a.around);
    return this.#readsSecondaryStructure(a);
  }

  /** Whether a language's text (`ss H`, `structure H`) or an expression reads it, as the keyword `helix` does. */
  #readsSecondaryStructure(a: Address): boolean {
    if (!('expression' in a || 'query' in a)) return false;
    try {
      const reads = (e: ScriptExpression) => JSON.stringify(e).includes(SecondaryStructureSymbol);
      if ('expression' in a) return reads(a.expression);
      return this.#perStructure(a) ? this.#open().some((ref) => reads(this.compile(a, ref))) : reads(this.compile(a));
    } catch {
      return false;
    }
  }

  /** The registry's keyword of the selection this address names, if it is one. */
  #liveKeyword(a: Address): TargetKeyword | undefined {
    if (!('keyword' in a)) return undefined;
    const k = this.#keywords.get(a.keyword.toLowerCase());
    return k?.ofSelection ? k : undefined;
  }

  #hasLive(a: Address): boolean {
    if (this.#liveKeyword(a) || this.#perStructure(a)) return true;
    if ('combine' in a) return a.of.some((p) => this.#hasLive(p));
    if ('around' in a) return this.#hasLive(a.around);
    return hasLive(a);
  }

  /** How many resolved targets are kept (for tests and the measurements). */
  get cached(): number {
    let n = 0;
    for (const { of } of this.#cachedKeys.values()) if (of.deref()) n++;
    return n;
  }
}

/** What to write for a word nothing has: the call that adds it, with the word in it. */
export function howToAdd({ word, compared }: { readonly word: string; readonly compared: boolean }): string {
  const name = word.toLowerCase();
  const what = compared ? "values: [{ chain: 'A', residue: 45, value: 0.9 }]" : "select: '…'";
  return `A page can add it: await plugin.targets.addWords('page', [{ name: '${name}', about: '…', ${what} }])`;
}

/** `expression` with the selection's (`current`) replaced by `current`: v5's query of the selection, stored. */
export function withCurrent(expression: ScriptExpression, current: ScriptExpression): ScriptExpression {
  const name = (MS.internal.generator.current() as { head: { name: string } }).head.name;
  const walk = (e: unknown): unknown => {
    if (!e || typeof e !== 'object' || Array.isArray(e)) return e;
    const apply = e as { head?: { name?: string }; args?: unknown };
    if (!('head' in apply)) return e;
    if (apply.head?.name === name) return current;
    if (apply.args === undefined) return e;
    const args = Array.isArray(apply.args)
      ? apply.args.map(walk)
      : Object.fromEntries(Object.entries(apply.args as object).map(([k, v]) => [k, walk(v)]));
    return { ...apply, args };
  };
  return walk(expression) as ScriptExpression;
}

function hasLive(a: Address): boolean {
  if ('selection' in a || 'live' in a || 'node' in a || 'bundle' in a) return true;
  if ('combine' in a) return a.of.some(hasLive);
  if ('around' in a) return hasLive(a.around);
  return false;
}

/** The address holds exact atoms somewhere (a bundle): a layer writes it as a query first (`asQuery`). */
export function holdsAtoms(a: Address): boolean {
  if ('bundle' in a) return true;
  if ('per' in a) return Object.values(a.per).some(holdsAtoms);
  if ('combine' in a) return a.of.some(holdsAtoms);
  if ('around' in a) return holdsAtoms(a.around);
  return false;
}

/** The address holds another part for each structure somewhere. */
function holdsPer(a: Address): boolean {
  if ('per' in a) return true;
  if ('combine' in a) return a.of.some(holdsPer);
  return 'around' in a && holdsPer(a.around);
}

const sameRefs = (a: Target['structures'], b: Target['structures']) => JSON.stringify(a) === JSON.stringify(b);

/** MolQL's empty selection: what a text that names other structures compiles to here. */
const isNone = (e: ScriptExpression) =>
  (e as { head?: { name?: string } }).head?.name ===
  (MS.struct.generator.empty() as { head: { name: string } }).head.name;

function isNothing(a: Address): boolean {
  return 'combine' in a && a.combine === 'union' && a.of.length === 0;
}
