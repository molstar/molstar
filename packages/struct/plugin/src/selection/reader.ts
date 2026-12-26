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
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { shortPdbId } from '@molstar/core/util/pdb-id';
import type { StructPluginConfig } from '../config.js';
import { codedError } from '../reporting/errors.js';
import type { StructIssue } from '../reporting/log.js';
import type { StructSceneModel } from '../models/scene.js';
import { noStructure, structuresThatCame } from '../models/scene-current.js';
import { namedStructures } from '../models/scene-labels.js';
import { entitiesRowSelect } from '../models/scene-facts.js';
import { inOther, type NumbersRead, numbersRead } from './numbers-read.js';
import type { StructFeature } from '../spec.js';
import { componentTargetOf, drawnTargetOf } from '../features/component/target.js';
import type { LanguageWords } from '@molstar/struct-query-language/transpilers/words';
import type { AddedWord, OwnedWord } from './added-words.js';
import { AnyResidueName, compileParsedAddress, type ParsedAddress, parseAddress } from './address.js';
import { keywordName } from './keywords.js';
import { shortName } from './names.js';
import { type Place, type PlaceComponent, placeAddress, placeTarget, structuresNamed } from './place.js';
import { type NamedStructure, readTargetData } from './where.js';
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
import type { LiveSources, LociResolution } from './reader-types.js';
import { Empty, countsOf, addCounts } from './atom-counts.js';
import { stableKey, SecondaryStructureSymbol, isNone } from './address-forms.js';
import { notComposed, queryError } from './query-errors.js';
import { ResolutionCache } from './resolution-cache.js';
import { TargetVocabulary } from './vocabulary.js';
import { type SnapshotSource, snapshotTarget, asQueryTarget, snapshotPerTarget } from './snapshot.js';
import { type PrintSource, printTarget, targetAddress } from './print.js';
import { type TextSource, readText, refsOf } from './read-text.js';
import { type AtomsSource, lociIn } from './structure-atoms.js';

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

/** What opens a file's models each as a structure of its own (`structure.apply-hierarchy`), as the viewer says it. */
const ModelsApart = "the structure's Hierarchy preset, All Models (the Scene panel, its Source),";

export { addCounts, countsOf } from './atom-counts.js';
export type { LiveSources, LociResolution } from './reader-types.js';
export { holdsAtoms, stableKey, withCurrent } from './address-forms.js';
export { howToAdd } from './query-errors.js';
export { structureHash } from './resolution-cache.js';

export interface TargetReaderOptions {
  readonly config: StructPluginConfig;
  readonly parts: readonly StructFeature[];
  readonly engine: PluginContext;
  /** The scene model, once a feature made it. */
  readonly scene: () => StructSceneModel | undefined;
  /** The plugin's log and issues; none: nothing is said. */
  readonly report?: (issue: StructIssue) => void;
}

export class StructTargetReader implements TargetReader {
  readonly languages: readonly QueryLanguageEntry[];
  /** The keywords, the languages and the added words. */
  readonly #vocabulary: TargetVocabulary;
  /** Resolved atoms by structure and key. */
  readonly #cache = new ResolutionCache();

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
    this.#vocabulary = new TargetVocabulary(options.parts, {
      compileWord: (source, language) => this.#compileText(source, language, false).expression,
      models: () => this.#modelsOf(this.#ref ?? this.#open()[0]),
      loadedModels: () => this.#open().flatMap((ref) => this.#modelsOf(ref)),
      for: (structure, fn) => this.#for(structure, fn),
      namedTarget: (name) => this.#namedTarget(name),
      namedExpression: (name) => this.#namedExpression(name),
      residueName: (name) => this.#residueName(name),
      changed: () => this.#compiled.clear(),
      addedAgain: (names) => this.#sayOlder(names),
    });
    this.languages = this.#vocabulary.languages;
  }

  /** What the reader's parts are given of it (`read-text.ts`, `structure-atoms.ts`, `snapshot.ts`, `print.ts`). */
  readonly #source = ((reader: StructTargetReader): SnapshotSource & PrintSource & TextSource & AtomsSource => ({
    live: () => this.#live,
    scene: () => this.#options.scene(),
    open: () => this.#open(),
    language: (id) => this.#vocabulary.byId.get(id!),
    nodeTarget: (ref) => this.#nodeTarget(ref),
    liveKeyword: (a) => this.#liveKeyword(a),
    perStructure: (a) => this.#perStructure(a),
    compile: (address, structure) => this.compile(address, structure),
    print: (target) => this.print(target),
    snapshot: (target) => this.snapshot(target),
    resolveLoci: (input) => this.resolveLoci(input),
    get defaultLanguage() {
      return reader.defaultLanguage;
    },
    structuresOfQuery: (query, language) => this.#query(query, language).structures,
    readInput: (input) => this.readInput(input),
    numbering: () => this.#config.numbering,
    languages: () => this.#vocabulary.byId,
    isKeyword: (name) => this.#vocabulary.byName.has(name),
    isWord: (name) => !!this.#vocabulary.word(name),
    config: () => this.#config,
    structures: () => this.#structures(),
    savedAs: (name) => this.#live.named?.(name, true),
    namedTarget: (name) => this.#namedTarget(name),
    residueName: (name) => this.#residueName(name),
    addressExpression: (text, parsed) => this.#addressExpression(text, parsed),
    notComposed: (text, language) => this.#notComposed(text, language),
    query: (text, language) => this.#query(text, language),
    read: (text) => this.read(text),
    needsProperty: (a) => this.#needsProperty(a),
    normal: (a) => this.#normal(a),
    cache: this.#cache,
    cacheSize: () => this.#config.cache.size,
  }))(this);

  /** The keywords composed, and the words added that select. */
  get keywords(): readonly TargetKeyword[] {
    return this.#vocabulary.keywords;
  }

  get words(): readonly OwnedWord[] {
    return this.#vocabulary.list;
  }

  addWords(owner: string, words: readonly AddedWord[]): Promise<() => void> {
    return this.#vocabulary.add(owner, words);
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
    return this.#vocabulary.word(name);
  }

  /**
   * The words a language's text may use beside its own; `also`: names one may have been misspelled from; `structure`: the
   * one the text is compiled for, whose values a function's are.
   */
  wordsOf(language: QueryLanguage, also: Iterable<string> = [], structure?: Ref): LanguageWords {
    return this.#vocabulary.wordsOf(language, also, structure);
  }

  /** The selection saved by a name: as it was written, else in any case, where a keyword is not called so. */
  #namedTarget(name: string): Target | undefined {
    const { named } = this.#live;
    return (
      named?.(name, true) ?? (keywordName(name, (n) => this.#vocabulary.byName.has(n)) ? undefined : named?.(name))
    );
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
    return this.#vocabulary.byId.has(id) ? id : 'molscript';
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
    return readText(this.#source, t, options);
  }

  /** A residue's name as a loaded structure writes it, in any case typed. */
  #residueName(name: string): string | undefined {
    const upper = name.toUpperCase();
    const has = (n: string) =>
      this.#open().some((ref) => this.#modelsOf(ref).some((m) => m.properties.chemicalComponentMap.has(n)));
    return has(upper) ? upper : has(name) ? name : undefined;
  }

  #notComposed(text: string, language: QueryLanguage) {
    return notComposed(text, language, this.#vocabulary.byId.keys());
  }

  #addressExpression(text: string, parsed: ParsedAddress): ScriptExpression {
    try {
      return compileParsedAddress(parsed);
    } catch (e) {
      throw codedError('struct.target.unreadable', `'${text}': ${(e as Error).message}`, undefined, e);
    }
  }

  /** A target param's value: text read, a `Target` as given. */
  readInput(input: TargetInput): Target {
    if (typeof input === 'string') return this.read(input);
    for (const h of this.#heard) h.add(input);
    return readTargetData(input, {
      text: (text) => this.read(text),
      place: placeAddress,
      named: (structure) => structuresNamed(structure, this.#structures()),
      refs: (structure) =>
        this.#options.scene()?.get(structure) ? [structure] : refsOf(structure, this.#structures()),
      current: () => this.#options.scene()?.resolveStructures(undefined).refs ?? [],
    });
  }

  #query(text: string, language: QueryLanguage): Target {
    const id = language === 'mol-script' ? 'molscript' : language;
    const select = { query: text, language: id };
    // a text that names structures by their numbers is of those, whichever are current
    const open = this.#vocabulary.byId.get(id)?.perStructure?.(text) === 'numbers' ? this.#open() : [];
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
    const entry = this.#vocabulary.byId.get(id);
    if (!entry) {
      throw codedError(
        'struct.target.unknown-language',
        `No query language '${language}' is composed`,
        undefined,
        undefined,
        {
          language,
          allowed: [...this.#vocabulary.byId.keys()],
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
   * (`lociIn`) or stored (`snapshot`).
   */
  #perStructure(a: Address): boolean {
    if ('per' in a) return true;
    if ('keyword' in a) return !!this.#vocabulary.byName.get(a.keyword.toLowerCase())?.perStructure;
    if (!('query' in a)) return false;
    const language = a.language ?? this.defaultLanguage;
    if (this.#vocabulary.byId.get(language)?.perStructure?.(a.query)) return true;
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
    const entry = this.#vocabulary.byId.get(language);
    if (!entry) throw this.#notComposed(text, language);
    let named = false;
    let limited = false;
    const words = this.wordsOf(
      language,
      this.#vocabulary.keywords.map((k) => k.name),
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
    const { value: r, live: reads } = this.#vocabulary.added?.tracked(read) ?? { value: read(), live: false };
    const live = reads || limited || !!words.live;
    if ('expression' in r)
      return { expression: r.expression, kept: !named && !live && !entry.perStructure?.(text), live };

    throw queryError(r, {
      text,
      language,
      entry,
      words: this.#vocabulary.added,
      adding: this.#vocabulary.adding,
      languages: [...this.#vocabulary.byId.keys()],
      readsAsChimeraX: (t) => this.readsAsChimeraX(t),
    });
  }

  /** Whether any text of an address names structures by their numbers in the scene (ChimeraX's `#1`). */
  readsNumbers(a: Address): boolean {
    if ('query' in a)
      return this.#vocabulary.byId.get(a.language ?? this.defaultLanguage)?.perStructure?.(a.query) === 'numbers';
    if ('combine' in a) return a.of.some((p) => this.readsNumbers(p));
    return 'around' in a && this.readsNumbers(a.around);
  }

  /** Whether ChimeraX reads a text written with its symbols and finds atoms: said where another language does not. */
  readsAsChimeraX(text: string): boolean {
    if (!this.#vocabulary.byId.has('chimerax') || !/[#/:@]/.test(text)) return false;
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
    const k = this.#vocabulary.byName.get(keywordName(name, (n) => this.#vocabulary.byName.has(n)) ?? '');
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
      const k = this.#vocabulary.byName.get(address.keyword.toLowerCase());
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
    return snapshotTarget(this.#source, target);
  }

  /**
   * The target as a query (plugin › Themes › Layers: a layer holds a query, never atoms): its live parts read now
   * (`snapshot`); exact atoms (a bundle: a pick's, `scene.pick`) written per structure as their element-level
   * expression (the engine's loci → expression), as the live selection's parts are. `per`: each structure's own query,
   * so one structure's atoms never select another's.
   */
  asQuery(target: Target): { target: Target; structures?: readonly Ref[]; per?: ReadonlyMap<Ref, Target> } {
    return asQueryTarget(this.#source, target);
  }

  /**
   * The target stored for each structure, where it is other atoms in each of several (`per`: the selection over two, a
   * text with `#1` or a saved name in it), without those it is nothing in; undefined otherwise.
   */
  snapshotPer(target: Target): ReadonlyMap<Ref, Target> | undefined {
    return snapshotPerTarget(this.#source, target);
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
    return printTarget(this.#source, target);
  }

  place(place: Place | PlaceComponent): Target {
    return placeTarget(place, this.#structures());
  }

  #structures(): readonly NamedStructure[] {
    const scene = this.#options.scene();
    return scene ? namedStructures(scene) : [];
  }

  addressOf(input: TargetInput): string | undefined {
    return targetAddress(this.#source, input);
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
      if (structure) loci.set(ref, lociIn(this.#source, target.select, ref, structure, key));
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
        const k = this.#vocabulary.byName.get(a.keyword.toLowerCase());
        if (k?.ensure) ensure.add(k.ensure);
      } else if (this.#readsSecondaryStructure(a)) {
        const attach = this.#vocabulary.byName.get('helix')?.ensure;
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
    if ('keyword' in a) return !!this.#vocabulary.byName.get(a.keyword.toLowerCase())?.ensure;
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
    const k = this.#vocabulary.byName.get(a.keyword.toLowerCase());
    return k?.ofSelection ? k : undefined;
  }

  /** How many resolved targets are kept (for tests and the measurements). */
  get cached(): number {
    return this.#cache.size;
  }
}
