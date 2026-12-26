/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The added words of one plugin (plugin › Targets › Added words): added and checked, and read for a language. A chunk of
// its own: a plugin nobody adds a word to never loads it.

import { Column } from '@molstar/core/data/db';
import type { Model } from '@molstar/model/model/structure/model';
import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import type { Expression } from '@molstar/struct-query-language/language/expression';
import {
  type LanguageWord,
  type LanguageWords,
  needsComparison,
  type WordComparison,
  WordName,
} from '@molstar/struct-query-language/transpilers/words';
import { codeMessage } from '../reporting/codes.js';
import { codedError } from '../reporting/errors.js';
import type {
  AddedWord,
  OwnedWord,
  SelectWord,
  ValuesWord,
  ValueWord,
  Word,
  WordResidue,
  WordValue,
} from './added-words.js';
import { expressionProblem } from './molscript.js';
import type { QueryLanguage, ScriptExpression, TargetKeyword } from './types.js';

/** What the registry asks of the reader. */
export interface WordsPort {
  /** A word's own text or expression compiled: with the added words and the keywords, no selection or entry. */
  compile(source: string | ScriptExpression, language: QueryLanguage): ScriptExpression;
  /** The languages composed: what each has itself, by lower-case name. */
  languages(): Iterable<{ readonly id: string; readonly title: string; readonly words?: ReadonlySet<string> }>;
  /** Whether Mol*'s keywords have the name. */
  keyword(name: string): boolean;
  /** The models a function's values are read of: the structure's that a text is being compiled for. */
  readonly models: () => Iterable<Model>;
  /** Every model loaded. */
  readonly loaded: () => Iterable<Model>;
}

const Forms = ['select', 'values', 'value', 'run'] as const;
const LiveNames = new Set(['selection', 'focus', 'all', 'everything']);
const names = (w: Word) => [w.name, ...(w.aliases ?? [])].map((n) => n.toLowerCase());

/** One value and where it is. */
interface Placed {
  /** The entry its row names; any without it. */
  readonly entry?: string;
  readonly chain?: string;
  readonly seq: number;
  /** `''`: none; undefined: any. */
  readonly ins?: string;
  readonly atom?: string;
  /** The model a function was asked of, where a structure has several. */
  readonly model?: number;
  readonly value: Exclude<WordValue, null | undefined>;
}
/** The names the places are written in: the author's or the file's. */
type Naming = 'auth' | 'label' | 'model';

export class AddedWords {
  readonly #port: WordsPort;
  /** By lower-case name, aliases too. */
  readonly #byName = new Map<string, OwnedWord>();
  /** What each `select` compiled to; made again after any change, and each time where it reads a function's values. */
  readonly #selected = new Map<AddedWord, ScriptExpression>();
  readonly #removed = new WeakSet<OwnedWord>();
  readonly #compiling: AddedWord[] = [];
  /** Whether what is being compiled reads values that follow what is loaded. */
  #live = false;
  /** A function's values by model, kept as long as the model. */
  readonly #ofModel = new WeakMap<ValueWord, WeakMap<Model, readonly Placed[]>>();
  readonly #rows = new WeakMap<ValuesWord, { naming: Naming; placed: readonly Placed[] }>();

  constructor(port: WordsPort) {
    this.#port = port;
  }

  get list(): readonly OwnedWord[] {
    return [...new Set(this.#byName.values())];
  }

  /** Whether a word is a function's values: a text may be of what is loaded. */
  get hasFunctions(): boolean {
    return this.list.some(({ word }) => 'value' in word);
  }

  get(name: string): OwnedWord | undefined {
    return this.#byName.get(name.toLowerCase());
  }

  /** The words, all or none; one its owner added before is replaced. Gives back what takes them out. */
  add(owner: string, words: readonly AddedWord[]): () => void {
    const before = new Map(this.#byName);
    try {
      const added = words.map((word, i): OwnedWord => {
        this.#check(owner, word, i);
        return { owner, word };
      });
      const taken = new Map<string, number>();
      added.forEach((entry, i) => {
        // the owner's earlier word of that name goes, its aliases too
        const old = this.#byName.get(entry.word.name.toLowerCase());
        if (old?.owner === owner) for (const n of names(old.word)) this.#byName.delete(n);
        for (const n of names(entry.word)) {
          const other = taken.get(n);
          if (other !== undefined) throw duplicate(`words[${other}] and words[${i}] are both '${n}'`, n);
          taken.set(n, i);
          const has = this.#byName.get(n);
          if (has && !added.includes(has)) throw takenBy(n, has.owner, owner);
          this.#byName.set(n, entry);
        }
      });
      this.#selected.clear();
      added.forEach(({ word }, i) => this.#read(word, i));
      return () => {
        for (const entry of added) this.#removed.add(entry);
        for (const [n, e] of this.#byName) if (added.includes(e)) this.#byName.delete(n);
        // what they replaced comes back (a lazy part's stub's, when the part goes), unless it was taken out itself
        for (const [n, e] of before)
          if (e.owner === owner && !this.#removed.has(e) && !this.#byName.has(n)) this.#byName.set(n, e);
        this.#selected.clear();
      };
    } catch (e) {
      this.#byName.clear();
      for (const [n, entry] of before) this.#byName.set(n, entry);
      this.#selected.clear();
      throw e;
    }
  }

  /** A word's shape and its names against what has them already. */
  #check(owner: string, word: AddedWord, i: number) {
    const w = (word ?? {}) as unknown as Partial<Record<string, unknown>> & Partial<Word>;
    const at = `words[${i}]${typeof w.name === 'string' ? ` '${w.name}'` : ''}`;
    const invalid = (problem: string) => {
      const code = 'struct.compose.invalid-word';
      return codedError(code, codeMessage(code, { owner, problem: `${at} ${problem}` }), undefined, undefined, {
        owner,
        index: i,
        ...(w.name ? { name: w.name } : {}),
      });
    };
    const forms = Forms.filter((f) => w[f] !== undefined);
    if (forms.length !== 1)
      throw invalid(
        forms.length ? `has ${forms.join(' and ')}: a word is one of them` : `needs one of ${Forms.join(', ')}`,
      );
    for (const n of [w.name, ...(w.aliases ?? [])]) {
      if (typeof n !== 'string' || !WordName.test(n))
        throw invalid(
          `needs a name of letters, digits and _, a letter first: '${String(n)}' does not read as one word`,
        );
      if (n.length === 1) throw invalid(`needs a longer name: '${n}' reads as a chain`);
      if (LiveNames.has(n.toLowerCase())) throw duplicate(`'${n}' is Mol*'s own word. Take another name`, n);
    }
    if (typeof w.about !== 'string' || !w.about.trim()) throw invalid('needs `about`: one line that says what it is');
    if ('run' in word) {
      if (typeof word.run !== 'string' && typeof word.run !== 'function') throw invalid('`run` is text or a function');
      for (const [name, kind] of Object.entries(word.args ?? {})) {
        const text = kind as { text?: unknown } | null;
        const known =
          ['selection', 'number', 'text', 'color'].includes(kind as string) ||
          typeof kind === 'number' ||
          typeof kind === 'boolean' ||
          (typeof text === 'object' && typeof text?.text === 'string');
        if (!WordName.test(name) || !known)
          throw invalid(
            `\`args.${name}\` is 'selection', 'number', 'text' or 'color', or a default: a number, a boolean, { text }`,
          );
      }
      return;
    }
    if ('values' in word && !Array.isArray(word.values)) throw invalid('`values` is a list of rows');
    if ('value' in word && typeof word.value !== 'function') throw invalid('`value` is a function of a residue');
    for (const n of names(word)) {
      if (this.#port.keyword(n)) throw duplicate(`'${n}' is Mol*'s keyword. Take another name`, n);
      for (const l of this.#port.languages()) {
        if (!l.words?.has(n) || (word.languages && !word.languages.includes(l.id))) continue;
        throw duplicate(`'${n}' is ${l.title}'s. Take another name, or leave ${l.id} out of \`languages\``, n);
      }
    }
  }

  /** What a word says is read once, when it is added: a broken one fails there. */
  #read(word: AddedWord, i: number) {
    if ('run' in word) return;
    try {
      if ('select' in word) {
        const problem = typeof word.select === 'string' ? undefined : expressionProblem(word.select);
        if (problem) throw new Error(problem);
        this.select(word);
      }
      if ('values' in word || 'value' in word) this.#placed(word);
      const language = ('language' in word && word.language) || word.languages?.[0] || 'pymol';
      for (const text of word.examples ?? []) this.#port.compile(text, language);
    } catch (e) {
      const code = 'struct.compose.invalid-word';
      const problem = `words[${i}] '${word.name}': ${(e as Error).message}`;
      throw codedError(code, codeMessage(code, { problem }), undefined, e, { index: i, name: word.name });
    }
  }

  /** What `select` selects. */
  select(word: SelectWord): ScriptExpression {
    const kept = this.#selected.get(word);
    if (kept) return kept;
    if (this.#compiling.includes(word)) {
      const circle = [...this.#compiling.slice(this.#compiling.indexOf(word)), word].map((w) => w.name);
      throw new Error(`it is made of itself: ${circle.join(' → ')}`);
    }
    this.#compiling.push(word);
    try {
      const { value, live } = this.tracked(() => this.#port.compile(word.select, word.language ?? 'pymol'));
      if (!live) this.#selected.set(word, value);
      return value;
    } finally {
      this.#compiling.pop();
    }
  }

  /** `fn`, and whether what it compiled follows what is loaded (a function's values): then it is not kept. */
  tracked<T>(fn: () => T): { value: T; live: boolean } {
    const outer = this.#live;
    this.#live = false;
    try {
      const value = fn();
      return { value, live: this.#live };
    } finally {
      // what holds this text follows it too
      this.#live ||= outer;
    }
  }

  /** The words as a language reads them; `also`: other names one may have been misspelled from. */
  of(language: QueryLanguage, also: Iterable<string> = []): LanguageWords {
    const read = (w: AddedWord) => !('run' in w) && (!w.languages || w.languages.includes(language));
    let live = false;
    /** `fn`, and whether what it read follows what is loaded. */
    const noted =
      <A extends unknown[]>(fn: (...args: A) => Expression) =>
      (...args: A) => {
        const r = this.tracked(() => fn(...args));
        live ||= r.live;
        return r.value;
      };
    return {
      get: (name) => {
        const word = this.get(name)?.word;
        if (!word || !read(word)) return undefined;
        const { select, compare } = this.#reading(word);
        return { ...(select ? { select: noted(select) } : {}), ...(compare ? { compare: noted(compare) } : {}) };
      },
      get live() {
        return live;
      },
      names: [...[...this.#byName].filter(([, e]) => read(e.word)).map(([n]) => n), ...also],
    };
  }

  #reading(word: AddedWord): LanguageWord {
    if ('select' in word) return { select: () => this.select(word) as Expression };
    if ('run' in word) return {};
    return {
      compare: (op, values) => this.#compare(word, op, values),
      // yes or no values: the word alone is the residues with yes
      select: () => {
        const { naming, placed } = this.#placed(word);
        if (placed.some((p) => p.value !== undefined && typeof p.value !== 'boolean')) throw needsComparison(word.name);
        return groups(naming, placed, (p) => p.value === true);
      },
    };
  }

  #compare(word: ValuesWord | ValueWord, op: WordComparison, values: readonly string[]): Expression {
    const { naming, placed } = this.#placed(word);
    const some = placed.filter((p) => p.value !== undefined);
    const numeric = some.length > 0 && some.every((p) => isNumber(p.value));
    const wanted = numeric ? values.map(Number) : values.map((v) => v.toLowerCase());
    if (numeric && wanted.some((v) => Number.isNaN(v)))
      throw new Error(`'${word.name}' has numbers, and '${values.find((v) => Number.isNaN(Number(v)))}' is none`);
    if (!numeric && some.length && op !== '=' && op !== '!=')
      throw new Error(`'${word.name}' has words, not numbers: compare it as ${word.name} = ${some[0].value}`);
    const holds = (value: Placed['value']) => {
      const v = numeric ? Number(value) : String(value).toLowerCase();
      switch (op) {
        case '=':
          return wanted.includes(v as never);
        case '!=':
          return !wanted.includes(v as never);
        case '>':
          return v > wanted[0];
        case '<':
          return v < wanted[0];
        case '>=':
          return v >= wanted[0];
        case '<=':
          return v <= wanted[0];
      }
    };
    return groups(naming, placed, (p) => holds(p.value));
  }

  #placed(word: ValuesWord | ValueWord): { naming: Naming; placed: readonly Placed[] } {
    if ('values' in word) {
      let rows = this.#rows.get(word);
      if (!rows) this.#rows.set(word, (rows = placedRows(word)));
      return rows;
    }
    this.#live = true;
    const models = [...this.#port.models()];
    const of = models.map((m) => this.#inModel(word, m));
    // the same values in every model of the structure (an ensemble's, most often): one list for all
    const same = of.every((l) => l === of[0] || JSON.stringify(l) === JSON.stringify(of[0]));
    const placed = same ? (of[0] ?? []) : of.flatMap((l, i) => l.map((p) => ({ ...p, model: models[i].modelNum })));
    if (!placed.length && models.length && [...this.#port.loaded()].every((m) => !this.#inModel(word, m).length))
      throw new Error(
        `'${word.name}' gave no value for any residue. Its function gets { ${ResidueFields} }, and gives a number, a text, true or false`,
      );
    return { naming: 'model', placed };
  }

  /** A function's values in a model, asked once. */
  #inModel(word: ValueWord, model: Model): readonly Placed[] {
    let byModel = this.#ofModel.get(word);
    if (!byModel) this.#ofModel.set(word, (byModel = new WeakMap()));
    let own = byModel.get(model);
    if (!own) byModel.set(model, (own = placedIn(model, word)));
    return own;
  }

  /** The `select` words as the reader's keywords: alone in a target, in menus and completion. */
  keywords(ensure: TargetKeyword['ensure'], needs: (e: ScriptExpression) => boolean): Map<string, TargetKeyword> {
    const out = new Map<string, TargetKeyword>();
    const made = new Map<AddedWord, TargetKeyword>();
    const registry = this;
    for (const [name, { word }] of this.#byName) {
      if (!('select' in word)) continue;
      let k = made.get(word);
      if (!k) {
        const select = () => this.select(word);
        k = {
          name: word.name.toLowerCase(),
          description: word.about,
          get expression() {
            return select();
          },
          get perStructure() {
            return registry.tracked(select).live;
          },
          get ensure() {
            return needs(select()) ? ensure : undefined;
          },
        };
        made.set(word, k);
      }
      out.set(name, k);
    }
    return out;
  }
}

const isNumber = (v: Placed['value']) =>
  typeof v === 'number' || (typeof v === 'string' && v.trim() !== '' && !Number.isNaN(Number(v)));

function duplicate(problem: string, name: string) {
  const code = 'struct.compose.duplicate-word';
  return codedError(code, codeMessage(code, { problem }), undefined, undefined, { name });
}
const takenBy = (name: string, a: string, b: string) =>
  duplicate(a === b ? `'${name}' is another word of '${a}'` : `'${name}' is added by '${a}' and by '${b}'`, name);

/** Whether a value counts: none (`null`, not a number, an empty cell) is selected by no comparison. */
const hasValue = (v: unknown): v is Placed['value'] =>
  (typeof v === 'number' && !Number.isNaN(v)) || (typeof v === 'string' && v !== '') || typeof v === 'boolean';

const Plain = ['chain', 'residue', 'atom'] as const;
const Auth = ['auth_asym_id', 'auth_seq_id', 'pdbx_PDB_ins_code', 'auth_atom_id'] as const;
const Label = ['label_asym_id', 'label_seq_id', 'label_atom_id'] as const;
const Entry = 'entry_id';
const Known = new Set<string>([...Plain, ...Auth, ...Label, Entry]);
const ResidueFields = [Entry, 'label_entity_id', 'label_asym_id', 'auth_asym_id', 'label_seq_id', 'auth_seq_id']
  .concat('pdbx_PDB_ins_code', 'label_comp_id')
  .join(', ');

/** The rows' places, all in one naming; of two rows for the same residue the last counts. */
function placedRows(word: ValuesWord): { naming: Naming; placed: readonly Placed[] } {
  const field = word.field_name ?? 'value';
  const last = new Map<string, Placed>();
  let naming: Naming | undefined;
  let used: string | undefined;
  word.values.forEach((row, i) => {
    const has = (keys: readonly string[]) => keys.some((k) => row?.[k] !== undefined);
    const at = `values[${i}]`;
    const forms = [
      has(Plain) && 'chain, residue',
      has(Auth) && 'auth_asym_id, auth_seq_id',
      has(Label) && 'label_asym_id, label_seq_id',
    ].filter((f): f is string => !!f);
    if (forms.length !== 1 || (used && forms[0] !== used))
      throw new Error(
        forms.length
          ? `${at} is written in ${[...new Set([...(used ? [used] : []), ...forms])].join(' and in ')}: one of them, in every row`
          : `${at} names no residue: { chain: 'A', residue: 45, ${field}: … }`,
      );
    used = forms[0];
    naming = has(Label) ? 'label' : 'auth';
    if (!(field in row))
      throw new Error(
        `${at} has no '${field}'${field === 'value' ? `: name the field, field_name: '${Object.keys(row).at(-1)}'` : ''}`,
      );
    const unknown = Object.keys(row).find((k) => k !== field && !Known.has(k));
    if (unknown)
      throw new Error(
        `${at} has '${unknown}', which is not read. A row has ${field}, ${Entry}, and ${Plain.join(', ')}; or MolViewSpec's ${[...Auth, ...Label].join(', ')}`,
      );
    const chain = row.chain ?? row.auth_asym_id ?? row.label_asym_id;
    const residue = /^(-?\d+)([A-Za-z]?)$/.exec(
      String(row.residue ?? row.auth_seq_id ?? row.label_seq_id ?? '').trim(),
    );
    if (!residue) throw new Error(`${at} needs a residue's number: 45, or '52A' with its insertion code`);
    const code = residue[2] || (row.pdbx_PDB_ins_code as string | undefined);
    const atom = row.atom ?? row.auth_atom_id ?? row.label_atom_id;
    const value = row[field];
    const entry = row[Entry];
    const place = {
      ...(entry === undefined ? {} : { entry: String(entry) }),
      ...(chain === undefined ? {} : { chain: String(chain) }),
      seq: Number(residue[1]),
      ...(code === undefined ? {} : { ins: code }),
      ...(atom === undefined ? {} : { atom: String(atom) }),
    };
    const key = [place.entry?.toUpperCase(), place.chain, place.seq, place.ins, place.atom].join('\0');
    last.delete(key);
    // what has no value still names its residue: a less precise row's does not reach it
    last.set(key, { ...place, value: (hasValue(value) ? value : undefined) as Placed['value'] });
  });
  return { naming: naming ?? 'auth', placed: [...last.values()] };
}

/** A function's values in a model, each residue asked once. */
function placedIn(model: Model, word: ValueWord): readonly Placed[] {
  const { atoms, residues, chains, residueAtomSegments, chainAtomSegments } = model.atomicHierarchy;
  const out: Placed[] = [];
  for (let r = 0; r < residueAtomSegments.count; r++) {
    const first = residueAtomSegments.offsets[r];
    const c = chainAtomSegments.index[first];
    const label = residues.label_seq_id.value(r as never);
    const residue: WordResidue = {
      entry_id: model.entryId,
      label_entity_id: chains.label_entity_id.value(c),
      label_asym_id: chains.label_asym_id.value(c),
      auth_asym_id: chains.auth_asym_id.value(c),
      label_seq_id: residues.label_seq_id.valueKind(r as never) === Column.ValueKinds.Present ? label : undefined,
      auth_seq_id: residues.auth_seq_id.value(r as never),
      pdbx_PDB_ins_code: residues.pdbx_PDB_ins_code.value(r as never),
      label_comp_id: atoms.label_comp_id.value(first),
    };
    const value = word.value(residue);
    if (typeof (value as { then?: unknown } | null | undefined)?.then === 'function')
      throw new Error(
        `'${word.name}' gives a Promise, and a value is read at once: get the values first, then add them as \`values\``,
      );
    if (!hasValue(value)) continue;
    out.push({
      chain: residue.label_asym_id,
      seq: residue.auth_seq_id,
      ins: residue.pdbx_PDB_ins_code,
      value,
    });
  }
  return out;
}

/** How precisely a row names its atoms: one that names more says it for them. */
const precision = (p: Placed) =>
  (p.atom === undefined ? 0 : 8) +
  (p.chain === undefined ? 0 : 4) +
  (p.ins === undefined ? 0 : 2) +
  (p.entry === undefined ? 0 : 1);

/**
 * The atoms of the places that hold, as MolQL. From the least precise rows to the most: what those of one precision
 * name and do not hold is taken out of what the less precise gave, and what they hold is added.
 */
function groups(naming: Naming, all: readonly Placed[], holds: (p: Placed) => boolean): Expression {
  const by = new Map<number, Placed[]>();
  for (const p of all) {
    const rows = by.get(precision(p));
    if (rows) rows.push(p);
    else by.set(precision(p), [p]);
  }
  let found: Expression | undefined;
  const seqs = new Set<number>();
  for (const [, rows] of [...by].sort(([a], [b]) => a - b)) {
    const held = rows.filter((p) => p.value !== undefined && holds(p));
    if (found) {
      const isHeld = new Set(held);
      const out = rows.filter((p) => !isHeld.has(p) && seqs.has(p.seq));
      if (out.length) found = MS.struct.modifier.exceptBy({ 0: found, by: atomsOf(naming, out) });
    }
    if (!held.length) continue;
    for (const p of held) seqs.add(p.seq);
    const own = atomsOf(naming, held);
    found = found ? MS.struct.combinator.merge([found, own]) : own;
  }
  return found ?? MS.struct.generator.empty();
}

/** The atoms the places name: a group a chain (and entry, atom name), its residues by their numbers. */
function atomsOf(naming: Naming, places: readonly Placed[]): Expression {
  const Asym = naming === 'auth' ? 'auth_asym_id' : 'label_asym_id';
  const Seq = naming === 'label' ? 'label_seq_id' : 'auth_seq_id';
  const Atom = naming === 'label' ? 'label_atom_id' : 'auth_atom_id';
  interface Group {
    readonly of: Placed;
    /** Any insertion code, and by code. */
    readonly any: Set<number>;
    readonly by: Map<string, Set<number>>;
  }
  const found = new Map<string, Group>();
  for (const p of places) {
    const key = [p.model, p.entry, p.chain, p.atom].map((x) => (x === undefined ? '' : `=${x}`)).join('\0');
    let g = found.get(key);
    if (!g) found.set(key, (g = { of: p, any: new Set(), by: new Map() }));
    if (p.ins === undefined) g.any.add(p.seq);
    else {
      let set = g.by.get(p.ins);
      if (!set) g.by.set(p.ins, (set = new Set()));
      set.add(p.seq);
    }
  }
  const seqIn = (set: ReadonlySet<number>) => oneOf([...set], MS.ammp(Seq));
  const parts = [...found.values()].map(({ of, any, by }) => {
    const residues: Expression[] = [];
    if (any.size) residues.push(seqIn(any));
    for (const [ins, set] of by)
      residues.push(MS.core.logic.and([seqIn(set), MS.core.rel.eq([MS.ammp('pdbx_PDB_ins_code'), ins])]));
    const entity: Expression[] = [];
    if (of.model !== undefined) entity.push(MS.core.rel.eq([MS.acp('modelIndex'), of.model]));
    if (of.entry !== undefined)
      entity.push(
        oneOf([...new Set([of.entry, of.entry.toUpperCase(), of.entry.toLowerCase()])], MS.acp('modelEntryId')),
      );
    return MS.struct.generator.atomGroups({
      ...(entity.length ? { 'entity-test': entity.length === 1 ? entity[0] : MS.core.logic.and(entity) } : {}),
      ...(of.chain === undefined ? {} : { 'chain-test': MS.core.rel.eq([MS.ammp(Asym), of.chain]) }),
      'residue-test': residues.length === 1 ? residues[0] : MS.core.logic.or(residues),
      ...(of.atom === undefined ? {} : { 'atom-test': MS.core.rel.eq([MS.ammp(Atom), of.atom]) }),
    });
  });
  return parts.length === 1 ? parts[0] : MS.struct.combinator.merge(parts);
}

const oneOf = (values: readonly (string | number)[], of: Expression): Expression =>
  values.length === 1 ? MS.core.rel.eq([of, values[0]]) : MS.core.set.has([MS.core.type.set(values as never), of]);
