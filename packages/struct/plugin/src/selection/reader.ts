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
import type { StructPluginConfig } from '../config.js';
import { codedError } from '../reporting/errors.js';
import type { StructSceneModel } from '../models/scene.js';
import { entitiesRowSelect } from '../models/scene-facts.js';
import type { StructFeature } from '../spec.js';
import { componentTargetOf } from '../features/component/target.js';
import { compileParsedAddress, parseAddress } from './address.js';
import { BuiltInKeywords, keywordName } from './keywords.js';
import { MolScriptLanguage } from './molscript.js';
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
  named?(name: string): Target | undefined;
}

/** A target resolved to the engine's atoms, per structure (internal: the features' form). */
export interface LociResolution {
  readonly target: Target;
  readonly key: string;
  readonly rule: ResolvedTarget['rule'];
  /** Each structure in scope with its atoms (empty ones too). */
  readonly loci: ReadonlyMap<Ref, StructureElement.Loci>;
}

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
}

export class StructTargetReader implements TargetReader {
  readonly keywords: readonly TargetKeyword[];
  readonly languages: readonly QueryLanguageEntry[];
  readonly #keywords = new Map<string, TargetKeyword>();
  readonly #languages = new Map<string, QueryLanguageEntry>();
  /** Resolved atoms by `<key>@<structure version>`, least recently used first. */
  readonly #cache = new Map<string, StructureElement.Loci>();
  /** Compiled queries by language and text. */
  readonly #compiled = new Map<string, ScriptExpression>();
  readonly #options: TargetReaderOptions;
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
    this.keywords = [...this.#keywords.values()];
    this.languages = [...this.#languages.values()];
  }

  get #config() {
    return this.#options.config.targets;
  }

  /** The language of query text that names none: the configured one where composed, else MolScript. */
  get defaultLanguage(): QueryLanguage {
    const id = this.#config.defaultLanguage;
    return this.#languages.has(id) ? id : 'molscript';
  }

  // --- reading -------------------------------------------------------------------------------------------------------

  read(text: string, options?: { language?: QueryLanguage }): Target {
    const t = text.trim();
    if (!t) throw codedError('struct.target.unreadable', 'Nothing to read: give a target');
    if (options?.language) return this.#query(t, options.language);
    // `@<structure>: <target>`: the target in that structure only (a completion row per structure, EC-5)
    const within = /^@([^\s:]+):\s+(\S.*)$/s.exec(t);
    if (within) return { ...this.read(within[2]!), structures: [within[1]!] };
    // `<language>: <query>`: a query in a composed language (the menu's language control)
    const qualified = /^([a-z][a-z-]*):\s+(\S.*)$/is.exec(t);
    const language = qualified && this.#languageId(qualified[1]!);
    if (language) return this.#query(qualified![2]!, language);
    const lower = t.toLowerCase();
    if (lower === 'selection') return { select: { selection: true } };
    if (lower === 'focus') return { select: { live: 'focus' } };
    if (lower === 'all' || lower === 'everything') return { select: { all: true } };
    if (t.startsWith('@')) return { select: { node: t.slice(1) } };
    const keyword = keywordName(t, (n) => this.#keywords.has(n));
    const address = !keyword && parseAddress(t, this.#config.numbering);
    const plain: Target | undefined = keyword
      ? { select: { keyword } }
      : address
        ? { select: { address: t } }
        : undefined;
    const named = this.#live.named?.(t);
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
    if (plain) return plain;
    if (t.startsWith('(')) return this.#query(t, 'molscript');
    return this.#query(t, this.defaultLanguage);
  }

  /** A composed language's id for a name as typed (`PyMOL`, `mol-script`), if one is. */
  #languageId(name: string): QueryLanguage | undefined {
    const id = name.toLowerCase() === 'mol-script' ? 'molscript' : name.toLowerCase();
    return this.#languages.has(id) ? (id as QueryLanguage) : undefined;
  }

  /** A target param's value: text read, a `Target` as given. */
  readInput(input: TargetInput): Target {
    return typeof input === 'string' ? this.read(input) : input;
  }

  #query(text: string, language: QueryLanguage): Target {
    this.compileQuery(text, language);
    return { select: { query: text, language: language === 'mol-script' ? 'molscript' : language } };
  }

  /** Query text compiled (never run): an unknown language or a broken query is `invalid`, with its offset. */
  compileQuery(text: string, language: QueryLanguage): ScriptExpression {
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
    const memo = `${id}\u0000${text}`;
    const hit = this.#compiled.get(memo);
    if (hit) return hit;
    let named = false;
    const r = entry.compile(text, {
      resolveName: (name) => {
        named = true;
        return this.#namedExpression(name);
      },
    });
    if ('expression' in r) {
      if (!named) {
        this.#compiled.set(memo, r.expression);
        if (this.#compiled.size > this.#config.cache.size) this.#compiled.delete(this.#compiled.keys().next().value!);
      }
      return r.expression;
    }
    const at = r.offset === undefined ? '' : ` at ${r.offset + 1}`;
    throw codedError('struct.target.invalid-query', `${entry.title} query${at}: ${r.error}`, r.error, undefined, {
      language: id,
      text,
      ...(r.offset === undefined ? {} : { offset: r.offset }),
    });
  }

  #namedExpression(name: string): ScriptExpression | undefined {
    const t = this.#live.named?.(name);
    return t ? this.compile(t.select) : undefined;
  }

  // --- normal form ---------------------------------------------------------------------------------------------------

  /**
   * An address as a MolScript expression (what a component's engine cell holds). Live forms (`selection`, `live`) are
   * replaced by `snapshot` first; a node by its component's target.
   */
  compile(address: Address): ScriptExpression {
    if ('all' in address) return MS.struct.generator.all() as ScriptExpression;
    if ('keyword' in address) {
      const k = this.#keywords.get(address.keyword.toLowerCase());
      if (!k) throw codedError('struct.target.unknown-keyword', `No keyword '${address.keyword}'`);
      if (k.ofSelection)
        throw codedError('struct.target.unreadable', 'A live target is read at run time, not compiled');
      return k.expression;
    }
    if ('address' in address) {
      const parsed = parseAddress(address.address, address.numbering ?? this.#config.numbering);
      if (!parsed) throw codedError('struct.target.unreadable', `'${address.address}' is not an address`);
      return compileParsedAddress(parsed);
    }
    if ('query' in address) return this.compileQuery(address.query, address.language);
    if ('expression' in address) return address.expression;
    if ('bundle' in address) return StructureElement.Bundle.toExpression(address.bundle) as ScriptExpression;
    if ('node' in address) {
      const t = this.#nodeTarget(address.node);
      return t === 'structure' ? this.compile({ all: true }) : this.compile(t.select);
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
    const live = this.#live;
    // the structures the live parts were read in: a node's, the selection's own; undefined once one is unbounded
    let within: Ref[] | undefined = [];
    const keep = (refs: readonly Ref[] | 'current' | undefined) => {
      if (!within) return;
      if (!Array.isArray(refs)) within = undefined;
      else for (const r of refs) if (!within.includes(r)) within.push(r);
    };
    const fix = (a: Address): Address => {
      if ('selection' in a || ('live' in a && a.live === 'selection')) {
        const t = live.selectionTarget?.();
        if (!t || isNothing(t.select))
          throw codedError('struct.selection.empty', live.selectionNoAtoms?.() ?? 'Select something first');
        keep(t.structures);
        return t.select;
      }
      if ('live' in a) {
        const t = live.focusTarget?.();
        if (!t) throw codedError('struct.focus.none', 'Nothing is focused');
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
      // so a structure's query never holds another's atoms (several: `snapshotPer`, one target each)
      const k = this.#liveKeyword(a);
      if (k) {
        const ref = this.#liveScope(target);
        keep([ref]);
        const loci = live.selectionLoci?.(ref);
        const current =
          loci && !StructureElement.Loci.isEmpty(loci)
            ? (StructureElement.Loci.toExpression(loci) as ScriptExpression)
            : (MS.struct.generator.empty() as ScriptExpression);
        return { expression: withCurrent(k.expression, current) };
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
    return { ...(structures ? { structures } : {}), select };
  }

  /**
   * The target as a query (plugin › Themes › Layers: a layer holds a query, never atoms): its live parts read now
   * (`snapshot`); exact atoms (a bundle: a pick's, `scene.pick`) written per structure as their element-level
   * expression (the engine's loci → expression), as the live selection's parts are. `per`: each structure's own query,
   * so one structure's atoms never select another's.
   */
  asQuery(target: Target): { target: Target; structures?: readonly Ref[]; per?: ReadonlyMap<Ref, Target> } {
    const each = this.snapshotPer(target);
    if (each) {
      const structures = [...each.keys()];
      return { target: each.get(structures[0])!, structures, per: each };
    }
    const held = this.snapshot(target);
    if (!holdsAtoms(held.select)) return { target: held };
    const per = new Map<Ref, Target>();
    for (const [ref, loci] of this.resolveLoci(held).loci) {
      if (StructureElement.Loci.isEmpty(loci)) continue;
      per.set(ref, { select: { expression: StructureElement.Loci.toExpression(loci) as ScriptExpression } });
    }
    if (per.size === 0) throw codedError('struct.target.not-found', 'The target selects nothing');
    const structures = [...per.keys()];
    return { target: per.get(structures[0])!, structures, per };
  }

  /**
   * A target holding a keyword of the selection whose selection is in several structures (and that names none): one
   * stored target per structure, each over that structure's selection (`snapshot` of it); undefined otherwise.
   */
  snapshotPer(target: Target): ReadonlyMap<Ref, Target> | undefined {
    if (target.structures || !this.#holdsLiveKeyword(target.select)) return undefined;
    const structures = this.#selectionStructures();
    if (structures.length < 2) return undefined;
    const per = new Map<Ref, Target>();
    for (const ref of structures) per.set(ref, this.snapshot({ structures: [ref], select: target.select }));
    return per;
  }

  /** The structures the live selection is in. */
  #selectionStructures(): readonly Ref[] {
    const t = this.#live.selectionTarget?.();
    if (!t || isNothing(t.select))
      throw codedError('struct.selection.empty', this.#live.selectionNoAtoms?.() ?? 'Select something first');
    return Array.isArray(t.structures) ? t.structures : [];
  }

  /** The one structure a keyword of the selection is stored for: the target's, else the selection's only one. */
  #liveScope(target: Target): Ref {
    const named = Array.isArray(target.structures) ? (target.structures as readonly Ref[]) : undefined;
    const structures = named ?? this.#selectionStructures();
    if (structures.length === 1) return structures[0];
    throw codedError(
      'struct.target.ambiguous',
      `It reads the selection in ${structures.length} structures: name one`,
      undefined,
      undefined,
      { structures, allowed: structures },
    );
  }

  #holdsLiveKeyword(a: Address): boolean {
    if (this.#liveKeyword(a)) return true;
    if ('combine' in a) return a.of.some((p) => this.#holdsLiveKeyword(p));
    if ('around' in a) return this.#holdsLiveKeyword(a.around);
    return false;
  }

  normalize(target: Target): Target {
    return { ...(target.structures ? { structures: target.structures } : {}), select: this.#normal(target.select) };
  }

  #normal(a: Address): Address {
    if ('selection' in a || 'live' in a || 'node' in a) return a;
    if ('bundle' in a || this.#liveKeyword(a)) return a;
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
      throw codedError('struct.scene.not-found', `No structure or component '${target.select.node}'`);
    }
    const { refs, rule } = scene.resolveStructures(nodeStructure ? [nodeStructure] : named);
    if (refs.length === 0) throw codedError('struct.target.no-structure', 'No structure to apply it to');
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
    if ('bundle' in a) {
      if (a.structureHash !== undefined && a.structureHash !== structureHash(structure)) return none();
      if (a.bundle.hash !== -1 && a.bundle.hash !== structure.hashCode) return none();
      return StructureElement.Bundle.toLoci(a.bundle, structure);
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
    const k = `${key ?? stableKey(this.#normal(a))}@${versionOf(structure)}`;
    const hit = this.#cache.get(k);
    if (hit) {
      this.#cache.delete(k);
      this.#cache.set(k, hit);
      return hit;
    }
    const expression = 'expression' in a ? a.expression : this.compile(a);
    const selection = Script.getStructureSelection(expression as never, structure);
    const loci = StructureSelection.toLociWithSourceUnits(selection);
    // what reads a property attached later (`prepare`) is not kept: the structure's version does not move with it
    if (this.#needsProperty(a)) return loci;
    this.#cache.set(k, loci);
    if (this.#cache.size > this.#config.cache.size) this.#cache.delete(this.#cache.keys().next().value!);
    return loci;
  }

  #nodeTarget(ref: Ref): Target | 'structure' {
    const scene = this.#options.scene();
    const node = scene?.get(ref);
    if (node?.kind === 'structure') return 'structure';
    // an Entities row (an entity, a chain, a residue): its atoms by its ids (plugin › Scene › Entities)
    const row = !node && scene?.structureOf(ref) !== undefined ? entitiesRowSelect(ref) : undefined;
    if (row) return { structures: [scene!.structureOf(ref)!], select: row };
    const t = node?.kind === 'component' ? componentTargetOf(this.#options.engine, ref) : undefined;
    if (!t) throw codedError('struct.scene.not-found', `No structure or component '${ref}'`);
    return t;
  }

  /**
   * What the target's keywords read attached to each structure in scope first (v5's `ensureCustomProperties`: `helix`
   * and `sheet` the computed secondary structure), awaited by a command's run before it resolves; resolution itself is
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
    if ('combine' in a) return a.of.some((p) => this.#needsProperty(p));
    if ('around' in a) return this.#needsProperty(a.around);
    return false;
  }

  /** The registry's keyword of the selection this address names, if it is one. */
  #liveKeyword(a: Address): TargetKeyword | undefined {
    if (!('keyword' in a)) return undefined;
    const k = this.#keywords.get(a.keyword.toLowerCase());
    return k?.ofSelection ? k : undefined;
  }

  #hasLive(a: Address): boolean {
    if (this.#liveKeyword(a)) return true;
    if ('combine' in a) return a.of.some((p) => this.#hasLive(p));
    if ('around' in a) return this.#hasLive(a.around);
    return hasLive(a);
  }

  /** How many resolved targets are kept (for tests and the measurements). */
  get cached(): number {
    return this.#cache.size;
  }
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
  if ('combine' in a) return a.of.some(holdsAtoms);
  if ('around' in a) return holdsAtoms(a.around);
  return false;
}

function isNothing(a: Address): boolean {
  return 'combine' in a && a.combine === 'union' && a.of.length === 0;
}
