/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPluginConfig } from '../config.js';
import { codedError } from '../reporting/errors.js';
import type { StructSceneModel } from '../models/scene.js';
import { type ParsedAddress, parseAddress } from './address.js';
import { keywordName } from './keywords.js';
import { MolScriptLanguage } from './molscript.js';
import { structuresNamed } from './place.js';
import { type NamedStructure, structuresCalled } from './where.js';
import type { QueryLanguage, QueryLanguageEntry, Ref, ScriptExpression, Target } from './types.js';
import { LanguageTitles } from './query-errors.js';

/** What the reader gives to what reads a target's text. */
export interface TextSource {
  /** The composed languages by id. */
  languages(): ReadonlyMap<string, QueryLanguageEntry>;
  isKeyword(name: string): boolean;
  /** Whether a word is added by this name. */
  isWord(name: string): boolean;
  readonly defaultLanguage: QueryLanguage;
  config(): StructPluginConfig['targets'];
  structures(): readonly NamedStructure[];
  scene(): StructSceneModel | undefined;
  /** The selection saved by exactly this name. */
  savedAs(name: string): Target | undefined;
  /** The selection saved by a name, as a text calls it. */
  namedTarget(name: string): Target | undefined;
  /** A residue's name as a loaded structure writes it. */
  residueName(name: string): string | undefined;
  addressExpression(text: string, parsed: ParsedAddress): ScriptExpression;
  notComposed(text: string, language: QueryLanguage): Error;
  query(text: string, language: QueryLanguage): Target;
  read(text: string): Target;
}

/** Text that is meant as MolScript, right or not: its symbols have dots (`(sel.atom.…`, `(structure-query.…`). */
const MolScriptHead = /^\(\s*(?!polymer\.)[a-z][\w-]*\.[\w-]+/;

/** `StructTargetReader.read`'s target of a trimmed text. */
export function readText(source: TextSource, t: string, options?: { language?: QueryLanguage }): Target {
  if (options?.language) return source.query(t, options.language);
  // `@<structure>: <target>`: the target in that structure only (a completion row per structure, EC-5)
  const within = /^@([^\s:]+):\s+(\S.*)$/s.exec(t);
  if (within) return { ...source.read(within[2]!), structures: refsOf(within[1]!, source.structures()) };
  // `<language>: <query>`: a query in a composed language (the menu's language control)
  const qualified = /^([a-z][a-z-]*):\s+(\S.*)$/is.exec(t);
  const language = qualified && languageId(source, qualified[1]!);
  if (language) return source.query(qualified![2]!, language);
  // a language that is known and not composed: said by its own name, not the default one's
  const absent = qualified?.[1]!.toLowerCase();
  if (absent && Object.hasOwn(LanguageTitles, absent))
    throw source.notComposed(qualified![2]!, absent as QueryLanguage);
  // `<structure>: <target>`, as the scene names it: `1CBS: A:45`, `#1: ligand` (plugin › Targets › Names of structures)
  const [, called, rest] = /^([^:]{1,80}):\s+(\S.*)$/s.exec(t) ?? [];
  const structures = called ? structuresCalled(called, source.structures()) : [];
  if (structures.length) return { ...source.read(rest!), structures };
  // (an entry's id begins no query of any language: one not loaded is said so)
  if (called && /^(?:\d[a-z\d]{3}|pdb_[a-z\d]{8})$/i.test(called)) structuresNamed(called, source.structures());
  // `#1` alone: all of it (in ChimeraX's own language that language's)
  if (/^#\d+(\.\d+)*$/.test(called ?? t) && source.config().defaultLanguage !== 'chimerax') {
    return { structures: structuresNamed(called ?? t, source.structures()), select: { all: true } };
  }
  const lower = t.toLowerCase();
  if (lower === 'selection') return { select: { selection: true } };
  if (lower === 'focus') return { select: { live: 'focus' } };
  if (lower === 'all' || lower === 'everything') return { select: { all: true } };
  if (t.startsWith('@')) return { select: { node: t.slice(1) } };
  const keyword = keywordName(t, (n) => source.isKeyword(n));
  // a word with a value reads as the query it is, never as a chain of its name
  const valued = !keyword && source.isWord(t) && source.defaultLanguage !== 'molscript';
  const address = !keyword && !valued && parseAddress(t, source.config().numbering);
  const plain: Target | undefined = keyword
    ? { select: { keyword } }
    : address
      ? { select: { address: t } }
      : undefined;
  const named = plain ? source.savedAs(t) : source.namedTarget(t);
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
  if (!keyword && isNode(source, t)) return { select: { node: t } };
  if (address) source.addressExpression(t, address);
  if (plain) return plain;
  // a parenthesis starts MolScript and a group of any other language: MolScript where it reads as such (its symbols)
  const configured = source.config().defaultLanguage;
  if (t.startsWith('(') && configured !== 'molscript') {
    if (MolScriptHead.test(t) || 'expression' in MolScriptLanguage.compile(t)) return source.query(t, 'molscript');
  }
  try {
    if (!source.languages().has(configured)) throw source.notComposed(t, configured);
    return source.query(t, configured);
  } catch (e) {
    // nothing else reads it: a residue's bare name, alone or in an address list, where a structure has one
    const names = parseAddress(t, source.config().numbering, (name) => source.residueName(name));
    if (names)
      return {
        select: { address: names.texts.join(', '), ...(/^label\s*:/i.test(t) ? { numbering: 'label' } : {}) },
      };
    throw e;
  }
}

/** Whether a text is a structure's or a component's ref (one as short as a chain's name is that name). */
function isNode(source: TextSource, text: string): boolean {
  const kind = text.length > 4 ? source.scene()?.get(text)?.kind : undefined;
  return kind === 'structure' || kind === 'component';
}

/** What a structure's name calls; one that is not there as it is (it may be gone: what resolves it says so). */
export function refsOf(name: string, structures: readonly NamedStructure[]): readonly Ref[] {
  const refs = structuresCalled(name, structures);
  return refs.length ? refs : [name];
}

/** A composed language's id for a name as typed (`PyMOL`, `mol-script`), if one is. */
function languageId(source: TextSource, name: string): QueryLanguage | undefined {
  const id = name.toLowerCase() === 'mol-script' ? 'molscript' : name.toLowerCase();
  return source.languages().has(id) ? (id as QueryLanguage) : undefined;
}
