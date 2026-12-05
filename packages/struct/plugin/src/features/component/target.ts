/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A component holds a target, never atoms (plugin › Scene › Components): the target is compiled into the engine's
// component params (a static keyword, a script, an expression, a bundle), so the engine re-resolves it when the
// structure changes (an assembly, a model). The target itself is kept on the cell (`struct:target:` tag) for its
// text and its combinations; params alone give it back too.

import { all } from '@molstar/plugin/state/queries/structure/basic';
import { nonStandardPolymer } from '@molstar/plugin/state/queries/structure/residue';
import {
  branched,
  coarse,
  ion,
  ligand,
  lipid,
  nucleic,
  polymer,
  protein,
  water,
} from '@molstar/plugin/state/queries/structure/type';
import { StaticStructureComponentTypes } from '@molstar/plugin/state/helpers/structure-component';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { StructureSelection } from '@molstar/model/model/structure/query';
import { Script } from '@molstar/model/script/script';
import { codedError } from '../../reporting/errors.js';
import { InternalTagPrefix } from '../../models/scene.js';
import type { Ref } from '../../models/scene-types.js';
import type { Address, ScriptExpression, Target, TargetInput } from '../../selection/types.js';
import type { PluginContext } from '@molstar/plugin/context';
import { StructureComponent } from '@molstar/plugin/state/transforms/structure/selection';

export type { Address, ScriptExpression, Target, TargetInput } from '../../selection/types.js';

/** The engine's component `type` param. */
export type ComponentType =
  | { name: 'static'; params: string }
  | { name: 'expression'; params: ScriptExpression }
  | { name: 'bundle'; params: StructureElement.Bundle }
  | { name: 'script'; params: { language: string; expression: string } };

const TargetTag = `${InternalTagPrefix}target:`;

/** Keywords and their engine names ('ions' reads as the engine's 'ion'). */
const KeywordAliases: Readonly<Record<string, string>> = {
  ions: 'ion',
  ligands: 'ligand',
  nonstandard: 'non-standard',
};
const StaticKeywords = new Set<string>(StaticStructureComponentTypes);

/** Each static keyword's query, for combinations (the engine's selection queries). */
const Queries: Readonly<Record<string, { readonly expression: unknown } | undefined>> = {
  all,
  polymer,
  protein,
  nucleic,
  water,
  ion,
  lipid,
  branched,
  ligand,
  coarse,
  'non-standard': nonStandardPolymer,
};

/**
 * A target's text forms a component reads without the target reader: a keyword, `all`, `@<node>`, a MolScript query
 * (`(sel.atom…)`). Other text (addresses, other languages) is the target reader's (`read`).
 */
export function readTarget(input: TargetInput, read?: (text: string) => Target): Target {
  if (typeof input !== 'string') return input;
  const text = input.trim();
  if (text === 'all') return { select: { all: true } };
  if (text.startsWith('@')) return { select: { node: text.slice(1) } };
  const keyword = KeywordAliases[text] ?? text;
  if (StaticKeywords.has(keyword)) return { select: { keyword } };
  // with the target reader, a query is compiled when read (a broken one is never run)
  if (read) return read(text);
  if (text.startsWith('(')) return { select: { query: text, language: 'molscript' } };
  throw codedError('struct.target.unreadable', `'${text}' is not a keyword, a node or a MolScript query`);
}

/**
 * Compiles an address into the engine's component type; `nodeTarget` gives a component node's own target, `structure`
 * for a structure node, undefined for anything else (`struct.scene.not-found`).
 */
export function compileAddress(
  address: Address,
  nodeTarget: (ref: Ref) => Target | 'structure' | undefined,
  other?: (address: Address) => ScriptExpression,
): ComponentType {
  if ('all' in address) return { name: 'static', params: 'all' };
  if ('keyword' in address) {
    const k = KeywordAliases[address.keyword] ?? address.keyword;
    if (StaticKeywords.has(k)) return { name: 'static', params: k };
    if (other) return { name: 'expression', params: other(address) };
    throw codedError('struct.target.unknown-keyword', `No keyword '${address.keyword}'`);
  }
  if ('query' in address) {
    const language = address.language === 'molscript' ? 'mol-script' : address.language;
    // MolScript the engine reads itself; another language is the target reader's (the engine registers none)
    if (language !== 'mol-script' && other) return { name: 'expression', params: other(address) };
    return { name: 'script', params: { language, expression: address.query } };
  }
  if ('expression' in address) return { name: 'expression', params: address.expression };
  if ('bundle' in address) return { name: 'bundle', params: address.bundle };
  if ('node' in address) {
    // a structure node is all of it; a component node its target; anything else is not a node a target can name
    const t = nodeTarget(address.node);
    if (t === 'structure') return { name: 'static', params: 'all' };
    if (!t) throw codedError('struct.scene.not-found', `No structure or component '${address.node}'`);
    return compileAddress(t.select, nodeTarget, other);
  }
  if ('combine' in address) {
    const parts = address.of.map((a) => toExpression(compileAddress(a, nodeTarget, other)));
    return { name: 'expression', params: combine(address.combine, parts) };
  }
  // an address, around: the target reader's (live forms are read into atoms before a component holds them)
  if (other) return { name: 'expression', params: other(address) };
  throw codedError('struct.target.unreadable', 'This target needs the target reader');
}

/** A component type as a MolScript expression (for combinations). */
export function toExpression(type: ComponentType): ScriptExpression {
  switch (type.name) {
    case 'expression':
      return type.params;
    case 'static': {
      const q = Queries[type.params];
      if (!q) throw codedError('struct.target.cannot-combine', `'${type.params}' cannot be combined`);
      return q.expression as ScriptExpression;
    }
    case 'bundle':
      return StructureElement.Bundle.toExpression(type.params) as ScriptExpression;
    case 'script':
      return Script.toExpression(type.params as Script) as ScriptExpression;
  }
}

function combine(op: 'union' | 'intersect' | 'subtract', parts: readonly ScriptExpression[]): ScriptExpression {
  if (op === 'union') return apply('structure-query.combinator.merge', [...parts]);
  const by = op === 'intersect' ? 'structure-query.modifier.intersect-by' : 'structure-query.modifier.except-by';
  let e = parts[0];
  for (let i = 1; i < parts.length; i++) e = apply(by, { 0: e, by: parts[i] });
  return e;
}

function apply(name: string, args: unknown): ScriptExpression {
  return { head: { name }, args };
}

/** The target a component's params give back (when its cell carries no target tag). */
export function targetOfType(type: ComponentType): Target {
  switch (type.name) {
    case 'static':
      return { select: type.params === 'all' ? { all: true } : { keyword: type.params } };
    case 'script':
      return { select: { query: type.params.expression, language: type.params.language } };
    case 'expression':
      return { select: { expression: type.params } };
    case 'bundle':
      return { select: { bundle: type.params } };
  }
}

/** The canonical key of a compiled target: two components of one structure with one key are the same (F-COMP-1). */
export function componentKey(type: ComponentType): string {
  if (type.name === 'bundle') return `bundle:${bundleKey(type.params)}`;
  return `${type.name}:${JSON.stringify(type.params)}`;
}

function bundleKey(b: StructureElement.Bundle) {
  return `${b.hash}:${JSON.stringify(b.elements, (_, v) => (ArrayBuffer.isView(v) ? Array.from(v as Int32Array) : v))}`;
}

/** A component node's target: its tag, else what its params give back; undefined for any other cell. */
export function componentTargetOf(engine: PluginContext, ref: Ref): Target | undefined {
  const cell = engine.state.data.cells.get(ref);
  if (!cell || cell.transform.transformer !== StructureComponent) return undefined;
  return targetFromTags(cell.transform.tags) ?? targetOfType((cell.transform.params as { type: ComponentType }).type);
}

/** The tag that keeps a target on its cell. */
export function targetTag(target: Target): string | undefined {
  if ('bundle' in target.select) return undefined;
  try {
    return `${TargetTag}${JSON.stringify({ select: target.select })}`;
  } catch {
    return undefined;
  }
}

/** A target kept on a cell's tags, if any. */
export function targetFromTags(tags: readonly string[] | undefined): Target | undefined {
  const tag = tags?.find((t) => t.startsWith(TargetTag));
  if (!tag) return undefined;
  try {
    return JSON.parse(tag.slice(TargetTag.length)) as Target;
  } catch {
    return undefined;
  }
}

export function withoutTargetTag(tags: readonly string[] | undefined): string[] {
  return (tags ?? []).filter((t) => !t.startsWith(TargetTag));
}

/** The atoms a compiled target selects in `structure` (for the camera and counts). */
export function lociOf(type: ComponentType, structure: Structure): StructureElement.Loci {
  if (type.name === 'bundle') return StructureElement.Bundle.toLoci(type.params, structure);
  const selection = Script.getStructureSelection(toExpression(type) as never, structure);
  return StructureSelection.toLociWithSourceUnits(selection);
}
