/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { StructPluginConfig } from '../config.js';
import { printAddress } from './address.js';
import type { QueryLanguage, QueryLanguageEntry, Target, TargetInput } from './types.js';
import { hasLive, holdsAtoms, sameRefs } from './address-forms.js';
import type { LociResolution } from './reader-types.js';

/** An address list no longer than this is written (`addressOf`): past it nobody reads it. */
const PrintedRanges = 16;

/** What the reader gives to what writes a target as text. */
export interface PrintSource {
  readonly defaultLanguage: QueryLanguage;
  language(id: QueryLanguage): QueryLanguageEntry | undefined;
  /** The structures a query's text is read in. */
  structuresOfQuery(query: string, language: QueryLanguage): Target['structures'];
  print(target: Target): string | undefined;
  readInput(input: TargetInput): Target;
  resolveLoci(input: TargetInput): LociResolution;
  numbering(): StructPluginConfig['targets']['numbering'];
}

/** `StructTargetReader.print`: the target as text that reads back to it. */
export function printTarget(source: PrintSource, target: Target): string | undefined {
  // a text that names its structures by their numbers says them itself, while it reads back to them
  if (Array.isArray(target.structures) && 'query' in target.select && isOfNumbered(source, target))
    return source.print({ select: target.select });
  // in one structure: `@<ref>: <target>`, read back by `read`
  if (Array.isArray(target.structures) && target.structures.length === 1) {
    const inner = source.print({ select: target.select });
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
    if (a.language === source.defaultLanguage) return a.query;
    if (a.language === 'molscript' && a.query.startsWith('(')) return a.query;
    return `${a.language}: ${a.query}`;
  }
  return undefined;
}

function isOfNumbered(source: PrintSource, { structures, select }: Target): boolean {
  const { query, language = source.defaultLanguage } = select as { query: string; language?: QueryLanguage };
  if (source.language(language)?.perStructure?.(query) !== 'numbers') return false;
  try {
    return sameRefs(source.structuresOfQuery(query, language), structures);
  } catch {
    return false;
  }
}

/** `StructTargetReader.addressOf`: the shortest text that reads back to the target's atoms. */
export function targetAddress(source: PrintSource, input: TargetInput): string | undefined {
  const target = source.readInput(input);
  const { select } = target;
  const atoms = source.resolveLoci(target).loci;
  const parts = [...atoms].filter(([, l]) => !StructureElement.Loci.isEmpty(l));
  if (parts.length === 0) return undefined;
  const reads = (text: string) => {
    try {
      const back = source.resolveLoci(text).loci;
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
  if (!holdsAtoms(select) && !hasLive(select)) texts.push(source.print({ select }));
  if (parts.length === 1)
    for (const numbering of [source.numbering(), 'label'] as const)
      for (const copies of [false, true]) {
        const text = printAddress(parts[0][1], PrintedRanges, { numbering, copies });
        if (text) texts.push(numbering === source.numbering() ? text : `label:${text}`);
      }
  const named = (t: string) => `@${parts[0][0]}: ${t}`;
  for (const t of texts) if (t && reads(t)) return t;
  if (parts.length === 1) for (const t of texts) if (t && reads(named(t))) return named(t);
  return undefined;
}
