/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Addresses (plugin › Targets › Resolution): `A`, `A:12-40`, `A:12-40.CA`, `A:12A` (an insertion code), `2` (an
// entity; after a chain's residues, `A:12, 15`, that chain's residue), one copy of an assembly's chain (`A (ASM-2):12`, as the words say it), a list (`A:12, B:30-35`), read permissively (`A/120`, `A 120-130`, a trailing
// comma, the long dash the rows show: `A 120–130`), a residue's bare name where one is looked up (`HEM`); author numbering
// unless `label:` or `numbering: 'label'`. Compiled to a MolScript expression; a selection printed back in the same
// numbering.

import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import type { Expression } from '@molstar/struct-query-language/language/expression';
import { residueRangeTest, type ResidueNumber } from '@molstar/struct-query-language/language/residue-range';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { StructureProperties as P } from '@molstar/model/model/structure/structure/properties';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import type { ScriptExpression } from './types.js';
import { isCopy } from './words.js';

type Numbering = 'auth' | 'label';

/** One item of an address list. */
export type AddressItem =
  | { readonly entity: string }
  /** Every residue of a name (`HEM`). */
  | { readonly residueName: string }
  | {
      readonly chain: string;
      /** The copy, by its operator (`ASM-2`); none: every copy. */
      readonly copy?: string;
      readonly from?: ResidueNumber;
      readonly to?: ResidueNumber;
      readonly atom?: string;
    };

export interface ParsedAddress {
  readonly numbering: Numbering;
  readonly items: readonly AddressItem[];
  /** Each item as text that reads alone: `B:120, 248` is `B:120` and `B:248`. */
  readonly texts: readonly string[];
}

const Entity = /^\d+$/;
/** A residue or a range, and an atom, with no chain: one's of the chain whose residues come before it in the list. */
const Residues = /^-?\d+[A-Za-z]?(?:\s*[-–—]\s*-?\d+[A-Za-z]?)?(?:\.[A-Za-z0-9_'"*]+)?$/;
// a chain, its copy in parentheses, then residues after `:`, `/` or a space, then an atom after `.`
const Item =
  /^([A-Za-z0-9_]+)(?:\s*\(([^()\s]+)\))?(?:(\s*[:/]\s*|\s+)(-?\d+)([A-Za-z]?)(?:\s*[-–—]\s*(-?\d+)([A-Za-z]?))?)?(?:\.([A-Za-z0-9_'"*]+))?$/;
/** A chain before a space or an atom: capitals and digits (`A`, `AA`, `B1`); a lowercase word is a query's. */
const BareChain = /^[A-Z0-9]{1,4}$/;
/** A chain alone: one capital (`HOH`, `REA`, `CA`, `1CBS` are names a query reads, never chains). */
const LoneChain = /^[A-Z]$/;
/** The query languages' words before a number (PyMOL, VMD, Jmol): `resi 12` is a query, never chain `resi`. */
const Reserved = new Set([
  'resi',
  'resid',
  'resn',
  'resname',
  'residue',
  'id',
  'index',
  'serial',
  'b',
  'q',
  'name',
  'elem',
  'element',
  'chain',
  'segi',
  'segid',
  'segname',
  'alt',
  'altloc',
  'ss',
  'model',
  'state',
  'within',
  'around',
  'expand',
  'byres',
  'not',
  'and',
  'or',
  'all',
  'none',
  'protein',
  'nucleic',
  'water',
  'x',
  'y',
  'z',
  'beta',
  'occupancy',
  'mass',
  'charge',
  'radius',
  'fragment',
  'pdbtwo',
  'within',
  'same',
  'atomno',
  'resno',
  'group',
  'formal_charge',
]);

/** A residue's name alone, as an address stores it. */
const ResidueName = /^[A-Za-z0-9]{1,5}$/;
/** Any residue's name: a stored address, whose names were looked up when it was typed. */
export const AnyResidueName = (name: string): string | undefined => name;

/**
 * The address text parsed, or undefined when it does not read as an address (a query's text). `residueName` gives a
 * bare residue name as the structures write it, undefined for one they have not; without it a name is a query's.
 */
export function parseAddress(
  text: string,
  numbering: Numbering = 'auth',
  residueName?: (name: string) => string | undefined,
): ParsedAddress | undefined {
  let body = text.trim();
  const prefix = /^label\s*:/i.exec(body);
  if (prefix) {
    numbering = 'label';
    body = body.slice(prefix[0].length);
  }
  const items: AddressItem[] = [];
  const texts: string[] = [];
  for (const raw of body.split(',')) {
    let part = raw.trim();
    if (!part) continue;
    const before = items.at(-1);
    if (before && 'from' in before && Residues.test(part))
      part = `${before.chain}${before.copy ? ` (${before.copy})` : ''}:${part}`;
    texts.push(part);
    if (Entity.test(part)) {
      items.push({ entity: part });
      continue;
    }
    const named = !LoneChain.test(part) && ResidueName.test(part) ? residueName?.(part) : undefined;
    if (named !== undefined) {
      items.push({ residueName: named });
      texts[texts.length - 1] = named;
      continue;
    }
    const m = Item.exec(part);
    if (!m) return undefined;
    const [, chain, copy, separator, fromSeq, fromIns, toSeq, toIns, atom] = m;
    if (Reserved.has(chain.toLowerCase()) && !BareChain.test(chain)) return undefined;
    if (fromSeq === undefined && atom === undefined && !(copy ? BareChain : LoneChain).test(chain)) return undefined;
    // a space or an atom only after a chain-shaped word: `resi 12`, `b 50`, `index 10` are queries
    if ((fromSeq === undefined || !/[:/]/.test(separator ?? '')) && !BareChain.test(chain)) return undefined;
    const from = fromSeq === undefined ? undefined : { seq: +fromSeq, ins: fromIns ?? '' };
    const to = toSeq === undefined ? from : { seq: +toSeq, ins: toIns ?? '' };
    items.push({ chain, ...(copy ? { copy } : {}), ...(from ? { from, to } : {}), ...(atom ? { atom } : {}) });
  }
  return items.length ? { numbering, items, texts } : undefined;
}

/** The parsed address as a MolScript expression: the union of its items. */
export function compileParsedAddress(parsed: ParsedAddress): ScriptExpression {
  const auth = parsed.numbering === 'auth';
  const groups = parsed.items.map((item) => {
    if ('entity' in item) {
      return MS.struct.generator.atomGroups({
        'entity-test': MS.core.rel.eq([MS.ammp('label_entity_id'), item.entity]),
      });
    }
    if ('residueName' in item) {
      return MS.struct.generator.atomGroups({
        'residue-test': MS.core.rel.eq([MS.ammp('label_comp_id'), item.residueName]),
      });
    }
    const chain = MS.core.rel.eq([MS.ammp(auth ? 'auth_asym_id' : 'label_asym_id'), item.chain]);
    const args: Record<string, Expression> = {
      'chain-test': item.copy ? MS.core.logic.and([chain, MS.core.rel.eq([MS.acp('instanceId'), item.copy])]) : chain,
    };
    if (item.from && item.to) args['residue-test'] = residueRangeTest(item.from, item.to, auth);
    if (item.atom) args['atom-test'] = MS.core.rel.eq([MS.ammp(auth ? 'auth_atom_id' : 'label_atom_id'), item.atom]);
    return MS.struct.generator.atomGroups(args);
  });
  return (groups.length === 1 ? groups[0] : MS.struct.combinator.merge(groups)) as ScriptExpression;
}

export interface PrintAddressOptions {
  /** Whose chains and numbers (default the author's); the sequence's has none for a residue of no polymer. */
  readonly numbering?: Numbering;
  /** An assembly's or a symmetry's copy names its operator (`A (ASM-2):12`). */
  readonly copies?: boolean;
}

/**
 * A structure's atoms printed as an address list, in author numbering by default: whole residues as ranges, partial
 * ones by atom name. Undefined past `maxRanges` items or for coarse units (the caller writes a bundle then); the caller checks the
 * round trip (a chain id in two units, a number shared with a hetero residue).
 */
export function printAddress(
  loci: StructureElement.Loci,
  maxRanges: number,
  { numbering = 'auth', copies = false }: PrintAddressOptions = {},
): string | undefined {
  const label = numbering === 'label';
  const items: string[] = [];
  const l = StructureElement.Location.create(loci.structure);
  for (const { unit, indices } of loci.elements) {
    if (!Unit.isAtomic(unit)) return undefined;
    l.unit = unit;
    const copy = copies && isCopy(loci.structure, unit) ? ` (${unit.conformation.operator.instanceId})` : '';
    const { offsets } = unit.model.atomicHierarchy.residueAtomSegments;
    const { residueIndex } = unit;
    let run: { chain: string; from: string; to: string; last: number } | undefined;
    const flush = () => {
      if (!run) return;
      items.push(run.from === run.to ? `${run.chain}:${run.from}` : `${run.chain}:${run.from}-${run.to}`);
      run = undefined;
    };
    const n = OrderedSet.size(indices);
    for (let i = 0; i < n; ) {
      const element = unit.elements[OrderedSet.getAt(indices, i)];
      const ri = residueIndex[element];
      let j = i + 1;
      while (j < n && residueIndex[unit.elements[OrderedSet.getAt(indices, j)]] === ri) j++;
      l.element = element;
      const chain = `${(label ? P.chain.label_asym_id : P.chain.auth_asym_id)(l)}${copy}`;
      const place = label ? P.residue.label_seq_id(l) : P.residue.auth_seq_id(l);
      if (label && !place) return undefined;
      const number = `${place}${label ? '' : P.residue.pdbx_PDB_ins_code(l)}`;
      if (j - i === offsets[ri + 1] - offsets[ri]) {
        if (run && run.chain === chain && run.last === ri - 1) {
          run.to = number;
          run.last = ri;
        } else {
          flush();
          run = { chain, from: number, to: number, last: ri };
        }
      } else {
        flush();
        for (let k = i; k < j; k++) {
          l.element = unit.elements[OrderedSet.getAt(indices, k)];
          items.push(`${chain}:${number}.${(label ? P.atom.label_atom_id : P.atom.auth_atom_id)(l)}`);
        }
      }
      if (items.length > maxRanges) return undefined;
      i = j;
    }
    flush();
    if (items.length > maxRanges) return undefined;
  }
  return items.join(', ');
}
