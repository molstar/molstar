/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Addresses (plugin › Targets › Resolution): `A`, `A:12-40`, `A:12-40.CA`, `A:12A` (an insertion code), `2` (an
// entity), a list (`A:12, B:30-35`), read permissively (`A/120`, `A 120-130`, a trailing comma); author numbering
// unless `label:` or `numbering: 'label'`. Compiled to a MolScript expression; a selection printed back in the same
// numbering.

import { MolScriptBuilder as MS } from '@molstar/query-language/language/builder';
import type { Expression } from '@molstar/query-language/language/expression';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { StructureProperties as P } from '@molstar/model/model/structure/structure/properties';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import type { ScriptExpression } from './types.js';

type Numbering = 'auth' | 'label';

interface Residue {
  readonly seq: number;
  readonly ins: string;
}

/** One item of an address list. */
export type AddressItem =
  | { readonly entity: string }
  | { readonly chain: string; readonly from?: Residue; readonly to?: Residue; readonly atom?: string };

export interface ParsedAddress {
  readonly numbering: Numbering;
  readonly items: readonly AddressItem[];
}

const Entity = /^\d+$/;
// a chain, then residues after `:`, `/` or a space, then an atom after `.`
const Item =
  /^([A-Za-z0-9_]+)(?:(\s*[:/]\s*|\s+)(-?\d+)([A-Za-z]?)(?:\s*-\s*(-?\d+)([A-Za-z]?))?)?(?:\.([A-Za-z0-9_'"*]+))?$/;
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

/** The address text parsed, or undefined when it does not read as an address (a query's text). */
export function parseAddress(text: string, numbering: Numbering = 'auth'): ParsedAddress | undefined {
  let body = text.trim();
  const prefix = /^label\s*:/i.exec(body);
  if (prefix) {
    numbering = 'label';
    body = body.slice(prefix[0].length);
  }
  const items: AddressItem[] = [];
  for (const raw of body.split(',')) {
    const part = raw.trim();
    if (!part) continue;
    if (Entity.test(part)) {
      items.push({ entity: part });
      continue;
    }
    const m = Item.exec(part);
    if (!m) return undefined;
    const [, chain, separator, fromSeq, fromIns, toSeq, toIns, atom] = m;
    if (Reserved.has(chain.toLowerCase()) && !BareChain.test(chain)) return undefined;
    if (fromSeq === undefined && atom === undefined && !LoneChain.test(chain)) return undefined;
    // a space or an atom only after a chain-shaped word: `resi 12`, `b 50`, `index 10` are queries
    if ((fromSeq === undefined || !/[:/]/.test(separator ?? '')) && !BareChain.test(chain)) return undefined;
    const from = fromSeq === undefined ? undefined : { seq: +fromSeq, ins: fromIns ?? '' };
    const to = toSeq === undefined ? from : { seq: +toSeq, ins: toIns ?? '' };
    items.push({ chain, ...(from ? { from, to } : {}), ...(atom ? { atom } : {}) });
  }
  return items.length ? { numbering, items } : undefined;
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
    const args: Record<string, Expression> = {
      'chain-test': MS.core.rel.eq([MS.ammp(auth ? 'auth_asym_id' : 'label_asym_id'), item.chain]),
    };
    if (item.from && item.to) args['residue-test'] = residueTest(item.from, item.to, auth);
    if (item.atom) args['atom-test'] = MS.core.rel.eq([MS.ammp(auth ? 'auth_atom_id' : 'label_atom_id'), item.atom]);
    return MS.struct.generator.atomGroups(args);
  });
  return (groups.length === 1 ? groups[0] : MS.struct.combinator.merge(groups)) as ScriptExpression;
}

/**
 * Residues from `a` to `b` (author numbering: with insertion codes, which sort after the plain number). Two residues
 * sharing a number both match unless the code is given (EC-270).
 */
function residueTest(a: Residue, b: Residue, auth: boolean): Expression {
  const seq = MS.ammp(auth ? 'auth_seq_id' : 'label_seq_id');
  const ins = MS.ammp('pdbx_PDB_ins_code');
  if (a.seq === b.seq && a.ins === b.ins) {
    const eq = MS.core.rel.eq([seq, a.seq]);
    return auth && a.ins ? MS.core.logic.and([eq, MS.core.rel.eq([ins, a.ins])]) : eq;
  }
  if (!auth || (!a.ins && !b.ins)) return MS.core.rel.inRange([seq, a.seq, b.seq]);
  const start = a.ins
    ? MS.core.logic.or([
        MS.core.rel.gr([seq, a.seq]),
        MS.core.logic.and([MS.core.rel.eq([seq, a.seq]), MS.core.rel.gre([ins, a.ins])]),
      ])
    : MS.core.rel.gre([seq, a.seq]);
  const end = b.ins
    ? MS.core.logic.or([
        MS.core.rel.lt([seq, b.seq]),
        MS.core.logic.and([MS.core.rel.eq([seq, b.seq]), MS.core.rel.lte([ins, b.ins])]),
      ])
    : MS.core.rel.lte([seq, b.seq]);
  return MS.core.logic.and([start, end]);
}

/**
 * A structure's atoms printed as an address list in author numbering: whole residues as ranges, partial ones by atom
 * name. Undefined past `maxRanges` items or for coarse units (the caller writes a bundle then); the caller checks the
 * round trip (a chain id in two units, a number shared with a hetero residue).
 */
export function printAddress(loci: StructureElement.Loci, maxRanges: number): string | undefined {
  const items: string[] = [];
  const l = StructureElement.Location.create(loci.structure);
  for (const { unit, indices } of loci.elements) {
    if (!Unit.isAtomic(unit)) return undefined;
    l.unit = unit;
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
      const chain = P.chain.auth_asym_id(l);
      const ins = P.residue.pdbx_PDB_ins_code(l);
      const number = `${P.residue.auth_seq_id(l)}${ins}`;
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
          items.push(`${chain}:${number}.${P.atom.auth_atom_id(l)}`);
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

/**
 * A part in words, what a measurement's point is called (plugin › Selection, Additions): an atom "CA · ARG 111 · A",
 * a residue "ARG 111 · A", the label numbering beside the author's where they differ ("ARG 111 (label 108) · A", a
 * chain "A (label B)"); anything larger its address (`printAddress`, at most `maxRanges`), else its count.
 */
export function printPartName(loci: StructureElement.Loci, maxRanges = 4): string {
  const first = loci.elements[0];
  const size = StructureElement.Loci.size(loci);
  if (!first || size === 0) return 'nothing';
  const l = StructureElement.Location.create(
    loci.structure,
    first.unit,
    first.unit.elements[OrderedSet.getAt(first.indices, 0)],
  );
  if (Unit.isAtomic(l.unit)) {
    const { residueIndex } = l.unit;
    const ri = residueIndex[l.element];
    const oneResidue =
      loci.elements.length === 1 &&
      OrderedSet.size(first.indices) === size &&
      residueIndex[first.unit.elements[OrderedSet.max(first.indices)]] === ri;
    if (oneResidue) {
      const auth = `${P.residue.auth_seq_id(l)}${P.residue.pdbx_PDB_ins_code(l)}`;
      const label = P.residue.label_seq_id(l);
      const chain = P.chain.auth_asym_id(l);
      const labelChain = P.chain.label_asym_id(l);
      const residue = `${P.atom.label_comp_id(l)} ${auth}${label !== 0 && `${label}` !== auth ? ` (label ${label})` : ''}`;
      const where = `${chain}${labelChain !== chain ? ` (label ${labelChain})` : ''}`;
      return size === 1 ? `${P.atom.auth_atom_id(l)} · ${residue} · ${where}` : `${residue} · ${where}`;
    }
  }
  return printAddress(loci, maxRanges) ?? `${size} atoms`;
}
