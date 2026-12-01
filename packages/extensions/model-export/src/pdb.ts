/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A structure as PDB text: coordinate records only (ATOM, HETATM, TER, END) in the fixed columns of PDB v3.3. Every
// atomic unit is written in order, symmetry copies with their own coordinates; a coarse unit has no PDB record and is
// left out. What the columns cannot hold (long chain ids and residue names, wide numbers, serials past 99,999) is
// written as best it can and said in `warnings`.

import { type Structure, StructureElement, StructureProperties as P, Unit } from '@molstar/model/model/structure';

export interface PdbText {
  readonly text: string;
  readonly warnings: readonly string[];
}

const Warning = {
  coarse: 'Coarse parts (spheres, gaussians) have no PDB records: they were left out.',
  chain: 'Chain ids longer than one character were cut to their first.',
  fourLetterName: 'Four-character residue names replaced their atoms’ alternate locations.',
  longName: 'Residue names longer than four characters were cut.',
  seqNumber: 'Residue numbers beyond 4 digits were cut to their last ones.',
  serial: 'More than 99,999 atoms: the serial numbers start again from 0.',
  width: 'Values too wide for their PDB columns (large coordinates, B-factors) were cut: use mmCIF.',
} as const;

/** `s` in `n` columns, aligned left: padded on the right, or its first `n` characters. */
const left = (s: string, n: number) => (s.length > n ? s.slice(0, n) : s.padEnd(n));
/** `s` in `n` columns, aligned right: padded on the left, or its last `n` characters. */
const right = (s: string, n: number) => (s.length > n ? s.slice(s.length - n) : s.padStart(n));
/** The first character of `s`, or a blank. */
const one = (s: string) => (s.length ? s[0] : ' ');

/** The residue a TER record names: the last polymer residue written. */
interface Residue {
  name: string;
  chain: string;
  seq: string;
  insCode: string;
}

class Writer {
  readonly lines: string[] = [];
  readonly warnings = new Set<string>();
  private serial = 0;
  private open: Residue | undefined = undefined;

  warn(w: string) {
    this.warnings.add(w);
  }

  private nextSerial() {
    this.serial++;
    return right(String(this.serial % 100_000), 5);
  }

  /** A number with `digits` decimals in `width` columns; a wider one keeps its last digits and is said. */
  number(x: number, digits: number, width: number) {
    const s = x.toFixed(digits);
    if (s.length > width) this.warn(Warning.width);
    return right(s, width);
  }

  /** Ends the open polymer chain with a TER record, if one is open. */
  closeChain() {
    const r = this.open;
    if (!r) return;
    this.open = undefined;
    this.lines.push(`TER   ${this.nextSerial()}      ${right(r.name, 3)} ${r.chain}${r.seq}${r.insCode}`);
  }

  atom(l: StructureElement.Location) {
    const group = P.residue.group_PDB(l);
    const polymerEntity = P.entity.type(l) === 'polymer';
    const isAtom = group === 'ATOM' || (group !== 'HETATM' && polymerEntity && !P.residue.isNonStandard(l));
    const polymer = isAtom || polymerEntity;

    const element = P.atom.type_symbol(l).toUpperCase();

    const asym = P.chain.auth_asym_id(l) || P.chain.label_asym_id(l);
    if (asym.length > 1) this.warn(Warning.chain);
    const chain = one(asym);

    const alt = P.atom.label_alt_id(l);
    let altLoc = one(alt);
    let name = P.atom.auth_comp_id(l);
    if (name.length === 4) {
      // the name's first character takes the alternate location's column
      if (alt) this.warn(Warning.fourLetterName);
      altLoc = name[0];
      name = name.slice(1);
    } else if (name.length > 4) {
      this.warn(Warning.longName);
      name = name.slice(0, 3);
    }

    const seqId = P.residue.auth_seq_id(l);
    if (seqId > 9999 || seqId < -999) this.warn(Warning.seqNumber);
    const seq = right(String(seqId), 4);
    const insCode = one(P.residue.pdbx_PDB_ins_code(l));

    const atomName = P.atom.auth_atom_id(l);
    // a one-letter element starts in column 14, so its name lines up with the element's column
    const atomColumns =
      atomName.length >= 4 ? atomName.slice(0, 4) : left(element.length === 1 ? ` ${atomName}` : atomName, 4);

    const c = P.atom.pdbx_formal_charge(l);
    const charge = c ? `${Math.min(9, Math.abs(c))}${c > 0 ? '+' : '-'}` : '  ';

    if (!polymer) this.closeChain();
    const serial = this.nextSerial();
    if (this.serial === 100_000) this.warn(Warning.serial);
    this.lines.push(
      (isAtom ? 'ATOM  ' : 'HETATM') +
        serial +
        ' ' +
        atomColumns +
        altLoc +
        right(name, 3) +
        ' ' +
        chain +
        seq +
        insCode +
        '   ' +
        this.number(P.atom.x(l), 3, 8) +
        this.number(P.atom.y(l), 3, 8) +
        this.number(P.atom.z(l), 3, 8) +
        this.number(P.atom.occupancy(l), 2, 6) +
        this.number(P.atom.B_iso_or_equiv(l), 2, 6) +
        ' '.repeat(10) +
        right(element, 2) +
        charge,
    );
    if (polymer) this.open = { name, chain, seq, insCode };
  }
}

/** The structure's atoms as PDB records; a TER after each polymer chain, and at a new unit or chain. */
export function to_pdb(structure: Structure): PdbText {
  const w = new Writer();
  const l = StructureElement.Location.create(structure);
  let unitId = -1;
  let chainIndex = -1;
  for (const unit of structure.units) {
    if (!Unit.isAtomic(unit)) {
      w.warn(Warning.coarse);
      continue;
    }
    l.unit = unit;
    const { elements } = unit;
    for (let k = 0, n = elements.length; k < n; k++) {
      const e = elements[k];
      l.element = e;
      const ci = unit.chainIndex[e];
      if (unit.id !== unitId || ci !== chainIndex) {
        w.closeChain();
        unitId = unit.id;
        chainIndex = ci;
      }
      w.atom(l);
    }
  }
  w.closeChain();
  w.lines.push('END', '');
  return { text: w.lines.join('\n'), warnings: [...w.warnings] };
}
