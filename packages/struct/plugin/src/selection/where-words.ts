/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A place given as data in words (plugin › Targets › Places): what a step that took one says. Apart and small, as the
// command runner's words have it.

import { nameInWords } from '../security/text.js';
import type { Place, PlaceComponent } from './place.js';
import type { Around, MolQL, TargetInput, Where } from './types.js';

type Fields = Record<string, unknown>;
const isObject = (v: unknown): v is Fields => typeof v === 'object' && v !== null;

/** Whether `v` has the shape `MolScriptBuilder` gives. */
export const isMolQL = (v: unknown): v is MolQL =>
  isObject(v) && isObject(v.head) && typeof v.head.name === 'string' && (v.args === undefined || isObject(v.args));

/** Whether an input is a place as data, not a text and not a `Target` (which has a `select`). */
export const isWhereData = (v: TargetInput | null | undefined): v is Exclude<Where, string> =>
  isObject(v) && !('select' in v);

const residuesWords = (v: unknown): string =>
  Array.isArray(v)
    ? v.map(residuesWords).join(', ')
    : isObject(v)
      ? `${String(v.from)}-${String(v.to)}`
      : nameInWords(String(v));

function placeWords(p: Place & PlaceComponent): string {
  const range = (from?: number, to?: number) =>
    from === undefined && to === undefined ? undefined : `${from ?? ''}-${to ?? ''}`;
  const name = p.name ?? p.label_comp_id ?? p.auth_comp_id;
  const number = p.residue ?? p.auth_seq_id ?? p.label_seq_id;
  const several =
    p.residues ?? range(p.beg_auth_seq_id, p.end_auth_seq_id) ?? range(p.beg_label_seq_id, p.end_label_seq_id);
  const chain = p.chain ?? p.auth_asym_id ?? p.label_asym_id;
  const atom = p.atom ?? p.auth_atom_id ?? p.label_atom_id ?? p.type_symbol;
  const residue =
    number !== undefined
      ? `${name === undefined ? 'residue' : nameInWords(name)} ${number}${nameInWords(String(p.insertion ?? p.pdbx_PDB_ins_code ?? ''))}`
      : several !== undefined
        ? `residues ${residuesWords(several)}`
        : name === undefined
          ? ''
          : nameInWords(name);
  const inside = [residue, atom === undefined ? '' : nameInWords(atom)].filter(Boolean).join(' ');
  const of = chain === undefined ? '' : `chain ${nameInWords(chain)}`;
  const words = [inside, of].filter(Boolean).join(' of ');
  return words || (p.structure === undefined ? 'a place' : nameInWords(p.structure));
}

/** `where` in words: "ARG 45 CA of chain A", "within 5 Å of ligand", "the query"; of many the first ones. */
export function whereWords(where: Where): string {
  if (typeof where === 'string') return where.trim();
  if (Array.isArray(where)) {
    const said = (where as readonly Where[]).slice(0, 3).map(whereWords);
    const more = where.length - said.length;
    return `${said.join(', ')}${more > 0 ? ` and ${more} more` : ''}` || 'nothing';
  }
  if (isMolQL(where)) return 'the query';
  if ('around' in where) return `within ${(where as Around).radius} Å of ${whereWords((where as Around).around)}`;
  return isObject(where) ? placeWords(where as Place) : 'a place';
}
