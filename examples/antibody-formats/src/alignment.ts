/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { printJson } from '@molstar/core/repr/codecs/json';
import { align } from '@molstar/model/model/sequence/alignment/alignment';
import { createSeqSpec, measure, theme } from '@molstar/seq-core/lang';
import { Colors, type Format, type Formats, type Origin, partOf } from './formats.js';

export type Kind = 'VH' | 'VL';

/** A row of the alignment: one format's domain, a letter or a gap for each residue of the reference's. */
export interface Row {
  readonly name: string;
  readonly format: Format;
  readonly chain: string;
  readonly letters: string;
  /** The residue in the chain at each column (from 1); none at a gap. */
  readonly residues: readonly (number | undefined)[];
}

// #region rows
/** Every format's domain by the reference's. What has no place in the reference would be left out: here nothing has. */
export function rowsOf({ formats, reference }: Formats, kind: Kind): Row[] {
  const lead = formats.find((f) => f.id === reference)!;
  const letters = (format: Format, of: Origin) => {
    const part = partOf(format, kind, of);
    return part && { ...part, text: part.chain.sequence.slice(part.domain.from - 1, part.domain.to) };
  };
  const wanted = letters(lead, 'trastuzumab')!.text;
  const row = (format: Format, of: Origin, name: string): Row[] => {
    const own = letters(format, of);
    if (!own) return [];
    const { aliA, aliB } = align([...wanted], [...own.text], { substMatrix: 'blosum62' });
    let at = own.domain.from;
    const residues = [...aliB].map((letter) => (letter === '-' ? undefined : at++));
    const kept = [...aliA].flatMap((letter, i) => (letter === '-' ? [] : [i]));
    const take = <T>(all: readonly T[]) => kept.map((i) => all[i]);
    return [{ name, format, chain: own.chain.id, letters: take([...aliB]).join(''), residues: take(residues) }];
  };
  const other = formats.find((f) => partOf(f, kind, 'pertuzumab'))!;
  return [...formats.flatMap((f) => row(f, 'trastuzumab', f.name)), ...row(other, 'pertuzumab', 'Pertuzumab')];
}
// #endregion

/** The alignment as a SeqViewSpec: the loops over the rows, and in the rows only what differs from the reference. */
export function alignmentSpec(formats: Formats, kind: Kind): string {
  const rows = rowsOf(formats, kind);
  const b = createSeqSpec({ title: `The ${kind} domain in ${rows.length} rows` });
  // #region view
  const domain = b.data.alignment('domain', {
    alphabet: 'protein',
    rows: { label: rows.map((r) => r.name), letters: rows.map((r) => r.letters) },
    reference: rows[0].name,
  });
  const loopsOf = formats.loops[kind];
  const places = Object.values(loopsOf);
  const loops = b.data.ranges('loops', {
    target: domain,
    rows: { start: places.map(([from]) => from - 1), end: places.map(([, to]) => to), label: Object.keys(loopsOf) },
  });
  const same = theme.rule([theme.eq(measure.matchesReference(), 1)], '#e9edf4', 'as in the Fab');
  b.views.view('main', (view) => {
    const section = view.section('rows', { of: domain });
    section.track('loops', { label: 'Loops' }).layer('loops', { type: 'ranges', data: loops, color: Colors.loops });
    section.track('rows', { label: '' }).layer('rows', {
      type: 'rows',
      data: domain,
      height: rows.length,
      color: theme.rules([same], '#ffbf5e'),
      columns: [
        { field: 'label', title: 'Format', width: 104 },
        { field: 'identity', title: 'Identity', side: 'right', as: 'number', width: 74 },
      ],
      numbers: 'none',
    });
  });
  // #endregion
  return printJson(b.build());
}
