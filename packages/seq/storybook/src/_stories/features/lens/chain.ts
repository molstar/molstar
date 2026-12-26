/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Node } from '@molstar/core/repr/tree';
import { createSeqSpec, theme } from '@molstar/seq-core/lang';
import { seeded } from '@molstar/seq-examples/p53/data';

// The lens stories' chain: a protein of any length from a seed (nothing read, nothing stored), its letters, helices and
// strands, named domains and a smooth value per residue, as a band shows them.

/** The residues by how often proteins use them, roughly: a letter picked at random reads as a protein's. */
const Residues = 'LLLLLLLLLAAAAAAAAGGGGGGGVVVVVVVEEEEEEESSSSSSIIIIIIKKKKKKRRRRRDDDDDTTTTTPPPPPNNNNQQQQFFFFYYYMMHHCW';

const DomainNames = ['Kinase', 'Ig-like', 'SH2', 'Fibronectin III', 'WD40', 'PDZ', 'EF-hand', 'Linker'];

export interface Chain {
  readonly letters: string;
  readonly secondary: { start: Int32Array; end: Int32Array; id: string[]; category: string[] };
  readonly domains: { start: Int32Array; end: Int32Array; id: string[]; label: string[]; category: string[] };
  readonly values: Float32Array;
}

export function chain(length: number): Chain {
  const r = seeded(length);
  let letters = '';
  for (let i = 0; i < length; i++) letters += Residues[Math.floor(r() * Residues.length)];

  const ss = { start: [] as number[], end: [] as number[], id: [] as string[], category: [] as string[] };
  for (let at = 3; at < length - 5; ) {
    const helix = r() < 0.5;
    const size = helix ? 8 + Math.floor(r() * 14) : 4 + Math.floor(r() * 6);
    const end = Math.min(length, at + size);
    ss.start.push(at);
    ss.end.push(end);
    ss.id.push(`${helix ? 'H' : 'E'}${ss.id.length + 1}`);
    ss.category.push(helix ? 'helix' : 'strand');
    at = end + 2 + Math.floor(r() * 7);
  }

  const d = { start: [] as number[], end: [] as number[], label: [] as string[], category: [] as string[] };
  const long = length > 300 ? 80 : 34;
  for (let at = Math.floor(long / 5); at < length - long / 2; ) {
    const end = Math.min(length, at + long + Math.floor(r() * long * 0.8));
    const name = DomainNames[Math.floor(r() * DomainNames.length)];
    d.start.push(at);
    d.end.push(end);
    d.label.push(name);
    d.category.push(name);
    at = end + 3 + Math.floor((r() * long) / 3);
  }

  // a sum of slow waves and a little noise, in [0, 1]
  const values = new Float32Array(length);
  const phase = [r() * 7, r() * 7, r() * 7];
  for (let i = 0; i < length; i++) {
    const v = 0.5 + 0.22 * Math.sin(i / 9 + phase[0]) + 0.16 * Math.sin(i / 31 + phase[1]);
    values[i] = Math.min(1, Math.max(0.02, v + 0.08 * Math.sin(i / 210 + phase[2]) + 0.12 * (r() - 0.5)));
  }
  return {
    letters,
    secondary: { start: Int32Array.from(ss.start), end: Int32Array.from(ss.end), id: ss.id, category: ss.category },
    domains: {
      start: Int32Array.from(d.start),
      end: Int32Array.from(d.end),
      id: d.label.map((l, i) => `${l} ${i + 1}`),
      label: d.label,
      category: d.category,
    },
    values,
  };
}

export const ChainSection = '/views/main/chain';

/** The chain's author's numbers: a tag before 1, a loop cut out, a tail of another protein's numbers. */
function authorNumbers(length: number) {
  const cut = Math.floor(length / 2);
  const tail = Math.floor((length * 4) / 5);
  return { start: [0, 12, cut, tail], end: [12, cut, tail, length], first: [-12, 1, cut + 30, 2001] };
}

/** `author`: the chain has its author's numbers too. */
export function chainSpec(c: Chain, author = false): Node {
  const b = createSeqSpec({ title: `A chain of ${c.letters.length} residues` });
  const seq = b.data.sequence('chain', { alphabet: 'protein', letters: c.letters, name: 'Chain A' }, (s) => {
    if (author) s.numbering('author', { method: 'segments', segments: authorNumbers(c.letters.length) });
  });
  const secondary = b.data.ranges('secondary', { target: seq, rows: c.secondary });
  const domains = b.data.ranges('domains', { target: seq, rows: c.domains });
  const values = b.data.values('exposure', { target: seq, values: c.values });
  b.views.view('main', (v) => {
    const s = v.section('chain', { of: seq });
    s.track('ruler', { label: '', height: 18 }).layer('ruler', { type: 'ruler' });
    s.track('letters', { label: 'Residues', height: 12 }).layer('letters', {
      type: 'letters',
      color: theme.scheme('classes'),
    });
    s.track('secondary', { label: 'Secondary structure', height: 12 }).layer('secondary', {
      type: 'secondary',
      data: secondary,
    });
    s.track('domains', { label: 'Domains', height: 14 }).layer('domains', {
      type: 'ranges',
      data: domains,
      color: theme.field('category', { palette: theme.categorical({ colors: 'okabe-ito' }) }),
    });
    s.track('exposure', { label: 'Exposure', height: 16 }).layer('exposure', {
      type: 'values',
      data: values,
    });
  });
  return b.build();
}
