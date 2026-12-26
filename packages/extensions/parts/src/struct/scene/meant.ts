/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a text that is no place seems to mean (`_spec` §4): the line to write, told only where it finds something.

import type { Where } from '../parts.js';
import type { Places } from './places.js';

const Letters = /^[ACDEFGHIKLMNPQRSTVWY]$/i;

function* candidates(text: string): Iterable<string> {
  let m: RegExpExecArray | null;
  const n = String.raw`(-?\d+[A-Za-z]?)`;
  const is = (pattern: string) => (m = new RegExp(`^${pattern}$`, 'i').exec(text)) !== null;
  if (is(`(?:res(?:i|id|idues?)?\\s*)?${n}\\s*(?:-|–|:|to)\\s*${n}`)) yield `resi ${m![1]}-${m![2]}`;
  if (is(n)) yield `resi ${m![1]}`;
  // (VMD's list, and a space for PyMOL's plus)
  if (is(String.raw`(?:res(?:i|id|idues?)?\s+)(-?\d+(?:[\s,]+-?\d+)+)`))
    yield `resi ${m![1].split(/[\s,]+/).join('+')}`;
  if (is(`${n}(?:-${n})?:([a-z0-9]+)`)) yield `chain ${m![3]} and resi ${m![1]}${m![2] ? `-${m![2]}` : ''}`;
  if (is(String.raw`([a-z0-9]+)\.(-?\d+)(?:\.([a-z0-9']+))?`))
    yield `chain ${m![1]} and resi ${m![2]}${m![3] ? ` and name ${m![3]}` : ''}`;
  if (is(String.raw`([a-z][a-z0-9]{0,2}?)[\s-]*(-?\d+)`)) {
    const [, name, residue] = m!;
    if (name.length > 1) yield `resn ${name.toUpperCase()} and resi ${residue}`;
    else {
      yield `chain ${name} and resi ${residue}`;
      yield `chain ${name.toUpperCase()} and resi ${residue}`;
      if (Letters.test(name)) yield `resi ${residue}`;
    }
  }
  if (is('(?:chain\\s+)([a-z])'))
    yield `chain ${m![1] === m![1].toUpperCase() ? m![1].toLowerCase() : m![1].toUpperCase()}`;
  if (is('[a-z0-9]{1,3}')) yield `resn ${text.toUpperCase()}`;
}

/** The text to write in place of `where`, if it is one and something is there. */
export async function meantBy(where: Where | undefined, places: Places): Promise<string | undefined> {
  if (typeof where !== 'string') return undefined;
  for (const line of candidates(where.trim())) {
    if (line === where.trim()) continue;
    const found = await places.find(line).catch(() => undefined);
    if (found?.loci.elements.length) return line;
  }
  return undefined;
}
