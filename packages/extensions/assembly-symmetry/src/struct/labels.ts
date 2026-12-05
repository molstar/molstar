/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Assembly symmetry's words (the package's `_spec`, Viewer part): a symmetry's select text and the row's line. Apart
// from `types.ts`, which the stubs import: only the loaded chunks need these, so the app's start carries none.

import type { SymmetryInfo, SymmetryRow } from './types.js';

/** The select's text of a symmetry: its point group, its kind's first word, its stoichiometry (`D3 · global · A3B3`). */
export function symmetryLabel(s: Pick<SymmetryInfo, 'symbol' | 'kind' | 'stoichiometry'>): string {
  const kind = s.kind.split(' ')[0]?.toLowerCase() ?? '';
  return [s.symbol, kind, s.stoichiometry.join('')].filter((x) => x).join(' · ');
}

/**
 * The row's line: the axes shown, the count fetched, the empty answer, the failure; before a fetch, that Show (the
 * eye) fetches.
 */
export function rowLine(r: SymmetryRow): string {
  if (r.fetching) return `Fetching from ${r.service}…`;
  if (r.error) return `${r.service} failed`;
  const chosen = r.symmetries?.find((s) => s.index === r.chosen);
  if (r.shown && chosen) return `${chosen.symbol} axes`;
  if (r.symmetries) {
    const n = r.symmetries.filter((s) => s.symbol !== 'C1').length;
    return n === 0 ? 'C1 only' : n === 1 ? '1 symmetry' : `${n} symmetries`;
  }
  return `Show fetches from ${r.service}`;
}
