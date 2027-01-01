/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { printJson } from '@molstar/core/repr/codecs/json';
import { align } from '@molstar/model/model/sequence/alignment/alignment';
import { createSeqSpec, theme } from '@molstar/seq-core/lang';
import { Colors, type Formats, type Kind, Kinds, type Origin, type Part, partOf } from './formats.js';

const lettersOf = ({ chain, domain }: Part) => chain.sequence.slice(domain.from - 1, domain.to);

/** Where a domain lies on another: runs with no gap in them, and the letters that differ (positions from 0). */
export function pair(domain: string, reference: string) {
  const { aliA, aliB } = align([...domain], [...reference], { substMatrix: 'blosum62' });
  const runs = { from: [] as number[], to: [] as number[], length: [] as number[] };
  const differs: number[] = [];
  let [here, there, open] = [0, 0, false];
  for (let i = 0; i < aliA.length; i++) {
    const paired = aliA[i] !== '-' && aliB[i] !== '-';
    if (paired && !open) {
      runs.from.push(here);
      runs.to.push(there);
      runs.length.push(0);
    }
    open = paired;
    if (paired) runs.length[runs.length.length - 1]++;
    if (paired && aliA[i] !== aliB[i]) differs.push(here);
    if (aliA[i] !== '-') here++;
    if (aliB[i] !== '-') there++;
  }
  return { runs, differs };
}

/** A domain in the spec: what is hovered or clicked is a place on it. */
export const systemOf = (of: Origin, kind: Kind) => `/data/${of}-${kind}`;
/** The format whose track a layer is in. */
export const formatOf = (all: Formats, layer = '') => all.formats.find(({ id }) => layer.includes(`/shift/${id}/`));

/** The site as a SeqViewSpec: its two domains side by side on one axis, and all that is known of them under it. */
export function siteSpec(all: Formats): string {
  const { formats, reference, loops, buried } = all;
  const lead = formats.find((f) => f.id === reference)!;
  const other = formats.find((f) => partOf(f, 'VH', 'pertuzumab'))!;
  const b = createSeqSpec({ title: 'The binding site, residue by residue' });

  // the axis: the two domains as one complex
  const domain = (of: Origin, kind: Kind) => lettersOf(partOf(of === 'trastuzumab' ? lead : other, kind, of)!);
  for (const of of ['trastuzumab', 'pertuzumab'] as const)
    for (const kind of Kinds) b.data.sequence(`${of}-${kind}`, { alphabet: 'protein', letters: domain(of, kind) });
  // #region antibody-axis
  const site = b.data.complex('site', { name: 'The binding site' }, (complex) => {
    complex.unit('VH', { of: systemOf('trastuzumab', 'VH'), label: 'Heavy domain' });
    complex.unit('VL', { of: systemOf('trastuzumab', 'VL'), label: 'Light domain' });
  });
  // #endregion

  // a map puts pertuzumab's domains on that axis, and with them whatever else is said of them
  const pairs = Kinds.map((kind) => pair(domain('pertuzumab', kind), domain('trastuzumab', kind)));
  // #region antibody-map
  Kinds.forEach((kind, i) => {
    const [from, to] = [systemOf('pertuzumab', kind), systemOf('trastuzumab', kind)];
    b.data.map(`on-${kind}`, { from, to, method: 'segments', segments: pairs[i].runs });
  });
  // #endregion

  b.views.view('main', (view) => {
    const section = view.section('site', { of: site });
    const tracks = {
      loops: section.track('loops', { label: 'Loops' }),
      buried: section.track('buried', { label: 'Covered by HER2', height: 24 }),
      trastuzumab: section.track('trastuzumab', { label: 'Trastuzumab' }),
      pertuzumab: section.track('pertuzumab', { label: 'Pertuzumab' }),
    };
    const shift = section.group('shift', { label: 'Moved from the Fab, Å', summary: 'none' });
    const moved = formats.filter((f) => f !== lead);
    const shifts = moved.map(({ id, name }) => shift.track(id, { label: name, height: 15 }));

    Kinds.forEach((kind, i) => {
      const target = systemOf('trastuzumab', kind);
      const places = Object.values(loops[kind]);
      const start = places.map(([from]) => from - 1);
      const end = places.map(([, to]) => to);
      const named = b.data.ranges(`loops-${kind}`, { target, rows: { start, end, label: Object.keys(loops[kind]) } });
      tracks.loops.layer(kind, { type: 'ranges', data: named, color: Colors.loops });

      // #region antibody-covered
      const covered = b.data.values(`buried-${kind}`, { target, values: Float32Array.from(buried[kind]) });
      tracks.buried.layer(kind, { type: 'values', data: covered, color: Colors.covered, domain: [0, 80] });
      // #endregion

      const same = '#e9edf4';
      tracks.trastuzumab.layer(kind, { type: 'letters', data: target, color: same });
      const { differs } = pairs[i];
      const own = systemOf('pertuzumab', kind);
      // #region antibody-differs
      const others = b.data.ranges(`differs-${kind}`, {
        target: own,
        rows: { start: differs, end: differs.map((at) => at + 1) },
      });
      const color = theme.rules([theme.rule([theme.in(others)], Colors.differs, "differs from trastuzumab's")], same);
      tracks.pertuzumab.layer(kind, { type: 'letters', data: own, color });
      // #endregion

      // the loops' bars in the loops' color: a layer for them, and one for the rest
      moved.forEach(({ id, site }, j) => {
        const inLoop = (at: number) => start.some((from, k) => at >= from && at < end[k]);
        for (const [part, wanted] of [
          ['loops', true],
          ['rest', false],
        ] as const) {
          const values = Float32Array.from(site[kind].shift!, (d, at) => (inLoop(at) === wanted ? (d ?? NaN) : NaN));
          const data = b.data.values(`shift-${id}-${kind}-${part}`, { target, values });
          const color = wanted ? Colors.loops : Colors.shift;
          shifts[j].layer(`${kind}-${part}`, { type: 'values', data, color, domain: [0, 5] });
        }
      });
    });
  });
  return printJson(b.build());
}
