/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { parseJson } from '@molstar/core/repr/codecs/json';
import { checkSeqSpec } from '@molstar/seq-core/lang';
import { exportSvg } from '@molstar/seq-core/render';
import { BuiltInLayerTypes, BuiltInLayouts } from '@molstar/seq-core/render/built-ins';
import { describe, expect, it } from 'vitest';
import { pair, siteSpec } from '../alignment.js';
import { Colors, type Formats, Kinds, type Part, partOf, partsOf, siteOf } from '../formats.js';

const all: Formats = JSON.parse(
  readFileSync(resolve(import.meta.dirname, '../../../../data/examples/antibody/formats.json'), 'utf8'),
);

describe('the table of formats', () => {
  it('every domain is a run of its chain, one after another', () => {
    for (const format of all.formats)
      for (const { sequence, domains } of format.chains) {
        let last = 0;
        for (const { from, to } of domains) {
          expect(from).toBeGreaterThan(last);
          expect(to).toBeGreaterThan(from);
          last = to;
        }
        expect(sequence.length).toBeGreaterThanOrEqual(last);
      }
  });

  it('the six loops are the same letters in every format, in both of its domains', () => {
    const reference = all.formats.find((f) => f.id === all.reference)!;
    for (const kind of ['VH', 'VL'] as const) {
      const lead = partOf(reference, kind, 'trastuzumab')!;
      for (const format of all.formats) {
        const own = partsOf(format).filter(({ domain }) => domain.kind === kind && domain.of === 'trastuzumab');
        expect(own.length).toBeGreaterThan(0);
        for (const { chain, domain } of own)
          for (const [from, to] of Object.values(all.loops[kind])) {
            const loop = (p: typeof lead) =>
              p.chain.sequence.slice(p.domain.from - 1 + from - 1, p.domain.from - 1 + to);
            expect(loop({ chain, domain })).toBe(loop(lead));
          }
      }
    }
  });
});

describe('the site', () => {
  const lead = all.formats.find((f) => f.id === all.reference)!;
  const letters = ({ chain, domain }: Part) => chain.sequence.slice(domain.from - 1, domain.to);

  it("a letter that is not marked is trastuzumab's; pertuzumab's third heavy loop is one shorter", () => {
    const other = all.formats.find((f) => partOf(f, 'VH', 'pertuzumab'))!;
    for (const kind of Kinds) {
      const [own, wanted] = [letters(partOf(other, kind, 'pertuzumab')!), letters(siteOf(lead, kind))];
      const { runs, differs } = pair(own, wanted);
      runs.from.forEach((from, run) => {
        for (let i = 0; i < runs.length[run]; i++)
          expect(differs.includes(from + i)).toBe(own[from + i] !== wanted[runs.to[run] + i]);
      });
      if (kind !== 'VH') continue;
      const [from, to] = all.loops.VH.H3;
      const gap = runs.to[0] + runs.length[0];
      expect(runs.to).toEqual([0, gap + 1]);
      expect(gap + 1).toBeGreaterThanOrEqual(from);
      expect(gap + 1).toBeLessThanOrEqual(to);
    }
  });

  it('every format has a value, or none, for each of its residues; HER2 covers mostly the loops', () => {
    for (const kind of Kinds) {
      const n = letters(siteOf(lead, kind)).length;
      expect(all.buried[kind]).toHaveLength(n);
      for (const format of all.formats) {
        expect(letters(siteOf(format, kind))).toHaveLength(n);
        if (format !== lead) expect(format.site[kind].shift).toHaveLength(n);
      }
      const loops = Object.values(all.loops[kind]);
      const inLoops = all.buried[kind].filter((_, i) => loops.some(([from, to]) => i + 1 >= from && i + 1 <= to));
      const sum = (of: readonly number[]) => of.reduce((a, v) => a + v, 0);
      expect(sum(inLoops)).toBeGreaterThan(sum(all.buried[kind]) / 2);
    }
  });

  it('is one spec with nothing to say against it, both domains on one axis', async () => {
    const spec = parseJson(siteSpec(all)).node!;
    expect(checkSeqSpec(spec)).toEqual([]);
    const { svg, issues } = await exportSvg(spec, {
      size: { width: 1480, height: 'auto' },
      types: BuiltInLayerTypes,
      layouts: BuiltInLayouts,
    });
    expect(issues).toEqual([]);
    expect(svg.match(/data-block=/g)).toHaveLength(2);
    expect(svg).toContain(Colors.differs);
  });
});
