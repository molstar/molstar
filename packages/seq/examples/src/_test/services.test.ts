/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { refText } from '@molstar/seq-core/lang';
import { existsSync, readFileSync } from 'node:fs';
import { resolveSpec } from '@molstar/seq-core/resolve';
import { describe, expect, it } from 'vitest';
import { Unobserved } from '../complex/confidence.js';
import { PackageFolder } from '../node-assets.js';
import { AlignedSegments, EntityLength, EntityStart } from '../p53/structure.js';
import { build as composed } from '../services/composed.js';
import { Recorded, ServiceHosts, Services, serviceOf, serviceUrl } from '../services/endpoints.js';
import { build as predictions, labScores } from '../services/predictions.js';
import { build as addressing } from '../services/addressing.js';
import { chainsOf, isOneToOne, parseSifts, siftsIssues, siftsSegments } from '../services/sifts.js';

// The services' fixtures and the SIFTS reading: what is recorded is where the locations say, the
// answers parse into the maps the examples' own hand-written p53 structure view holds, and the specs resolve.

const read = (file: string) => readFileSync(`${PackageFolder}${file}`, 'utf8');
const sifts = (entry: string) => parseSifts(read(Recorded.get(serviceUrl.sifts(entry))!));

describe('the endpoints', () => {
  it('every recorded location is a service’s, on a host its policy lists, and its file is there', () => {
    for (const [url, file] of Recorded) {
      expect(serviceOf(url), url).toBeDefined();
      expect(ServiceHosts, url).toContain(new URL(url).host);
      expect(existsSync(`${PackageFolder}${file}`), file).toBe(true);
    }
    expect(Services.map((s) => s.id)).toEqual(['uniprot', 'pdbe', 'alphafold']);
    expect(serviceOf('https://example.org/x')).toBeUndefined();
  });
});

describe('SIFTS', () => {
  it('2OCJ’s four chains map P04637 94–312 onto the entity’s 1–219: the segments the hand-written p53 view holds', () => {
    const m = sifts('2OCJ');
    expect(chainsOf(m, 'P04637')).toEqual(['A', 'B', 'C', 'D']);
    for (const s of siftsSegments(m)) {
      expect([s.from, s.to, s.length]).toEqual([EntityStart, AlignedSegments.to[0], EntityLength]);
    }
    expect(m[0].authStart).toBeNull();
  });

  it('1FIN: CDK2 whole on chains A and C, the cyclin A construct 173–432 on B and D (the entity’s 1–260)', () => {
    const s = siftsSegments(sifts('1FIN'));
    const by = (acc: string) => s.filter((x) => x.accession === acc);
    expect(by('P24941').map((x) => [x.chain, x.from, x.to, x.length])).toEqual([
      ['A', 0, 0, 298],
      ['C', 0, 0, 298],
    ]);
    expect(by('P20248').map((x) => [x.chain, x.from, x.to, x.length])).toEqual([
      ['B', 172, 0, 260],
      ['D', 172, 0, 260],
    ]);
  });
});

describe('the specs', () => {
  it.each([
    ['composed', composed],
    ['predictions', predictions],
    ['addressing', addressing],
  ] as const)('%s: resolves with and without SIFTS’s answer, the maps one a chain, ranked first', (_, build) => {
    for (const answer of [undefined, sifts('2OCJ')]) {
      const spec = build(answer ? { sifts: answer } : {});
      const model = resolveSpec(spec);
      // a source's data is not held here: only what the spec says itself is checked
      expect(model.issues.filter((i) => i.severity === 'error').map((i) => i.code)).toEqual([]);
      const maps = [...model.describedMaps!.values()];
      expect(maps.map((d) => d.to)).toEqual(
        answer ? ['A', 'B', 'C', 'D'].map((c) => `/data/2ocj/(node :key complex)/${c}`) : [],
      );
      expect(maps.every((d) => (d.node.params as { priority?: number }).priority === 1)).toBe(true);
    }
  });

  it('the lab’s scores are generated, in [0, 1], one a position of P04637, 1 at the hotspots', () => {
    const v = labScores();
    expect(v).toHaveLength(393);
    expect(Math.min(...v)).toBeGreaterThanOrEqual(0);
    expect(Math.max(...v)).toBe(1);
    for (const label of [175, 248, 273]) expect(v[label - 1]).toBe(1);
    expect(labScores()).toEqual(v);
  });
});

describe('SIFTS in the spec', () => {
  /** A response whose author chain (`chain_id`) is not the unit's id (`struct_asym_id`), and one whose runs differ in length. */
  const response = (chain: string, asym: string, entityEnd: number) =>
    JSON.stringify({
      '9xyz': {
        UniProt: {
          P04637: {
            name: 'P53_HUMAN',
            mappings: [
              {
                entity_id: 1,
                chain_id: chain,
                struct_asym_id: asym,
                unp_start: 94,
                unp_end: 312,
                start: { author_residue_number: 94, author_insertion_code: '', residue_number: 1 },
                end: { author_residue_number: 312, author_insertion_code: '', residue_number: entityEnd },
                identity: 1,
                coverage: 0.5,
              },
            ],
          },
        },
      },
    });

  it('the units are struct_asym_id’s and the labels the author’s chains: where they differ, the map ends on the unit', () => {
    const m = parseSifts(response('H', 'B', 219));
    expect([m[0].chain, m[0].asym]).toEqual(['H', 'B']);
    const model = resolveSpec(composed({ sifts: m }));
    expect([...model.describedMaps!.values()].map((d) => d.to)).toEqual(['/data/2ocj/(node :key complex)/B']);
    // the spec's sequence of the unit is named by the asym, the coverage row by the author's chain
    expect(model.systems.has('/data/2ocj-B')).toBe(true);
    expect(model.systems.has('/data/2ocj-H')).toBe(false);
    const text = JSON.stringify(composed({ sifts: m }));
    expect(text).toContain('9XYZ H');
  });

  it('a segment whose runs differ in length is not mapped, and said', () => {
    const m = parseSifts(response('A', 'A', 220));
    expect(isOneToOne(m[0])).toBe(false);
    expect(siftsSegments(m)).toEqual([]);
    expect(siftsIssues(m)[0]).toContain('differ in length');
    expect(resolveSpec(composed({ sifts: m })).describedMaps?.size ?? 0).toBe(0);
    for (const real of ['2OCJ', '1FIN']) expect(siftsIssues(sifts(real))).toEqual([]);
  });

  it('the spec names the services and never a fixture, and the structure section follows the protein through SIFTS’s map (EC-185: a spec opens with no host code)', () => {
    const spec = composed({ sifts: sifts('2OCJ') });
    const text = JSON.stringify(spec);
    expect(text).not.toContain('fixtures/');
    expect(text).toContain(serviceUrl.uniprot('P04637'));
    const section = (n: any): any =>
      n.id === 'structure' && n.kind === 'section' ? n : (n.children ?? []).map(section).find(Boolean);
    const s = section(spec);
    expect(refText(s.params.follow)).toBe('/views/main/protein');
    expect(refText(s.params.via)).toBe('/data/sifts-2ocj-p04637-a-seq');
  });

  it('the structure section’s ruler counts P04637’s numbers (94–312), not the unit’s own 1–219, and says which', () => {
    const spec = composed({ sifts: sifts('2OCJ') });
    const nodes = (n: any, pred: (n: any) => boolean): any[] => [
      ...(pred(n) ? [n] : []),
      ...(n.children ?? []).flatMap((c: any) => nodes(c, pred)),
    ];
    const numbering = nodes(spec, (n) => n.kind === 'numbering')[0];
    // the recorded SIFTS answer names no author numbers: UniProt's, the run's own
    expect([numbering.id, numbering.params.method, numbering.params.scheme]).toEqual([
      'uniprot',
      'segments',
      'uniprot',
    ]);
    const { start, end, first } = numbering.params.segments;
    expect([Array.from(start), Array.from(end), Array.from(first)]).toEqual([[0], [219], [94]]);
    const section = nodes(spec, (n) => n.kind === 'section' && n.id === 'structure')[0];
    const ruler = nodes(section, (n) => n.kind === 'layer' && n.params.type === 'ruler')[0];
    expect(ruler.params.numbering).toBe('uniprot');
    expect(JSON.stringify(section)).toContain('2OCJ A, UniProt numbers');
    expect(resolveSpec(spec).issues.filter((i) => i.severity === 'error')).toEqual([]);
  });

  it('author numbers only where SIFTS gives a plain count: a gap or an insertion code falls back to UniProt’s, said', () => {
    const numberingOf = (text: string) => {
      const spec = composed({ sifts: parseSifts(text) });
      const find = (n: any): any => (n.kind === 'numbering' ? n : (n.children ?? []).map(find).find(Boolean));
      return { id: find(spec).id, label: JSON.stringify(spec).includes('author numbers') };
    };
    const plain = response('A', 'A', 219);
    expect(numberingOf(plain)).toEqual({ id: 'auth', label: true });
    // an author gap inside the run (the end number past the count)
    expect(numberingOf(plain.replace('"author_residue_number":312', '"author_residue_number":313')).id).toBe('uniprot');
    // an insertion code at the start
    expect(numberingOf(plain.replace('"author_insertion_code":""', '"author_insertion_code":"A"')).id).toBe('uniprot');
  });

  it('the ends chain A does not hold are drawn gray, not left as gaps: the entity’s positions before and after its run', () => {
    const spec = composed({ sifts: sifts('2OCJ') });
    const find = (n: any, id: string): any =>
      n.id === id ? n : (n.children ?? []).map((c: any) => find(c, id)).find(Boolean);
    const rows = find(spec, 'unobserved').params.rows;
    expect([Array.from(rows.start), Array.from(rows.end)]).toEqual([
      [0, 196],
      [2, 219],
    ]);
    const layer = find(find(spec, 'structure'), 'unobserved');
    expect(layer.params.color).toBe(Unobserved);
  });
});
