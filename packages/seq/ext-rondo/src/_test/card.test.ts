/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The card names the kind (_spec/README.md, Kinds of links, The card): a link's card lists its fields (its type, its
// ends' strands, `q`, ids, gene names where the data has them), through the `describe` hook; a bin's and a stem's card their
// count on each kind's layer of the section.

import { assembly, createSeqSpec } from '@molstar/seq-core/lang';
import { beforeAll, describe, expect, it, vi } from 'vitest';
import { install, legendRondo } from '../card.js';
import { rondo } from '../index.js';
import { ColorMode, Kind, RondoLay } from '../lay.js';
import { rondoRing } from '../ring.js';
import { describeRondo } from '../words.js';
import { lays, Size, settle, toyChromosomes, toyLinks } from './helpers.js';

const chroms = toyChromosomes();

/**
 * 3,000 contacts (bins at the fit) and three translocations (items), two of them fusions with gene names, the first
 * read twice.
 */
function spec() {
  const contacts = toyLinks(chroms, 3000, 9).map((l) => ({ ...l, type: 'contact' }));
  const tx = [
    { a: 0, as: 2_000_000, b: 3, bs: 4_000_000, sa: '+', sb: '-', genes: ['XBCR', 'XABL1'] },
    { a: 1, as: 1_000_000, b: 4, bs: 3_000_000, sa: '-', sb: '-', genes: ['XETV6', 'XRUNX'] },
    { a: 2, as: 5_000_000, b: 5, bs: 1_000_000, sa: '.', sb: '.', genes: [null, null] },
    // a second read of the first junction: one ribbon of two links
    { a: 0, as: 2_001_000, b: 3, bs: 4_001_000, sa: '+', sb: '-', genes: ['XBCR', 'XABL1'] },
  ];
  const rows = {
    a_name: [...contacts.map((l) => chroms[l.a].name), ...tx.map((t) => chroms[t.a].name)],
    b_name: [...contacts.map((l) => chroms[l.b].name), ...tx.map((t) => chroms[t.b].name)],
    a_start: [...contacts.map((l) => l.as), ...tx.map((t) => t.as)],
    a_end: [...contacts.map((l) => l.as + 500), ...tx.map((t) => t.as + 500)],
    b_start: [...contacts.map((l) => l.bs), ...tx.map((t) => t.bs)],
    b_end: [...contacts.map((l) => l.bs + 500), ...tx.map((t) => t.bs + 500)],
    a_strand: [...contacts.map(() => '+'), ...tx.map((t) => t.sa)],
    b_strand: [...contacts.map(() => '+'), ...tx.map((t) => t.sb)],
    type: [...contacts.map(() => 'contact'), ...tx.map(() => 'translocation')],
    q: [...contacts.map(() => 0.01), 0.0012, 0.004, 0.03, 0.002],
    pmid: [...contacts.map(() => 1), 12345678, 23456789, 34567890, 12345678],
    gene_a: [...contacts.map(() => null), ...tx.map((t) => t.genes[0])],
    gene_b: [...contacts.map(() => null), ...tx.map((t) => t.genes[1])],
  };
  const b = createSeqSpec({ title: 'kinds', extensions: [rondo] });
  const g = b.data.assembly('toy', assembly('Toy', chroms));
  const links = b.data.pairs('links', { a: g, rows } as never);
  b.views.view('v', (v) => {
    rondoRing(v, {
      assembly: g,
      links,
      square: false,
      kinds: [
        { type: 'contact', label: 'Contacts' },
        { type: 'translocation', label: 'Translocations', color: '#d62728' },
      ],
    });
  });
  return b.build();
}

/** The card of a polygon of a kind (the first such, or the one `pick` chooses). */
function card(l: RondoLay, kind: number, pick: (ref: number) => boolean = () => true) {
  for (let i = 0; i < l.polys.n; i++)
    if (l.polyKind[i] === kind && pick(l.polyRef[i]))
      return { ref: l.polyRef[i], lines: describeRondo(l.hits[i] as never, l)! };
  throw new Error('no such polygon');
}

// the card's chunk, as `rondoViewer` loads it once composed
beforeAll(install);

describe('the card names the kind', () => {
  it('a ribbon’s links: their type, strands, q (a range where they differ) and gene names (none where none)', async () => {
    const f = await (await settle(spec())).frame({ size: Size });
    const [, tx] = lays(f);
    expect(tx.items).toBe(true);
    expect(tx.nr).toBe(3);
    const fusion = card(tx, Kind.ribbon, (r) => tx.read!.data!.aStart[tx.ribRow[r]] === 2_000_000).lines;
    // after its two ends' rows (each its chromosome and span)
    expect(fusion.slice(3)).toEqual([
      'Links: 2 links (translocation)',
      'Strand: reversed',
      'Type: translocation',
      'Strands: + −',
      'q: 0.0012–0.002',
      // a whole number whole: an id cut to 4 digits is another id
      'pmid: 12345678',
      'gene_a: XBCR',
      'gene_b: XABL1',
    ]);
    const plain = card(tx, Kind.ribbon, (r) => tx.read!.data!.aStart[tx.ribRow[r]] === 5_000_000).lines;
    // unstranded (`.`): no strand line, never `+ +`
    expect(plain.slice(3)).toEqual([
      'Links: 1 link (translocation)',
      'Type: translocation',
      'q: 0.03',
      'pmid: 34567890',
    ]);
  });

  it('a bin and a stem: their count on each kind’s layer', async () => {
    const f = await (await settle(spec())).frame({ size: Size });
    const [contacts] = lays(f);
    expect(contacts.items).toBe(false);
    const [, tx] = lays(f);
    const n = (k: number) => `${k} link${k === 1 ? '' : 's'}`;
    // every drawn bin ribbon: its contacts (its own links: one strand) and the translocations between its stems
    let checked = 0;
    for (let r = 0; r < contacts.nr; r++) {
      if (!contacts.ribDrawn[r]) continue;
      const i = contacts.ribPoly[r];
      const lines = describeRondo(contacts.hits[i] as never, contacts)!;
      const [a, b] = [contacts.ribA[r], contacts.ribB[r]];
      const d = tx.read!.data!;
      let t = 0;
      for (let k = 0; k < d.n; k++) {
        if (!tx.read!.shown[k]) continue;
        const ea = tx.names[d.aUnit![k]];
        const eb = tx.names[d.bUnit![k]];
        const inS = (s: number, name: string, x: number) =>
          contacts.names[contacts.stemSystem[s]] === name && contacts.stemStart[s] <= x && x < contacts.stemEnd[s];
        if (
          (inS(a, ea, d.aStart[k]) && inS(b, eb, d.bStart[k])) ||
          (inS(b, ea, d.aStart[k]) && inS(a, eb, d.bStart[k]))
        )
          t++;
      }
      expect(lines).toContain(`Contacts: ${n(contacts.ribLinks[r])}`);
      expect(lines).toContain(`Translocations: ${n(t)}`);
      checked++;
    }
    expect(checked).toBeGreaterThan(10);
    // a stem: its links on each layer
    const at = (s: number, name: string, x: number) =>
      contacts.names[contacts.stemSystem[s]] === name && contacts.stemStart[s] <= x && x < contacts.stemEnd[s];
    const stem = card(contacts, Kind.trumpet, (s) => at(s, 'chr1', 2_000_000)).lines;
    expect(stem.some((x) => /^Contacts: \d+ links$/.test(x))).toBe(true);
    expect(stem).toContain('Translocations: 2 links');
  });

  it('the card made again when its lines land (its hover-card behavior told the view moved)', async () => {
    const { cardLanded } = await import('../viewer.js');
    const framed = vi.fn();
    cardLanded({ behaviors: new Map([['hoverCard', { framed }]]) } as never);
    expect(framed).toHaveBeenCalledWith(true);
  });

  it('one layer alone: no count per layer', async () => {
    const f = await (await settle(spec())).frame({ size: Size });
    const [contacts] = lays(f);
    const only: RondoLay = Object.assign(new RondoLay(), contacts, { peers: [contacts] });
    const { lines } = card(only, Kind.trumpet);
    expect(lines.some((x) => x.startsWith('Contacts:'))).toBe(false);
  });
});

describe('the legend of a layer in the chromosomes’ hues (look 24)', () => {
  /** A laid-out-looking lay in the hues, named. */
  const hued = (label: string) => {
    const l = new RondoLay();
    l.mode = ColorMode.system;
    l.label = label;
    l.key = '/views/main/ring/links/ribbons';
    l.hues = new Uint32Array([0x1f77b4ff, 0xff7f0eff]);
    return l;
  };
  const entry = (l: RondoLay, title: string) => {
    const e = legendRondo(l, { title })[0].entries;
    return e.kind === 'swatches' ? e.items[0] : undefined;
  };

  it('its name not doubled under a title that says it; kept under another', () => {
    expect(entry(hued('Contacts'), 'Contacts')!.label).toBe('by chromosome');
    expect(entry(hued('Contacts'), 'Links')!.label).toBe('Contacts: by chromosome');
  });

  it('a hue’s swatch beside the words (the first chromosome’s, opaque)', () => {
    expect(entry(hued('Contacts'), 'Contacts')!.color).toBe(0x1f77b4ff);
  });
});
