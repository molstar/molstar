/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { parseJson } from '@molstar/core/repr/codecs/json';
import { createSeqContext } from '@molstar/seq-core/context/default';
import { FilesPart } from '@molstar/struct-plugin/features/sequence/parts/files';
import { expect, it } from 'vitest';
import { Effects, genomeRing } from '../ring.js';
import { TargetsFormat } from '../targets-format.js';

const read = (name: string) => readFileSync(resolve(import.meta.dirname, '../../../../data/examples', name));

it('the ring draws its files with no issue: each gene named', async () => {
  const root = parseJson(genomeRing({ genes: 'p53-targets.tsv', chromosomes: 'grch38.chrom.sizes' })).node!;
  const context = createSeqContext({
    extensions: [FilesPart, TargetsFormat],
    ports: { assets: () => ({ reader: { readBytes: async (uri: string) => new Uint8Array(read(uri)) } }) },
  } as never);
  expect(context.check(root)).toEqual([]);
  const { svg, issues } = await context.renderSvg(root, { size: { width: 700, height: 400 } } as never);
  expect(issues).toEqual([]);
  const genes = read('p53-targets.tsv').toString().trim().split('\n').slice(1);
  expect(genes).toHaveLength(12);
  for (const gene of genes) expect(svg).toContain(gene.split('\t')[0]);
  // the links by what the gene does, as the page's list has it
  for (const { color } of Object.values(Effects).slice(1)) expect(svg).toContain(`stroke="${color}"`);
});
