/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import html from '@molstar/struct-own-build-example/src/index.html?raw';
import format from '@molstar/struct-own-build-example/src/targets-format.ts?raw';
import ring from '@molstar/struct-own-build-example/src/ring.ts?raw';
import startCode from '@molstar/struct-own-build-example/src/start.ts?raw';
import code from '@molstar/struct-own-build-example/src/viewer.ts?raw';
import { start } from '@molstar/struct-own-build-example/start';
import genesUrl from '../../../../../../data/examples/p53-targets.tsv?url&no-inline';
import chromosomesUrl from '../../../../../../data/examples/grch38.chrom.sizes?url&no-inline';
import genesTable from '../../../../../../data/examples/p53-targets.tsv?raw';
import { hostPage } from './host-page.js';

// A viewer composed by its page, with a genome ring in its band (examples/struct-own-build).

const meta: Meta = { title: 'Embedding/Only what you use' };
export default meta;

/** Check: p53 on its DNA under a ring of the chromosomes, a line from TP53 to each gene; no Volume, no Animation. */
export const OnlyWhatYouUse: StoryObj = {
  name: 'Only what you use',
  render: () =>
    hostPage({
      html,
      start: (structure) => start({ structure, genes: genesUrl, chromosomes: chromosomesUrl }),
      file: '1tup.bcif',
      code: {
        'viewer.ts': code,
        'p53-targets.tsv': genesTable,
        'ring.ts': ring,
        'targets-format.ts': format,
        'start.ts': startCode,
      },
    }),
};
