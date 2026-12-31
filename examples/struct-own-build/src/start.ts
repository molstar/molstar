/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { genomeRing } from './ring.js';
import { createViewer } from './viewer.js';

const Data = '../../../data/examples';
/** What the page shows, and where it is. */
export const Files = {
  structure: `${Data}/1tup.bcif`,
  genes: `${Data}/p53-targets.tsv`,
  chromosomes: `${Data}/grch38.chrom.sizes`,
};

/** p53 on its DNA in the viewer, a genome ring in its band. */
export async function start(files: typeof Files = Files) {
  const { plugin, viewer } = await createViewer(document.getElementById('viewer')!);
  // (a SeqViewSpec made here has no address, so those in it are said in full)
  const full = (file: string) => new URL(file, document.baseURI).href;
  const spec = genomeRing({ genes: full(files.genes), chromosomes: full(files.chromosomes) });
  // (first: with a ring there, a structure loaded later does not put its own letters in its place)
  await plugin.commands.run('data.load-svs', { data: spec });
  await plugin.commands.run('data.load-url', { url: files.structure });
  // the ring has taken its room: the structure is framed in what is left
  await plugin.settle();
  await plugin.commands.run('camera.reset', {});

  const dispose = async () => {
    viewer.dispose();
    await plugin.dispose();
  };
  return [{ plugin, viewer, dispose }];
}
