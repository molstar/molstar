/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Effects, genomeRing } from './ring.js';
import { createViewer } from './viewer.js';

// #region files
const Data = '../../../data/examples';
/** What the page shows, and where it is: files here, as well the addresses of a service. */
export const Files = {
  structure: `${Data}/1tup.bcif`,
  genes: `${Data}/p53-targets.tsv`,
  chromosomes: `${Data}/grch38.chrom.sizes`,
};
// #endregion

/** p53 on its DNA, where in the genome the genes it switches on are, and what each does. */
export async function start(files: typeof Files = Files) {
  const { plugin, viewer } = await createViewer(document.getElementById('viewer')!);
  // #region load
  await plugin.commands.run('data.load-url', { url: files.structure });
  // (a SeqViewSpec made here has no address, so those in it are said in full)
  const full = (file: string) => new URL(file, document.baseURI).href;
  const spec = genomeRing({ genes: full(files.genes), chromosomes: full(files.chromosomes) });
  await plugin.commands.run('data.load-svs', { data: spec });
  // #endregion

  // the page's own list, from the same table: a gene chosen in either is shown in both
  const ring = await plugin.models.sequence.viewer();
  const genes = await readTable(files.genes);
  const buttons = genes.map((gene) => {
    const button = Object.assign(document.createElement('button'), { type: 'button', textContent: gene.gene });
    button.style.setProperty('--effect', Effects[gene.effect as keyof typeof Effects]);
    button.onclick = () => choose(gene);
    return button;
  });
  // #region choose
  const choose = (gene?: Gene) => {
    ring.selection.clear();
    if (gene) {
      const place = `(sequence :name ${gene.chromosome})/(range :from ${gene.start} :to ${gene.end})`;
      ring.addresses.select(`/data/grch38/${place}`);
    }
    genes.forEach((g, i) => void buttons[i].setAttribute('aria-pressed', `${g === gene}`));
    document.getElementById('about')!.textContent = gene
      ? `${gene.gene}: ${gene.about}.`
      : 'Press a gene, here or on the ring.';
  };
  // #endregion
  document.getElementById('genes')!.replaceChildren(...buttons);
  choose();
  // the ring has taken its room: the structure is framed in what is left
  await plugin.settle();
  await plugin.commands.run('camera.reset', {});
  // #region clicks
  const clicks = ring.selection.picked.listen((pick) => {
    const at = pick?.shown.parts[0];
    choose(
      genes.find(
        (g) => at?.system.endsWith(`:name ${g.chromosome})`) && +g.start <= at.ranges[1] && +g.end >= at.ranges[0],
      ),
    );
  });
  // #endregion

  const dispose = async () => {
    clicks();
    viewer.dispose();
    await plugin.dispose();
  };
  return [{ plugin, viewer, dispose }];
}

type Gene = Record<string, string>;

/** A table with a header, a row an object. */
async function readTable(url: string): Promise<Gene[]> {
  const [head, ...rows] = (await (await fetch(url)).text())
    .trim()
    .split(/\r?\n/)
    .map((line) => line.split('\t'));
  return rows.map((row) => Object.fromEntries(head.map((name, i) => [name, row[i]])));
}
