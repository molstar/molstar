/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createStructCanvas } from '@molstar/struct-viewer/canvas';
import { mountSequenceBand } from '@molstar/struct-viewer/ui';
import { features } from './features.js';
import { type Gene, GeneList, readTable } from './genes.js';
import { Beside, colorOf, Proteins } from './proteins.js';
import { genomeRing } from './ring.js';

// #region files
const Data = '../../../data/examples';
/** What the page shows, and where it is: files here, as well the addresses of a service. */
export const Files = {
  structure: `${Data}/1tup.bcif`,
  genes: `${Data}/p53-targets.tsv`,
  chromosomes: `${Data}/grch38.chrom.sizes`,
};
// #endregion

const byId = (id: string) => document.getElementById(id)!;

/** p53 on its DNA, where in the genome the genes it switches on are, and what each does. */
export async function start(files: typeof Files = Files) {
  // #region place
  // two elements of the page: the molecule in one, the ring in the other; the rest is the page's own HTML
  const { plugin, dispose: end } = await createStructCanvas('molecule', { spec: { features }, scroll: 'page' });
  const band = mountSequenceBand(plugin, byId('ring'), { fit: true });
  // #endregion
  const { run } = plugin.commands;

  // #region load
  // the ring first: with one there, a structure loaded later does not put its own letters in its place
  // (a SeqViewSpec made here has no address, so those in it are said in full)
  const full = (file: string) => new URL(file, document.baseURI).href;
  const spec = genomeRing({ genes: full(files.genes), chromosomes: full(files.chromosomes) });
  await run('data.load-svs', { data: spec });
  // #endregion

  const ring = await plugin.models.sequence.viewer();
  // the page's own list, from the same table
  const genes = await readTable(files.genes);
  // (pressed again: back to p53)
  const list = new GeneList(byId('genes'), byId('about'), genes, (gene) => choose(gene === chosen ? undefined : gene));
  const proteins = new Proteins(plugin, { '1TUP': files.structure });
  let chosen: Gene | undefined;

  // #region choose
  const choose = (gene?: Gene) => {
    chosen = gene;
    list.show(gene);
    void showProtein(gene ?? genes[0]);
    ring.selection.clear();
    if (!gene) return;
    const place = `(sequence :name ${gene.chromosome})/(range :from ${gene.start} :to ${gene.end})`;
    ring.addresses.select(`/data/grch38/${place}`);
  };
  // #endregion
  // #region clicks
  // a press on the ring: the gene nearest to it on that chromosome (a gene is a hair wide there)
  const clicks = ring.selection.picked.listen((pick) => {
    const at = pick?.shown.parts[0];
    const far = (gene: Gene) => Math.abs(+gene.start - at!.ranges[0]);
    const near = genes.filter((gene) => at?.system.endsWith(`:name ${gene.chromosome})`));
    choose(near.sort((a, b) => far(a) - far(b))[0]);
  });
  // #endregion

  /** The protein a gene makes, and what is what in the picture. */
  const showProtein = async (gene: Gene) => {
    const say = (...said: [words: string, color?: string][]) =>
      byId('legend').replaceChildren(
        ...said.map(([words, color]) => {
          const line = Object.assign(document.createElement('span'), { textContent: words });
          if (color) line.style.setProperty('--is', color);
          return line;
        }),
      );
    const own: [string, string] = [gene.protein, colorOf(gene)];
    say(own, [`Loading ${gene.entry} …`]);
    try {
      if (!(await proteins.show(gene))) return;
    } catch {
      if (gene === (chosen ?? genes[0])) say(own, [`${gene.entry} could not be loaded. Press the gene to try again.`]);
      return;
    }
    const beside = gene.beside.split(';').filter(Boolean);
    say(own, ...beside.map((b): [string, string] => [b, b === 'DNA' ? Beside.DNA : Beside.other]), [
      gene.entry.startsWith('AF-') ? `${gene.entry}, predicted` : `PDB ${gene.entry}`,
    ]);
    await reset(300);
  };

  const reset = (durationMs?: number) => run('camera.frame', { padding: 0.05, durationMs });
  byId('reset').onclick = () => reset();
  choose(genes[0]);
  await plugin.settle();

  const dispose = async () => {
    clicks();
    band.dispose();
    await end();
  };
  return [{ plugin, reset, dispose }];
}
