/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Address, StructPlugin } from '@molstar/struct-plugin';
import type { Gene } from './genes.js';
import { Effects } from './ring.js';

export const Beside = { DNA: '#e0a83c', other: '#c3cad6' };
export const colorOf = (gene: Gene) => Effects[gene.effect as keyof typeof Effects].color;

/** What each gene makes, as a structure: loaded when it is first asked for, and kept. */
export class Proteins {
  private readonly loaded = new Map<string, Promise<string>>();
  private asked?: Gene;

  constructor(
    private readonly plugin: StructPlugin,
    /** An entry that is a file of the page; the others come from the PDB and AlphaFold DB. */
    private readonly files: Readonly<Record<string, string>>,
  ) {}

  /** Shows one and no other; false when another was asked for meanwhile. */
  async show(gene: Gene): Promise<boolean> {
    this.asked = gene;
    const shown = await this.get(gene);
    if (this.asked !== gene) return false;
    for (const other of this.loaded.values()) {
      const node = await other.catch(() => undefined);
      if (node) await this.plugin.commands.run('scene.set-visibility', { node, visible: node === shown });
    }
    return this.asked === gene;
  }

  private get(gene: Gene): Promise<string> {
    let loading = this.loaded.get(gene.entry);
    if (!loading) {
      this.loaded.set(gene.entry, (loading = this.load(gene)));
      // one that did not come is asked for again
      loading.catch(() => this.loaded.delete(gene.entry));
    }
    return loading;
  }

  private fetch(entry: string) {
    const { run } = this.plugin.commands;
    if (this.files[entry]) return run('data.load-url', { url: this.files[entry] });
    const model = entry.startsWith('AF-');
    return run('data.load-entry', model ? { source: 'afdb', ids: entry.slice(3) } : { ids: entry });
  }

  private async load(gene: Gene): Promise<string> {
    // #region gene-protein
    const done = await this.fetch(gene.entry);
    if (!done.ok) throw new Error(done.message);
    const { structures } = done.value!;

    const color = (select: Address, color: string) =>
      this.plugin.commands.run('representation.color', { target: { structures, select }, color });
    await color({ all: true }, Beside.other);
    await color({ keyword: 'nucleic' }, Beside.DNA);
    await color({ address: gene.chains.replaceAll(',', ', ') }, colorOf(gene));
    // #endregion
    return structures[0];
  }
}
