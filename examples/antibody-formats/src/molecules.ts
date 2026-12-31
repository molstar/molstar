/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin, StructResult, TargetInput } from '@molstar/struct-plugin';
import { colorOf, Colors, type Format, type Formats, isModelled, partOf, partsOf } from './formats.js';

/** A format in the scene. */
export interface Molecule {
  /** Its node in the scene. */
  readonly structure: string;
  /** What is shown of it: the antibody's chains, and the HER2 it came with. */
  readonly antibody: readonly string[];
  readonly target?: string;
  /** How its heavy domain lies on the reference's: Å, over how many residues. */
  readonly fit?: { readonly rmsd: number; readonly paired: number };
  /** Residues of a chain, by their numbers in its sequence. */
  at(chain: string, from: number, to?: number): TargetInput;
}

/** What a command gave; one that failed says why. */
function got<T>(result: StructResult<T>): T {
  if (!result.ok) throw new Error(result.message);
  return result.value!;
}

/** The molecules, each loaded when it is first asked for and laid on the reference by the domain they all have. */
export class Molecules {
  private readonly loaded = new Map<string, Promise<Molecule>>();

  constructor(
    private readonly plugin: StructPlugin,
    private readonly all: Formats,
    private readonly folder: string,
  ) {}

  get reference() {
    return this.all.formats.find((f) => f.id === this.all.reference)!;
  }

  get(format: Format): Promise<Molecule> {
    let loading = this.loaded.get(format.id);
    if (!loading) {
      loading = this.load(format);
      this.loaded.set(format.id, loading);
      // one that did not come is asked for again
      loading.catch(() => this.loaded.delete(format.id));
    }
    return loading;
  }

  /** One format, with HER2 or without it: the reference's, unless the format has its own. */
  async show(format: Format, withTarget: boolean) {
    const [reference, shown] = await Promise.all([this.get(this.reference), this.get(format)]);
    const target = shown.target ?? reference.target;
    const { run } = this.plugin.commands;
    for (const other of this.loaded.values()) {
      const { antibody, target: own } = await other;
      for (const ref of antibody) await run('component.set-visibility', { ref, visible: antibody === shown.antibody });
      if (own) await run('component.set-visibility', { ref: own, visible: withTarget && own === target });
    }
    return shown;
  }

  private async load(format: Format): Promise<Molecule> {
    const { run } = this.plugin.commands;
    // #region load
    const file = await run('data.load-url', { url: `${this.folder}/${format.file}`, preset: 'empty' });
    const [structure] = got(file).structures;
    if (format.assembly) await run('structure.set-assembly', { structure, assembly: format.assembly });
    // #endregion
    const at: Molecule['at'] = (chain, from, to = from) => ({
      structures: [structure],
      select: { address: `${chain}:${from}-${to}`, numbering: 'label' },
    });
    const fit = format === this.reference ? undefined : await this.superpose(format, structure, at);

    // #region look
    const drawn = async (chain: string, type: string, color: string, params?: object) => {
      const target: TargetInput = { structures: [structure], select: { address: chain, numbering: 'label' } };
      const component = await run('component.add', { target, label: `Chain ${chain}` });
      await run('representation.set', { target, type, params });
      await run('representation.color', { target, color });
      return got(component).ref;
    };
    const antibody: string[] = [];
    for (const { id } of format.chains) antibody.push(await drawn(id, 'cartoon', Colors.other));
    for (const { chain, domain } of partsOf(format).filter(isModelled))
      await run('representation.color', { target: at(chain.id, domain.from, domain.to), color: colorOf(domain) });
    for (const { chain, domain } of partsOf(format).filter((p) => p.domain.of === 'trastuzumab' && isModelled(p)))
      for (const [from, to] of Object.values(this.all.loops[domain.kind as 'VH' | 'VL'])) {
        const start = domain.from - 1;
        await run('representation.color', { target: at(chain.id, start + from, start + to), color: Colors.loops });
      }
    // #endregion
    const chain = format === this.reference ? this.all.target.chain : format.own;
    const target = chain && (await drawn(chain, 'gaussian-surface', Colors.target, { alpha: 0.55 }));
    return { structure, antibody, target, fit, at };
  }

  // #region superpose
  /** By the heavy domain of the site: every model has it, in whichever chain it is. */
  private async superpose(format: Format, structure: string, at: Molecule['at']) {
    const reference = await this.get(this.reference);
    const there = partOf(this.reference, 'VH', 'trastuzumab')!;
    const here = partOf(format, 'VH', 'trastuzumab')!;
    const done = await this.plugin.commands.run('superposition.by-chains', {
      reference: reference.structure,
      structures: [reference.structure, structure],
      targets: {
        [reference.structure]: reference.at(there.chain.id, there.domain.from, there.domain.to),
        [structure]: at(here.chain.id, here.domain.from, here.domain.to),
      },
      fit: 'pruned',
    });
    return got(done).results[0].pruned;
  }
  // #endregion
}
