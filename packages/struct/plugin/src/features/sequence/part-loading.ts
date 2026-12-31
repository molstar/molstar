/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The lazy sequence parts of a composition, loading (plugin › Sequence › Parts): each fetched once, when a spec first
// asks for it, and registered with the plugin's Seq* viewer, which draws again with it.

import type { Node } from '@molstar/core/repr/tree';
import { codeMessage } from '../../reporting/codes.js';
import type { StructIssue } from '../../reporting/log.js';
import { type LazySequencePart, partsOf, type SequencePart } from './part.js';

export class SequencePartLoading {
  /** Each part's load, in flight or done; a failed one is taken out. */
  readonly #loads = new Map<string, Promise<void>>();
  readonly #done = new Set<string>();
  readonly #failed = new Set<string>();

  constructor(
    readonly parts: readonly LazySequencePart[],
    private readonly register: (part: SequencePart) => Promise<unknown>,
  ) {}

  /**
   * Loads what `root` asks for and resolves to what could not be loaded; undefined when there is nothing to wait for. A
   * part that failed is fetched again only with `again` (a load a person asked for, never each change of the spec).
   */
  ready(root: Node, again: boolean): Promise<StructIssue[]> | undefined {
    if (this.#done.size === this.parts.length) return undefined;
    const needed = partsOf(root, this.parts).filter((p) => !this.#done.has(p.id) && (again || !this.#failed.has(p.id)));
    if (!needed.length) return undefined;
    return Promise.all(needed.map((p) => this.#load(p))).then((r) => r.filter((i) => i !== undefined));
  }

  async #load(part: LazySequencePart): Promise<StructIssue | undefined> {
    let load = this.#loads.get(part.id);
    if (!load) {
      this.#failed.delete(part.id);
      // a throw at once is a failure as a rejection is
      load = (async () => {
        await this.register(await part.load());
        this.#done.add(part.id);
      })();
      this.#loads.set(part.id, load);
    }
    try {
      await load;
      return undefined;
    } catch (e) {
      this.#loads.delete(part.id);
      this.#failed.add(part.id);
      const code = 'struct.sequence.part-failed';
      const reason = e instanceof Error ? e.message : String(e);
      return { code, severity: 'error', message: codeMessage(code, { part: part.title, message: reason }) };
    }
  }
}
