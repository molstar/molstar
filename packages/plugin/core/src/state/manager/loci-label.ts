/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { PluginContext } from '@molstar/plugin/context';
import { Loci } from '@molstar/model/model/loci';
import { Representation } from '@molstar/graphics/repr/representation';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { arrayRemoveAtInPlace } from '@molstar/core/util/array';
import { config } from 'rxjs';

// any represents React element. For compatibility to including the type
export type LociLabel = string | any;
export type LociLabelProvider = {
  label: (loci: Loci, repr?: Representation<any>) => LociLabel | undefined;
  group?: (entry: LociLabel) => string;
  /** Labels from providers with higher priority are shown first */
  priority?: number;
};

/**
 * The labels of the current highlights, from the registered providers, sent on `behaviors.labels.highlight`. Made only
 * for a consumer. Why: a plugin that reads the providers itself (Struct*'s hover lines) would otherwise pay every
 * provider's label on every hover move (the Interactions part's, about 4 kB a move).
 *
 * - While the event has an observer (the classic UI's label), as before: each highlight (not a `noRender` one) is
 *   labelled then and sent as a fresh `{ labels }` object.
 * - While it has none, its value is one reused object, sent once (code polling its identity sees no change): its
 *   `labels` (a non-enumerable getter, so `JSON.stringify`, `structuredClone` and a console run no provider) are those
 *   of the current highlights, `noRender` marks included, made at the first read after a change with the providers'
 *   state at that read. A provider reading them while labelling gets the previous labels; a provider's throw is
 *   reported as an unhandled error is in rxjs (`config.onUnhandledError`, else thrown in a timeout), as the throw from
 *   a highlight was, and the read gets the previous labels.
 */
export class LociLabelManager {
  providers: LociLabelProvider[] = [];
  /** Registration counts by provider identity */
  private counts = new Map<LociLabelProvider, number>();

  /** Drops all providers and their counts. */
  clearProviders() {
    this.providers = [];
    this.counts.clear();
    this.isDirty = true;
    this.showLabels();
  }

  /** Providers have no key, so registration never conflicts. */
  findConflict(_provider: LociLabelProvider): string | undefined {
    return undefined;
  }

  /** Registering the same provider again increments its count. */
  addProvider(provider: LociLabelProvider) {
    const count = this.counts.get(provider);
    if (count !== undefined) {
      this.counts.set(provider, count + 1);
      return;
    }

    this.counts.set(provider, 1);
    this.providers.push(provider);
    this.providers.sort((a, b) => (b.priority || 0) - (a.priority || 0));
    this.isDirty = true;
    this.showLabels();
  }

  /** Decrements the count and removes the provider at zero; no-op for an unknown provider. */
  removeProvider(provider: LociLabelProvider) {
    const count = this.counts.get(provider);
    if (count === undefined) return;
    if (count > 1) {
      this.counts.set(provider, count - 1);
      return;
    }

    this.counts.delete(provider);
    this.providers = this.providers.filter((p) => p !== provider);
    this.isDirty = true;
    this.showLabels();
  }

  /**
   * Labels the current highlights again: for a provider whose label depends on more than the loci (what a linked view
   * hovers over the same residue) when that changed and the highlight did not. Nothing highlighted: nothing sent.
   */
  refresh() {
    if (this.locis.length === 0) return;
    this.isDirty = true;
    this.showLabels();
  }

  private locis: Representation.Loci[] = [];

  private mark(loci: Representation.Loci, action: MarkerAction) {
    // a loop, not `findIndex` with a closure: it runs on every highlight (a hover move) whoever reads the labels
    let idx = -1;
    for (let i = 0; i < this.locis.length; i++) {
      if (Representation.Loci.areEqual(loci, this.locis[i])) {
        idx = i;
        break;
      }
    }
    if (idx === -1 && action === MarkerAction.Highlight) {
      this.locis.push(loci);
      this.isDirty = true;
    } else if (idx !== -1 && action === MarkerAction.RemoveHighlight) {
      arrayRemoveAtInPlace(this.locis, idx);
      this.isDirty = true;
    }
  }

  private isDirty = false;
  private labels: LociLabel[] = [];
  private groupedLabels = new Map<string, LociLabel[]>();

  /**
   * The event sent while nobody observes `behaviors.labels.highlight`: its labels made when read, so the subject's value
   * stays true (a `.value` read, a later subscriber) and a plugin that reads its providers itself pays nothing a
   * highlight. One object, reused.
   */
  private readonly unobserved: { readonly labels: ReadonlyArray<LociLabel> } = Object.defineProperty(
    {} as { readonly labels: ReadonlyArray<LociLabel> },
    'labels',
    { get: () => this.readLabels(), enumerable: false },
  );

  /** Labelling now: a read from inside a provider gets the previous labels. */
  private labelling = false;

  /** The unobserved value's labels (class doc): never recursive, never throwing into the reader. */
  private readLabels(): ReadonlyArray<LociLabel> {
    try {
      return this.getLabels();
    } catch (e) {
      // the previous labels kept (`getLabels` swaps them in at its end); the next change labels again
      this.isDirty = false;
      reportUnhandled(e);
      return this.labels;
    }
  }

  /**
   * Sends the labels of the current highlights: made now for an observer (the classic UI's label, as before), else
   * made only when read (`unobserved`): a hover move with no consumer labels nothing.
   */
  private showLabels() {
    const subject = this.ctx.behaviors.labels.highlight;
    if (subject.observed) subject.next({ labels: this.getLabels() });
    // its value reads the current labels: sent once, not a highlight (rxjs's `next` makes a closure a call)
    else if (subject.value !== this.unobserved) subject.next(this.unobserved);
  }

  private getLabels() {
    // a provider reading the labels while they are made (either path) gets the previous ones
    if (this.isDirty && !this.labelling) {
      this.labelling = true;
      try {
        this.label();
      } finally {
        this.labelling = false;
      }
    }
    return this.labels;
  }

  /** The current highlights labelled (the class doc: grouped, a count when repeated), swapped in when done. */
  private label() {
    this.groupedLabels.clear();
    // a new array, swapped in when done: a read while labelling (or after a throw) gets the previous labels
    const labels: LociLabel[] = [];
    for (const provider of this.providers) {
      for (const loci of this.locis) {
        if (Loci.isEmpty(loci.loci)) continue;
        const label = provider.label(loci.loci, loci.repr);
        if (label) {
          const hash = provider.group ? provider.group(label) : label.toString();
          const group = this.groupedLabels.get(hash);
          if (group) group.push(label);
          else this.groupedLabels.set(hash, [label]);
        }
      }
    }
    this.groupedLabels.forEach((group, hash) => {
      const count = group.length;
      const entry = count > 1 && group[0] !== group[1] ? hash : group[0];

      labels.push(count === 1 ? entry : `${entry} <small>|| \u00D7 ${count}</small>`);
    });
    this.labels = labels;
    this.isDirty = false;
  }

  constructor(public ctx: PluginContext) {
    ctx.managers.interactivity.lociHighlights.addProvider((loci, action, noRender) => {
      if (this.providers.length === 0) return;

      this.mark(loci, action);
      if (!noRender) this.showLabels();
    });
  }
}

/** As rxjs reports an error thrown in a subscriber (where a highlight's labelling threw before): asynchronously. */
function reportUnhandled(e: unknown) {
  setTimeout(() => {
    if (config.onUnhandledError) config.onUnhandledError(e);
    else throw e;
  });
}
