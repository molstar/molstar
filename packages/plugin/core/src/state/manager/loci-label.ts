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
 * for a consumer: each highlight while the event has an observer (the classic UI's label), else when its value's
 * `labels` is read. Why: a plugin that reads the providers itself (Struct*'s hover lines) would otherwise pay every
 * provider's label on every hover move (the Interactions part's, about 4 kB a move).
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
    { get: () => this.getLabels(), enumerable: true },
  );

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
    if (this.isDirty) {
      this.groupedLabels.clear();
      this.labels.length = 0;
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
      this.labels.length = 0;
      this.groupedLabels.forEach((group, hash) => {
        const count = group.length;
        const entry = count > 1 && group[0] !== group[1] ? hash : group[0];

        this.labels.push(count === 1 ? entry : `${entry} <small>|| \u00D7 ${count}</small>`);
      });
      this.isDirty = false;
    }
    return this.labels;
  }

  constructor(public ctx: PluginContext) {
    ctx.managers.interactivity.lociHighlights.addProvider((loci, action, noRender) => {
      if (this.providers.length === 0) return;

      this.mark(loci, action);
      if (!noRender) this.showLabels();
    });
  }
}
