/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The applied style layers of some structures as `@molstar/ui`'s layer list (layer-row spec): one model for every view
// listing them (viewer › Selection, the Color section; viewer › Looks, Styles' layers in the command menu), each action
// one of the four layer commands (`representation.update-layer`, `move-layer`, `remove-layer`, `clear-layers`).

import { listen, type ReadonlyState, State } from '@molstar/core/reactive';
import { type LayerItem, LayerListModel } from '@molstar/ui/components/layer-row/layer-list-model';
import type { Ref, StructPlugin, StructResult } from '@molstar/struct-plugin';

/** How a list runs its commands: a run with an optional gesture (one history step a drag), and Clear all's group. */
export interface LayerListRuns {
  run(id: string, args: object, gesture?: string): Promise<StructResult>;
  /** Clear all: every structure's layers, one step. */
  clear(structures: readonly Ref[]): Promise<StructResult>;
}

/** The layers of the structures `where` names, in their order, each with its words ("1CBS A:7"); `model` the list's. */
export class StructLayerList {
  readonly layers: ReadonlyState<readonly LayerItem[]>;
  readonly model: LayerListModel;
  readonly #off: (() => void)[] = [];

  constructor(
    plugin: Pick<StructPlugin, 'models'>,
    where: ReadonlyState<readonly Ref[]>,
    label: (ref: Ref) => string,
    runs: LayerListRuns,
  ) {
    const looks = plugin.models.looks;
    const lists = new State<readonly ReadonlyState<readonly unknown[]>[]>([]);
    const flat = new State<readonly LayerItem[]>([]);
    const read = () =>
      flat.set(
        lists.value.flatMap((s) =>
          (s.value as readonly { ref: Ref; kind: string; value: unknown; where: string; structure: Ref }[]).map(
            (l) => ({
              ref: l.ref,
              kind: l.kind,
              value: l.value,
              // the layer's own words (its atoms as an address, plugin › Themes › Layers)
              where: `${label(l.structure)} ${l.where}`,
              // layers are ordered per structure
              group: l.structure,
            }),
          ),
        ),
      );
    let subs: (() => void)[] = [];
    const onLists = lists.subscribe((all) => {
      for (const s of subs) s();
      subs = all.map((s) => listen(s, read));
      read();
    });
    const onWhere = where.subscribe((refs) => lists.set(looks ? refs.map((r) => looks.layers(r)) : []));
    this.#off.push(
      () => onWhere.unsubscribe(),
      () => onLists.unsubscribe(),
      () => {
        for (const s of subs) s();
      },
    );
    this.layers = flat.asReadonly;
    this.model = new LayerListModel(this.layers, {
      update: (ref, value, gesture) => void runs.run('representation.update-layer', { ref, value }, gesture),
      move: (ref, to) => void runs.run('representation.move-layer', { ref, to }),
      remove: (ref) => void runs.run('representation.remove-layer', { ref }),
      clear: () => void runs.clear(where.value),
    });
  }

  dispose() {
    for (const off of this.#off) off();
    this.#off.length = 0;
  }
}
