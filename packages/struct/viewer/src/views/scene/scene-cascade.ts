/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's eyes as a cascade (viewer › Scene › Tree, ui tree §2): the eye of a parent row (the Components group, a
// component, a volume, a particle list) reads shown only while it and everything under it is shown, and a press shows
// or hides all of them in one group. The items are made by the tree's flatten, from what it already watches.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { type CascadePress, type CascadeShown, cascadeShown } from '@molstar/ui/components/tree/tree';
import type { Ref, SceneNode, StructResult } from '@molstar/struct-plugin';

/** A row of the cascade: a scene node, or a structure's Components group (`node` unset). */
export interface CascadeItem {
  readonly key: string;
  readonly node: boolean;
  readonly kids: readonly CascadeItem[];
}

/** What the cascade reads of the scene: a node's children (a group's), a node's current state (both watched by the caller). */
export interface CascadeSource {
  children(id: Ref, group?: string): readonly SceneNode[];
  node(id: Ref): SceneNode | undefined;
}

/** The kinds whose rows are parents of the cascade. */
const ParentKinds: ReadonlySet<string> = new Set(['component', 'volume', 'particles']);

/** Whether a row stands in the cascade: its eye reads `SceneCascade.shown`, its press is `press`. */
export const inCascade = (kind: string | undefined, group: string | undefined): boolean =>
  (kind !== undefined && ParentKinds.has(kind)) || group === 'components';

export class SceneCascade {
  readonly #items = new State<readonly CascadeItem[]>([]);
  readonly #shown = new State<ReadonlySet<string>>(new Set());
  readonly #byKey = new Map<string, CascadeItem>();
  readonly #cascade: CascadeShown<CascadeItem> = cascadeShown(
    this.#items,
    this.#shown,
    (i) => i.key,
    (i) => i.kids,
  );

  /** The keys whose row reads shown: itself and everything under it shown. */
  readonly shown: ReadonlyState<ReadonlySet<string>> = this.#cascade.shown;

  /** The cascade made again from the scene's structures and roots (the tree's flatten calls it). */
  sync(roots: readonly SceneNode[], source: CascadeSource) {
    const shown = new Set<string>();
    this.#byKey.clear();
    const item = (n: SceneNode): CascadeItem => {
      if ((source.node(n.id) ?? n).visible) shown.add(n.id);
      // a particle list's cell box is a helper, not content: its eye is its own row's, never the list's
      const kids = source
        .children(n.id)
        .filter((c) => c.kind !== 'particles-cell')
        .map(item);
      const made = { key: n.id, node: true, kids };
      this.#byKey.set(n.id, made);
      return made;
    };
    const items: CascadeItem[] = [];
    for (const r of roots) {
      if (r.kind === 'structure') {
        // the group's own eye is no cell's: its components decide; with none it has no eye (tree spec: a parent with
        // nothing under it reads its own key)
        const key = `${r.id}/components`;
        const kids = source.children(r.id, 'components').map(item);
        if (kids.length) shown.add(key);
        const group = { key, node: false, kids };
        this.#byKey.set(key, group);
        items.push(group);
      } else if (ParentKinds.has(r.kind)) items.push(item(r));
    }
    this.#items.set(items);
    this.#shown.set(shown);
  }

  /** What a press on the row's eye asks: the nodes to show or hide (never the group's own key), or none. */
  press(key: string): (CascadePress & { readonly nodes: readonly string[] }) | undefined {
    const item = this.#byKey.get(key);
    if (!item) return undefined;
    const p = this.#cascade.press(item);
    return { ...p, nodes: p.keys.filter((k) => this.#byKey.get(k)?.node) };
  }

  /**
   * A press on the row's eye: show every node under it when one is hidden, else hide them all, as one gesture of the
   * app's own `run` (one undo step while the command is a commit, none when it is view state: as a leaf's); only the
   * nodes that differ run. All are asked at once, in tree order, so no other run is queued between them (it would end
   * the gesture and make a second step); the gesture ends when they have run.
   */
  async run(
    run: (id: string, args: object, options: { gesture: string }) => Promise<StructResult>,
    end: (gesture: string) => void,
    scene: { get(id: Ref): SceneNode | undefined },
    key: string,
    say?: (gesture: string, show: boolean) => (() => void) | undefined,
  ): Promise<unknown> {
    const press = this.press(key);
    if (!press) return;
    const todo = press.nodes.filter((id) => scene.get(id)?.visible !== press.show);
    const gesture = `scene.cascade:${key}:${++this.#serial}`;
    // the status line says the row pressed, once: `say` registers the gesture's words for its runs
    const done = say?.(gesture, press.show);
    try {
      return await Promise.all(
        todo.map((node) => run('scene.set-visibility', { node, visible: press.show }, { gesture })),
      );
    } finally {
      done?.();
      end(gesture);
    }
  }
  #serial = 0;
}
