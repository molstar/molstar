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
import type { Ref, SceneNode, StructPlugin, StructResult } from '@molstar/struct-plugin';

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
      const kids = source.children(n.id).map(item);
      const made = { key: n.id, node: true, kids };
      this.#byKey.set(n.id, made);
      return made;
    };
    const items: CascadeItem[] = [];
    for (const r of roots) {
      if (r.kind === 'structure') {
        // the group's own eye is no cell's: it is shown, and its components decide
        const key = `${r.id}/components`;
        shown.add(key);
        const group = { key, node: false, kids: source.children(r.id, 'components').map(item) };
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
   * A press on the row's eye: show every node under it when one is hidden, else hide them all, in one group (one undo
   * step, the person's); only the nodes that differ run.
   */
  async run(
    plugin: StructPlugin,
    scene: { get(id: Ref): SceneNode | undefined },
    key: string,
    label: string,
  ): Promise<unknown> {
    const press = this.press(key);
    if (!press) return;
    const todo = press.nodes.filter((id) => scene.get(id)?.visible !== press.show);
    if (todo.length === 0) return;
    return (plugin.commands as unknown as Grouped).group(
      `${press.show ? 'Show' : 'Hide'} ${label}`,
      async (scope) => {
        for (const node of todo) {
          const r = await scope.run('scene.set-visibility', { node, visible: press.show });
          if (!r.ok) throw new Error(r.message);
        }
      },
      undefined,
      { origin: 'person' },
    );
  }
}

interface Grouped {
  group(
    label: string,
    fn: (scope: { run(id: string, args: object): Promise<StructResult> }) => Promise<void>,
    hooks: undefined,
    options: { origin: 'person' },
  ): Promise<StructResult>;
}
