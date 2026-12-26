/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The state tree in Scene's place (viewer › State tree): whether it shows, and what is kept of it while it does not.
// The viewer's, not Scene's view: it is turned on by a command while Scene is not mounted, and edits not updated outlive
// a closed Scene. DOM-free; the tree itself is a chunk (`views/state-tree/`), its model made here when it first draws.

import { listen, type ReadonlyState, State } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { Pieces, StructPieceId } from '../../pieces.js';
import type { StateTreePageModel } from '../state-tree/state-tree-model.js';
import { pickedGroup } from '../trajectory/frame-rows.js';
import { densityOf } from '../volume/volume-words.js';
import { placeOf } from './scene-other.js';
import type { SceneRow } from './scene-row.js';
import type { SceneTreeModel } from './scene-tree.js';

/** Scene's part id, and the section of it the state tree is (`view.open`). */
export const SceneViewId = 'core.tab.scene';
export const StateTreeSection = 'state-tree';
/** The toolbar's button: the piece a host changes or leaves out (viewer › Composition, Pieces). */
export const StateTreeButton = 'core.scene-toolbar.state-tree' satisfies StructPieceId;

/** What it needs of its host: the viewer, or a page's panels. */
export interface SceneStateTreeHost {
  readonly plugin: StructPlugin;
  readonly places: { readonly pieces: Pieces };
  /** Whether a view is a panel here (Scene: a tab, or mounted in a page's element): with no Scene there is none. */
  isPanel(id: string): boolean;
  /** Told as the person or a command picks a cell, or a form opens in its place; never of the pick it opens at. */
  picked?(): void;
}

export class SceneStateTree {
  readonly #on = new State(false);
  /** Whether it shows in place of the rows; off as the viewer starts. */
  readonly on: ReadonlyState<boolean> = this.#on.asReadonly;
  /** The cells that failed since it last showed. */
  #failed: ReadonlySet<string> = new Set();
  readonly #changed = new State(false);
  /** One of them has failed still: the button's mark. */
  readonly changed: ReadonlyState<boolean> = this.#changed.asReadonly;
  readonly #page = new State<StateTreePageModel | undefined>(undefined);
  /** Its model: while it shows, and after while edits in it are not updated. */
  readonly page: ReadonlyState<StateTreePageModel | undefined> = this.#page.asReadonly;
  /** Whether the plugin has a state tree and the host left it in: else no button, no section, no command. */
  readonly there: boolean;
  /** The Scene mounted now. */
  #scene: SceneTreeModel | undefined;
  /** What `show` asked for, until the model is there: the cell to open at, and what the pick then stands for in Scene. */
  #asked: { readonly at?: string; readonly from?: string; readonly move?: boolean } | undefined;
  /** The tree's pick that is Scene's already: another one is carried back (viewer › Scene › Between the two trees). */
  #from: string | undefined;
  #last: { readonly picked?: string; readonly query: string } | undefined;
  #shown = false;
  /** The cell it is being opened at: Scene's pick, nobody's move. */
  #opening: string | undefined;
  /** Its pick on its way to Scene's row: no pick of the person's there. */
  #carrying = false;
  get carrying(): boolean {
    return this.#carrying;
  }
  #offPicks = () => {};

  constructor(private readonly host: SceneStateTreeHost) {
    this.there =
      host.isPanel(SceneViewId) &&
      host.plugin.commands.get('state.get') !== undefined &&
      !host.places.pieces.out(StateTreeButton);
  }

  /** Scene's rows, while it is mounted; returns what takes them away. */
  bind(scene: SceneTreeModel): () => void {
    this.#scene = scene;
    return () => {
      if (this.#scene === scene) this.#scene = undefined;
    };
  }

  /** The row picked in Scene, in words: what Back returns to; none while none is picked. */
  get sceneRow(): ReadonlyState<string | undefined> | undefined {
    return this.#scene?.pickedLabel;
  }

  /**
   * The cell of the row picked in Scene: its node's; a row that is no cell of its own (a group, a Density, an entity)
   * its structure's; none when nothing is picked or no Scene is mounted.
   */
  get sceneCell(): string | undefined {
    const key = this.#scene?.picked.value;
    if (key === undefined) return undefined;
    const cell =
      densityOf(key) ??
      pickedGroup(key)?.structure ??
      placeOf(key)?.structure ??
      key.slice(0, (key + '/').indexOf('/'));
    return this.host.plugin.models.stateTree.has(cell) ? cell : undefined;
  }

  /** Shows it: at `cell`, else at Scene's pick, else as it was. */
  show(cell?: string): void {
    if (!this.there) return;
    // a cell a command names is to be seen
    if (cell !== undefined) this.host.picked?.();
    const own = this.sceneCell;
    // a cell asked for by name is not Scene's pick; asked for while it shows, it is a move like any other
    if (!this.on.value) {
      this.#asked = { at: cell ?? own, from: own };
      this.#from = this.#page.value?.picked.value;
    } else if (cell !== undefined) this.#asked = { at: cell, move: true };
    else if (own !== undefined) this.#asked = { at: own, from: own };
    this.#failed = new Set();
    this.#changed.set(false);
    this.#on.set(true);
    const page = this.#page.value;
    if (page && this.#shown) this.#open(page);
  }

  /** Back to Scene, its pick as it was. */
  back(): void {
    this.#on.set(false);
  }

  /** The button: on, or off with its pick carried to Scene's row of it. */
  toggle(): void {
    if (!this.on.value) return this.show();
    const cell = this.#page.value?.picked.value;
    const moved = cell !== this.#from;
    const scene = this.#scene;
    this.back();
    if (!scene || !moved || !cell || cell === this.sceneCell) return;
    this.#carrying = true;
    try {
      pickCell(scene, cell);
    } finally {
      this.#carrying = false;
    }
  }

  /** The cells that have failed, after a write, `more` of them since the last: marked while it does not show. */
  failing(now: ReadonlySet<string>, more: readonly string[]): void {
    if (!this.there || this.on.value || (!more.length && !this.#failed.size)) return;
    this.#failed = new Set([...this.#failed, ...more].filter((ref) => now.has(ref)));
    this.#changed.set(this.#failed.size > 0);
  }

  /**
   * Its model as it draws (the one kept, else `make`'s, as it was left); returned with whether its view is on screen
   * and what lets go of it.
   */
  mount(make: () => StateTreePageModel): {
    readonly model: StateTreePageModel;
    active(on: boolean): void;
    release(): void;
  } {
    let page = this.#page.value;
    if (!page) {
      page = make();
      const made = page;
      page.onFree = () => {
        if (!this.#shown) this.#release(made);
      };
      if (this.#last) {
        page.query.set(this.#last.query);
        // a cell gone meanwhile is not picked: its form would be asked for
        const { picked } = this.#last;
        if (picked !== undefined && this.host.plugin.models.stateTree.has(picked)) page.pick(picked);
      }
      this.#page.set(page);
      const picks = [
        listen(made.picked, () => {
          const ref = made.picked.value;
          if (ref !== undefined && ref !== this.#opening) this.host.picked?.();
        }),
        listen(made.adding, () => {
          if (made.adding.value) this.host.picked?.();
        }),
      ];
      this.#offPicks = () => {
        for (const off of picks) off();
      };
    }
    this.#shown = true;
    page.setActive(true);
    this.#open(page);
    return { model: page, active: (on) => page.setActive(on), release: () => this.#release(page) };
  }

  #open(page: StateTreePageModel) {
    const asked = this.#asked;
    this.#asked = undefined;
    if (!asked) return;
    // until it is opened at the cell, what was picked before is nobody's move
    if (!asked.move) this.#from = page.picked.value;
    if (asked.at === undefined) return;
    if (!asked.move) this.#opening = asked.at;
    void page.openAt(asked.at).then((there) => {
      this.#opening = undefined;
      if (there && !asked.move) this.#from = asked.from;
    });
  }

  /** Not drawn any more: kept, asleep, while it has edits; else only what was picked. */
  #release(page: StateTreePageModel) {
    this.#shown = false;
    if (this.#page.value !== page) return;
    if (page.held) return page.setActive(false);
    this.#last = { picked: page.picked.value, query: page.query.value };
    this.#offPicks();
    this.#page.set(undefined);
    page.dispose();
  }

  dispose(): void {
    this.#offPicks();
    this.#page.value?.dispose();
    this.#page.set(undefined);
  }
}

/** Picks Scene's row of `cell`, opened to; with no row of its own the nearest above it, with none Scene's pick stays. */
function pickCell(scene: SceneTreeModel, cell: string): void {
  const { models } = scene.host.plugin;
  for (let ref: string | undefined = cell; ref; ref = models.stateTree.get(ref)?.parent) {
    if (!models.scene.get(ref)) continue;
    if (!scene.rowOf(ref)) scene.closeSearch();
    openTo(scene, ref);
    // its own row, or the one that stands for it (an extension's row of what it made)
    if (scene.rowOf(ref) || scene.other.rowOf(ref)) return scene.pickAndReveal(ref);
  }
}

/**
 * The way to a node's row opened, from the root down: its nodes, the group of its structure or the section it is listed
 * in, and a list shown in full where it is past the first few. What does not lead to it is left as it was.
 */
function openTo(scene: SceneTreeModel, ref: string): void {
  const { models } = scene.host.plugin;
  const path: string[] = [ref];
  for (let p = models.scene.get(ref)?.parent; p; p = models.scene.get(p)?.parent) path.unshift(p);
  const seen = (from: number) => path.slice(from).some((id) => scene.rowOf(id));
  /** Whether a row opened, its list whole, shows the way on from `next`. */
  const leads = (row: SceneRow, next: number) => {
    const was = scene.isOpen(row);
    if (!was) scene.setOpen(row, true);
    if (seen(next)) return true;
    const all = scene.rows.value.find((r) => r.type === 'show-all' && !r.fewer && r.list === row.key);
    if (all) {
      scene.showAll(all.list!);
      if (seen(next)) return true;
      scene.showFewer(all.list!);
    }
    if (!was) scene.setOpen(row, false);
    return false;
  };
  if (!seen(0)) scene.rows.value.filter((r) => r.type === 'section' && r.expandable).some((r) => leads(r, 0));
  for (let i = 0; i < path.length - 1 && !scene.rowOf(ref); i++) {
    const row = scene.rowOf(path[i]);
    if (!row?.expandable) continue;
    // a structure's lists are its groups', any other row's its own
    if (row.kind === 'structure') {
      if (!scene.isOpen(row)) scene.setOpen(row, true);
      if (seen(i + 1)) continue;
      scene.rows.value
        .filter((r) => r.type === 'group' && r.structure === row.id && r.expandable)
        .some((g) => leads(g, i + 1));
    } else leads(row, i + 1);
  }
}
