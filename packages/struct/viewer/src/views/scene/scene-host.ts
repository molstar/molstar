/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What Scene's two halves are over (viewer › Hosts › Panels alone, Scene in two): the state tree's and Animation's state,
// the editors, the rows' model and the inspector's. In a viewer one view has both halves; in a page the lower one may be
// in an element of its own, so what they share is the page's `ui`'s, and either may come first or go.

import { listen, type ReadonlyState, State } from '@molstar/core/reactive';
import type { ParamsEditors } from '@molstar/ui/forms/params/params-editors';
import { followFailing } from '../../changed-marks.js';
import { menuRows } from '../../menu-rows.js';
import type { PanelContext, PanelHost } from '../../panels/panel.js';
import { placeEditors } from '../../places.js';
import { intoView } from '../into-view.js';
import { sequenceOf } from '../sequence/sequence-band.js';
import { rowKind } from './row-actions.js';
import { AnimationSection, SceneAnimation } from './scene-animation.js';
import { SceneInspectorModel } from './scene-inspector.js';
import { SceneStateTree, SceneViewId, StateTreeSection } from './scene-state-tree.js';
import { SceneTreeModel } from './scene-tree.js';

/** The lower half in an element of its own (`core.scene.inspector`). */
export const SceneInspectorId = 'core.scene.inspector';

/** What Scene keeps while it is not mounted: the host's, one of each. */
export interface SceneKept {
  readonly stateTree: SceneStateTree;
  readonly animation: SceneAnimation;
  /** The one editor registry its forms draw with (viewer › Places, Editor). */
  readonly editors: ParamsEditors;
}

/** What Scene's views read of what they are in: a viewer, or a page's panels. */
export interface SceneHost extends PanelHost, SceneKept {}

export interface SceneContext extends PanelContext {
  readonly viewer: SceneHost;
}

/** What `host` keeps of Scene, made at its first ask; `isPanel`: a viewer's answer (Scene may be left out of it). */
export function sceneKept(
  host: Pick<PanelHost, 'plugin' | 'places' | 'shared'>,
  isPanel: (id: string) => boolean = (id) => id === SceneViewId,
): SceneKept {
  const { plugin, places, shared } = host;
  const animation = shared.of('scene.animation', () => new SceneAnimation({ plugin, places, isPanel }));
  return {
    animation,
    // a cell picked in the state tree shows in the lower half, as a row does
    stateTree: shared.of(
      'scene.state-tree',
      () => new SceneStateTree({ plugin, places, isPanel, picked: () => animation.hide() }),
    ),
    editors: shared.of('scene.editors', () => placeEditors(plugin, places.editors)),
  };
}

/** A panel's context as Scene's views take it. */
export const sceneContext = (ctx: PanelContext): SceneContext =>
  Object.assign(Object.create(ctx) as SceneContext, {
    viewer: Object.assign(Object.create(ctx.viewer) as SceneHost, sceneKept(ctx.viewer)),
  });

/** Shows what a section of Scene names (`view.open`); true where that is all of it: of the rows' own, the rows show. */
export function showSection({ stateTree, animation }: SceneKept, section: string, node?: string): boolean {
  if (section === StateTreeSection) stateTree.show(node);
  // under the rows or the state tree, whichever shows (viewer › Animation)
  else if (section === AnimationSection) animation.show();
  else {
    stateTree.back();
    animation.hide();
    return false;
  }
  return true;
}

/** The rows and the inspector of the picked one, for both halves. */
export class SceneModels {
  readonly tree: SceneTreeModel;
  readonly inspector: SceneInspectorModel;
  /** Whether the lower half is drawn in its own element: once no edit is open. */
  readonly apart: ReadonlyState<boolean>;
  /** Scene's element, and the lower half's own, while each is mounted. */
  rows: HTMLElement | undefined;
  half: HTMLElement | undefined;
  #bringing = () => {};
  #opened: unknown;
  readonly #off: (() => void)[] = [];

  constructor(readonly host: SceneHost) {
    const { plugin, places, stateTree, animation } = host;
    const tree = new SceneTreeModel({
      plugin,
      places: places.model,
      pieces: places.pieces,
      run: this.run,
      say: (text) => host.status.post(text),
      rows: (row, node) =>
        menuRows(host, 'node-menu', {
          row: { kind: rowKind(row)!, key: row.key, ...(row.structure ? { structure: row.structure } : {}) },
          ...(node ? { node } : {}),
        }),
      // a row's "loading" waits as the busy overlay does (`viewerSpec.busy.showAfterMs`)
      ...(host.spec.busy?.showAfterMs !== undefined ? { pendingAfterMs: host.spec.busy.showAfterMs } : {}),
    });
    this.tree = tree;
    this.inspector = new SceneInspectorModel({ plugin, run: this.run }, tree.picked, (id) => tree.node(id));
    this.#off.push(
      // the state tree in the rows' place (viewer › State tree): it opens at the picked row's cell
      stateTree.bind(tree),
      // a row picked, here or from elsewhere, shows its inspector; what plays goes on (viewer › Animation)
      listen(tree.picked, () => {
        if (tree.picked.value !== undefined && !stateTree.carrying) animation.hide();
      }),
    );
    this.apart = this.#followApart();
    // a viewer marks its tab too (`changed-marks.ts`)
    if (host.apart) this.#off.push(followFailing(plugin, stateTree));
  }

  /** As the person's, a drag's runs one gesture (one undo step, `coalesce`). */
  readonly run: PanelHost['run'] = (id, args, options) => this.host.run(id, args, options);

  #followApart(): ReadonlyState<boolean> {
    const asked = this.host.apart?.(SceneInspectorId);
    const apart = new State(asked?.value ?? false);
    if (asked) {
      let gone = false;
      const follow = () => {
        if (!asked.value) return apart.set(false);
        // a field that goes takes its open edit back (ui's field §3): the one under the person's hand stays until let go
        void this.host.plugin.commands.transactions.idle().then(() => !gone && apart.set(asked.value));
      };
      const off = listen(asked, follow);
      this.#off.push(() => {
        gone = true;
        off();
      });
    }
    return apart.asReadonly;
  }

  /** Scene shown at a section (`view.open`), about `subject`: each is acted on once. */
  open(section: string, subject: unknown): void {
    const node = subject === this.#opened ? undefined : (subject as { node?: string } | undefined)?.node;
    this.#opened = subject;
    // the view menu's Sequence (viewer › Sequence): the band's structure's row
    if (!showSection(this.host, section, node) && section === 'sequence')
      pickSequenceRow(this.tree, sequenceOf(this.host.plugin)?.structure.value);
    // in a page either half may be scrolled away
    if (this.host.apart) this.#bring(this.half ?? this.rows);
  }

  /**
   * What a person opens from `rows` (a row or a cell picked, Animation, the State tree) comes into view where it is
   * drawn: in a page either half may be below the window. A pick made elsewhere (the canvas, a
   * script) moves nothing, nor do the arrows, which walk the rows.
   */
  bringsWhatOpens(rows: HTMLElement): () => void {
    const { animation, stateTree } = this.host;
    const now = () => [
      this.tree.picked.value,
      animation.on.value || undefined,
      stateTree.on.value || undefined,
      stateTree.page.value?.picked.value,
    ];
    const press = (e: Event) => {
      if (e instanceof KeyboardEvent && e.key !== 'Enter' && e.key !== ' ') return;
      const was = now();
      // a frame later: a microtask of a real press runs before the tree's own listener
      requestAnimationFrame(() => {
        const after = now();
        if (after.some((x, i) => x !== undefined && x !== was[i])) this.#bring(this.half ?? this.#under() ?? this.rows);
      });
    };
    for (const type of ['click', 'keydown']) rows.addEventListener(type, press, true);
    return () => {
      for (const type of ['click', 'keydown']) rows.removeEventListener(type, press, true);
    };
  }

  /** The lower half's room under the rows, of the tree that shows; none before its code is there. */
  #under(): HTMLElement | undefined {
    const tree = this.host.stateTree.on.value ? '[data-scene-state-tree]' : '[data-scene-rows]';
    return this.rows?.querySelector(`${tree} [data-scene-under]`)?.parentElement ?? undefined;
  }

  #bring(el: HTMLElement | undefined) {
    this.#bringing();
    if (el) this.#bringing = intoView(el);
  }

  dispose(): void {
    this.#bringing();
    for (const off of this.#off.splice(0)) off();
    this.tree.dispose();
    this.inspector.dispose();
  }
}

/** The Sequence row of `structure` picked (its inspector below), else the first shown one; none shown: nothing. */
export function pickSequenceRow(tree: SceneTreeModel, structure: string | undefined): void {
  const rows = tree.rows.value.filter((r) => r.type === 'group' && r.group === 'sequence');
  const row = rows.find((r) => r.structure === structure) ?? rows[0];
  if (row) tree.pickNode(row.key);
}
