/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The effects' order (viewer › Looks › Canvas settings, What the canvas draws), with no DOM: the output chain's effects
// the canvas lists, in the order they run by the look's `effectOrder` over the canvas's own (the engine's
// `postprocessing.priority`: lower runs earlier where the effects' stages and constraints leave the order open, ties by
// id), each named as its section reads (`effectName`). A move is one `canvas.set` of the whole order (one undo step).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { CanvasLook } from '@molstar/struct-plugin/features/canvas/look';
import { effectName } from '@molstar/struct-plugin/features/canvas/look-params';
import type { CanvasDrawn } from '@molstar/struct-plugin/features/canvas/model';

/** An effect of the order: its id (the canvas's) and its name. */
export interface EffectOrderItem {
  readonly id: string;
  readonly label: string;
  /** Where it runs now: the look's priority, else the canvas's own. */
  readonly rank: number;
}

/** The chain's effects the canvas lists, in the order they run (by rank, then id: the engine's tie); none without one. */
export function effectOrderOf(drawn: CanvasDrawn | undefined, look: CanvasLook): readonly EffectOrderItem[] {
  const fields = (drawn?.order as PD.Group<PD.Params> | undefined)?.params;
  if (!fields) return [];
  const given = look.effectOrder ?? {};
  return Object.entries(fields)
    .map(([id, p]) => ({ id, label: effectName(id), rank: given[id] ?? (p.defaultValue as number) }))
    .sort((a, b) => a.rank - b.rank || (a.id < b.id ? -1 : a.id > b.id ? 1 : 0));
}

/**
 * The priorities of `items` moved from `from` to `to`: each takes the rank of the place it lands in (the ranks as they
 * are, in order), so what runs where is said with the numbers the order had; ranks that tie (several at one number)
 * are spread first (ten apart from the lowest). Every effect listed gets its number: the canvas draws the order whole.
 */
export function movedOrder(items: readonly EffectOrderItem[], from: number, to: number): Record<string, number> {
  const ids = items.map((i) => i.id);
  const [moved] = ids.splice(from, 1);
  ids.splice(to, 0, moved);
  const ranks = items.map((i) => i.rank);
  const distinct = ranks.every((r, i) => i === 0 || r > ranks[i - 1]);
  const slots = distinct ? ranks : ranks.map((_, i) => (ranks[0] ?? 0) + i * 10);
  return Object.fromEntries(ids.map((id, i) => [id, slots[i]]));
}

/** An order as a key, its entries sorted: what was sent compared with what the look has. */
const orderKey = (order: Readonly<Record<string, number>> | undefined) =>
  JSON.stringify(Object.entries(order ?? {}).sort(([a], [b]) => (a < b ? -1 : a > b ? 1 : 0)));

/**
 * The order of view `view`'s chain, followed (the look's, an undo, another canvas), and its moves. A move shows at once
 * and the next builds on it: while moves are on their way the list is the order as moved (each sends it whole), so two
 * quick keys never lose one. The order as moved stands only on what it was made from: the look changed by anything but
 * this model's own sends (an undo, another edit), or what the canvas draws changed, it is dropped and the list is the
 * look's again, so a later move never sends an undone one again. The sends land in the order sent, each once: the next
 * one due is the model's own, any other order is an outside change.
 */
export class EffectOrderModel {
  readonly items: ReadonlyState<readonly EffectOrderItem[]>;
  /** The order as moved, while its runs are on their way. */
  readonly #moved = new State<readonly EffectOrderItem[] | undefined>(undefined);
  /** The orders this model sent, not yet seen in the look, in the order they were sent (its own changes of it). */
  #pending: string[] = [];
  #sending = 0;
  readonly #subs: { unsubscribe(): void }[] = [];

  constructor(
    private readonly plugin: StructPlugin,
    private readonly view = 'main',
  ) {
    const look = plugin.models.canvas.committedLook(view);
    const drawn = plugin.models.canvas.drawn;
    this.items = derive([look, drawn, this.#moved], (l, d, moved) => moved ?? effectOrderOf(d, l));
    let lastLook = look.value;
    let lastDrawn = drawn.value;
    this.#subs.push(
      look.subscribe((l) => {
        if (l === lastLook) return;
        lastLook = l;
        if (!this.#moved.value) return;
        // the runs commit in the order they were sent: the next one due is this model's own, taken off; any other
        // (an undo, another edit, an order sent but not due yet, one already seen) is an outside change
        if (this.#pending[0] === orderKey(l.effectOrder)) this.#pending.shift();
        else this.#drop();
      }),
      drawn.subscribe((d) => {
        if (d === lastDrawn) return;
        lastDrawn = d;
        if (this.#moved.value) this.#drop();
      }),
    );
  }

  /** The order as moved no longer stands: the look's shows. */
  #drop() {
    this.#pending = [];
    this.#moved.set(undefined);
  }

  /**
   * Moves the effect at `from` to `to` (indices of `items`, the order as moved): the look's `effectOrder`, one undo step
   * a move. Nothing outside the list or in place.
   */
  async move(from: number, to: number): Promise<boolean> {
    const items = this.items.value;
    if (from === to || from < 0 || to < 0 || from >= items.length || to >= items.length) return false;
    const order = movedOrder(items, from, to);
    const moved = items.map((i) => ({ ...i, rank: order[i.id] })).sort((a, b) => a.rank - b.rank);
    this.#pending.push(orderKey(order));
    this.#moved.set(moved);
    this.#sending += 1;
    try {
      const r = await this.plugin.commands.run(
        'canvas.set',
        { view: this.view, look: { effectOrder: order } },
        { origin: 'person' },
      );
      return r.ok;
    } finally {
      this.#sending -= 1;
      if (this.#sending === 0) this.#drop();
    }
  }

  dispose() {
    for (const s of this.#subs.splice(0)) s.unsubscribe();
  }
}
