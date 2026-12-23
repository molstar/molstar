/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { announce, DomHost, on, requireScope } from '../../dom/index.js';

// A toggle column painted by a drag (paint §1): a tree's eyes, a legend's, a list's.

/** The words of a paint (English by default). */
export interface PaintLabels {
  /** Said at the release: how many were set, and to what. */
  painted: (count: number, on: boolean) => string;
}

export const DefaultPaintLabels: PaintLabels = {
  painted: (count, on) => `${count} turned ${on ? 'on' : 'off'}`,
};

export interface PaintTogglesOptions {
  /** The toggle cells, a selector (an eye: `[data-eye]`): a column, one a row. */
  readonly cell: string;
  /** A cell's key; default its row's: the closest `data-tree-key`, `data-key` or `data-id`. */
  readonly keyOf?: (cell: HTMLElement) => string | undefined;
  /** Whether the toggle of `key` is on now. */
  valueOf(key: string): boolean;
  /** Sets the toggles of `keys` (every row crossed, the pressed one first) to `on`: one call, at the release. */
  set(keys: readonly string[], on: boolean): void;
  readonly labels?: Partial<PaintLabels>;
}

/** How far a press moves before it is a drag, not a press (CSS pixels): the click slop. */
const SlopPx = 4;

const rowKey = (cell: HTMLElement) => {
  const row = cell.closest<HTMLElement>('[data-tree-key], [data-key], [data-id]');
  return row?.dataset.treeKey ?? row?.dataset.key ?? row?.dataset.id;
};

interface Paint {
  readonly pointerId: number;
  readonly x0: number;
  readonly y0: number;
  readonly on: boolean;
  /** The keys crossed, in order (the pressed one first). */
  readonly keys: Set<string>;
  /** Where the pointer was last: the rows between it and the next move are crossed. */
  y: number;
  moved: boolean;
}

/**
 * A toggle column painted by a drag (paint §1), on `container` in the current scope: a press on a toggle cell (`cell`)
 * and a drag along the column sets every row crossed to the pressed row's new value (its value now turned), drawn as it
 * goes (`data-paint` on the cells, on or off), `set` called once at the release (one step); Escape during the drag
 * puts them back, as a cancel, a lost release and the scope's end do; a press without a move (within the 4 px slop) is
 * a press (the cell's own click). The rows crossed are read from the cells' boxes at each move (between the pointer's
 * last place and this one, so a fast move skips none), so rows made or scrolled meanwhile (a virtualised list) are
 * read as they are. Its listeners attach once with the scope (dom §6).
 */
export function paintToggles(container: HTMLElement, o: PaintTogglesOptions): void {
  const scope = requireScope('paintToggles');
  const labels: PaintLabels = { ...DefaultPaintLabels, ...o.labels };
  const keyOf = o.keyOf ?? rowKey;
  const doc = container.ownerDocument;
  let p: Paint | undefined;
  let unclick = () => {};
  // A drag put back by Escape with its button still held: its release's click is the drag's too.
  let swallow: number | undefined;
  /** The click a release makes is the drag's, not a press on the cell under it: stopped, once, within this task. */
  const stopClick = () => {
    unclick();
    const stop = (e: Event) => {
      e.stopPropagation();
      e.preventDefault();
      unclick();
    };
    doc.addEventListener('click', stop, true);
    unclick = () => {
      doc.removeEventListener('click', stop, true);
      unclick = () => {};
    };
    DomHost.setTimeout(() => unclick(), 0);
  };

  const cells = () => [...container.querySelectorAll<HTMLElement>(o.cell)];
  const draw = (q: Paint | undefined) => {
    for (const c of cells()) {
      const k = q ? keyOf(c) : undefined;
      const v = k !== undefined && q!.keys.has(k) ? (q!.on ? 'on' : 'off') : null;
      if (c.getAttribute('data-paint') === v) continue;
      if (v === null) c.removeAttribute('data-paint');
      else c.setAttribute('data-paint', v);
    }
  };
  const end = (released: boolean) => {
    const q = p;
    p = undefined;
    if (!q?.moved) return;
    draw(undefined);
    try {
      if (container.hasPointerCapture?.(q.pointerId)) container.releasePointerCapture(q.pointerId);
    } catch {
      // gone already
    }
    if (!released) return;
    stopClick();
    o.set([...q.keys], q.on);
    announce(labels.painted(q.keys.size, q.on), { from: container });
  };

  on<PointerEvent>(container, 'pointerdown', (e) => {
    if (p) end(false);
    swallow = undefined;
    if (e.button !== 0 || !(e.target instanceof Element)) return;
    const cell = e.target.closest<HTMLElement>(o.cell);
    const key = cell && container.contains(cell) ? keyOf(cell) : undefined;
    if (key === undefined) return;
    const { clientX: x, clientY: y } = e;
    p = { pointerId: e.pointerId, x0: x, y0: y, y, on: !o.valueOf(key), keys: new Set([key]), moved: false };
  });
  on<PointerEvent>(
    doc,
    'pointermove',
    (e) => {
      const q = p;
      if (!q || e.pointerId !== q.pointerId) return;
      // no button held: the release went missing
      if (e.buttons === 0 && e.pointerType !== 'touch') return end(false);
      if (!q.moved) {
        if (Math.hypot(e.clientX - q.x0, e.clientY - q.y0) <= SlopPx) return;
        q.moved = true;
        try {
          container.setPointerCapture?.(q.pointerId);
        } catch {
          // a synthetic pointer: the document's listeners still follow it
        }
      }
      // no text selected along the way
      e.preventDefault();
      const lo = Math.min(q.y, e.clientY);
      const hi = Math.max(q.y, e.clientY);
      // the cells crossed in the order of the move
      const crossed = cells().filter((c) => {
        const r = c.getBoundingClientRect();
        return r.bottom > lo && r.top <= hi;
      });
      if (e.clientY < q.y) crossed.reverse();
      for (const c of crossed) {
        const k = keyOf(c);
        if (k !== undefined) q.keys.add(k);
      }
      q.y = e.clientY;
      draw(q);
    },
    { capture: true },
  );
  on<PointerEvent>(
    doc,
    'pointerup',
    (e) => {
      if (p && e.pointerId === p.pointerId) end(true);
      else if (swallow === e.pointerId) {
        swallow = undefined;
        stopClick();
      }
    },
    { capture: true },
  );
  on(doc, 'pointercancel', () => end(false), { capture: true });
  on<KeyboardEvent>(
    doc,
    'keydown',
    (e) => {
      if (!p?.moved || e.key !== 'Escape') return;
      // Escape puts them back, and is not also a layer's dismiss or the selection's clear
      e.preventDefault();
      e.stopPropagation();
      swallow = p.pointerId;
      end(false);
    },
    { capture: true },
  );
  if (doc.defaultView) on(doc.defaultView, 'blur', () => end(false));
  // the scope's end (and a pause) ends a paint under way
  scope.onCleanup(() => {
    end(false);
    unclick();
  });
  scope.onActive((active) => {
    if (!active) end(false);
  });
}
