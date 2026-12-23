/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, isState, type ReadonlyState, State } from '@molstar/core/reactive';
import { Button } from '../button/button.js';
import { type Child, effect, For, type MaybeReactive, onCleanup, Show } from '../../dom/index.js';
import { classes } from './_generated/corner-stack.module.css.js';

// A corner stack (corner-stack §1): what parts of an app contribute to a corner, after the corner's own chrome, at most `max`
// shown, the rest behind "N more" and back with "Fewer". A corner never covers the content.

/** A part contributed to a corner (a legend, a folded band's button). */
export interface CornerPart {
  readonly id: string;
  /** Made when it shows, disposed when it goes. */
  readonly view: () => Child;
  /** Whether it counts now (default always): a part that does not is neither shown nor counted in "N more". */
  readonly when?: ReadonlyState<boolean>;
}

/** A stack's words (English by default). */
export interface CornerStackLabels {
  /** The button for its `n` parts not shown. */
  more(n: number): string;
  /** The button back to `max` parts. */
  fewer: string;
}

export const DefaultCornerStackLabels: CornerStackLabels = {
  more: (n) => `${n} more`,
  fewer: 'Fewer',
};

/** The corner a stack is in: its own chrome on the corner's edge, the parts beside it, read down. */
export type StageCorner = 'top-left' | 'top-right' | 'bottom-left' | 'bottom-right';

/** How many parts a corner shows before "N more" (`CornerStackProps.max`'s default). */
export const CornerStackMax = 2;

export interface CornerStackProps {
  /** The parts, in order: the first `max` that count show. */
  parts: readonly CornerPart[] | ReadonlyState<readonly CornerPart[]>;
  /** The corner's own chrome, on the corner's edge; never counted, never hidden. */
  own?: Child;
  /** At most this many parts shown (default `CornerStackMax`, 2; a state: the app gives 1 while compact). */
  max?: MaybeReactive<number>;
  /** Default `top-right`. */
  corner?: StageCorner;
  labels?: Partial<CornerStackLabels>;
}

const Always = new State(true);

const sameParts = (a: readonly CornerPart[], b: readonly CornerPart[]) =>
  a.length === b.length && a.every((p, i) => p === b[i]);

/** The parts that count now: each one's `when`, followed. */
function counting(parts: readonly CornerPart[]): ReadonlyState<readonly CornerPart[]> {
  if (!parts.length) return new State<readonly CornerPart[]>([]);
  return derive(
    parts.map((p) => p.when ?? Always),
    (...on) => parts.filter((_, i) => on[i]),
    sameParts,
  );
}

const valueState = (v: MaybeReactive<number> | undefined): ReadonlyState<number> => {
  if (v === undefined) return new State(CornerStackMax);
  if (typeof v === 'number') return new State(v);
  if (isState(v)) return v as ReadonlyState<number>;
  if ('asReadonly' in (v as object)) return (v as { asReadonly: ReadonlyState<number> }).asReadonly;
  throw new Error('CornerStack: `max` is a number or a state');
};

/**
 * A corner stack (corner-stack §1), for a corner's slot (`topRight`, `corner`, `lead`): the corner's own chrome, then the parts
 * that count (`when`), at most `max` of them, the rest behind a ghost "N more" button (`CornerStackLabels.more`) after
 * them that shows them all, and back with "Fewer"; in a bottom corner the own chrome is last, on the edge. A part is made
 * when it shows and disposed when it goes.
 */
export function CornerStack(props: CornerStackProps) {
  const labels = { ...DefaultCornerStackLabels, ...props.labels };
  const parts = isState(props.parts)
    ? (props.parts as ReadonlyState<readonly CornerPart[]>)
    : new State(props.parts as readonly CornerPart[]);
  const max = valueState(props.max);
  const open = new State(false);
  // One flat list of the parts that count, following the list and each part's `when`: a keyed `For` over it keeps a
  // part's view while the list around it changes.
  const counted = new State<readonly CornerPart[]>([], sameParts);
  let following: { unsubscribe(): void } | undefined;
  effect(parts, (list) => {
    following?.unsubscribe();
    following = counting(list).subscribe((now) => counted.set(now));
  });
  onCleanup(() => following?.unsubscribe());
  const hidden = derive([counted, max], (list, m) => list.length - Math.max(0, m));
  // nothing left to show more of: the stack is not left open (it would come back expanded)
  effect(hidden, (h) => {
    if (h <= 0 && open.value) open.set(false);
  });
  const shown = derive([counted, max, open], (list, m, o) => (o ? list : list.slice(0, Math.max(0, m))), sameParts);
  const corner = props.corner ?? 'top-right';
  const own = props.own === undefined ? null : <div class={classes.own}>{props.own}</div>;
  const below = corner.startsWith('bottom');
  return (
    <div class={classes.stack} data-msui-corner-stack="" data-corner={corner}>
      {below ? null : own}
      <For each={shown} by={(p) => p.id}>
        {(p) => (
          <div class={classes.part} data-stack-part={p.id}>
            {p.view()}
          </div>
        )}
      </For>
      {/* one button while anything is left out, its label following (the focus on it stays as it toggles) */}
      <Show when={derive(hidden, (h) => h > 0)}>
        {() => (
          <div class={classes.more}>
            <Button size="sm" variant="ghost" aria-expanded={open} onClick={() => open.set(!open.value)}>
              {derive([hidden, open], (h, o) => (o ? labels.fewer : labels.more(h)))}
            </Button>
          </div>
        )}
      </Show>
      {below ? own : null}
    </div>
  );
}
