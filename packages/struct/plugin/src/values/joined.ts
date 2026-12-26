/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Several edits as one (plugin › Values): a component's color is that of all its pictures.

import { derive } from '@molstar/core/reactive';
import { isDropped, type TxSpec } from '@molstar/ui/commands/transactions';
import type { Ref } from '../models/scene-types.js';
import type { StructFeatureContext } from '../spec.js';

const same = (a: unknown, b: unknown) => a === b || JSON.stringify(a) === JSON.stringify(b);

export interface Joined<T> {
  readonly spec: TxSpec<T | undefined>;
  /** The first's value now, whatever the others have. */
  first(): T | undefined;
  /** Whether they differ now, with no edit on its way. */
  mixed(): boolean;
  readonly keys?: string;
}

/**
 * The edits of `refs` as one, by the first's key: undefined while they differ (`agree`), so any value is a change. A
 * send reaches every one, `spread` over what each had before the edit; one refused or stopped on the way puts back
 * those before it. What the edit began at (a cancel's, a refusal's) puts back each its own. One gone is passed over.
 */
export function joined<T>(
  ctx: Pick<StructFeatureContext, 'engine' | 'engineData'>,
  refs: readonly Ref[],
  specs: readonly TxSpec<T>[],
  how: { agree(a: T | undefined, b: T | undefined): boolean; spread(value: T, before: T): T },
): Joined<T> {
  const [first] = specs;
  const now = () => first.read.value as T | undefined;
  if (specs.length === 1) return { spec: first as TxSpec<T | undefined>, first: now, mixed: () => false };
  const isThere = (i: number) => ctx.engine.state.data.cells.has(refs[i]);
  const mixed = () => specs.some((s, i) => i > 0 && isThere(i) && !how.agree(s.read.value, first.read.value));
  let of: string | undefined;
  let before: readonly T[] = [];
  let differed = false;
  return {
    first: now,
    mixed,
    keys: specs.map((s) => s.key).join('\0'),
    spec: {
      ...(first as TxSpec<T | undefined>),
      equals: same,
      read: derive(ctx.engineData, () => (mixed() ? undefined : first.read.value)),
      async send(value, { gesture, signal }) {
        if (of !== gesture) {
          of = gesture;
          before = specs.map((s) => s.read.value);
          differed = mixed();
        }
        const isBack = value === undefined || (!differed && same(value, before[0]));
        const sent: (readonly [TxSpec<T>, T])[] = [];
        for (const [i, s] of specs.entries()) {
          if (!isThere(i)) continue;
          const had = s.read.value;
          const r = await s.send(isBack ? before[i] : how.spread(value, before[i]), { gesture, signal });
          if (!r.ok) {
            const { signal: own } = new AbortController();
            if (!isDropped(signal)) for (const [each, was] of sent) await each.send(was, { gesture, signal: own });
            return r;
          }
          sent.push([s, had]);
        }
        return { ok: true };
      },
    },
  };
}
