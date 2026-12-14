/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { MarkerAction } from '@molstar/core/util/marker-action';
import { isEveryLoci, Loci } from '@molstar/model/model/loci';

type Family = 'highlight' | 'select' | 'both' | 'other';

function getFamily(action: MarkerAction): Family {
  switch (action) {
    case MarkerAction.Highlight:
    case MarkerAction.RemoveHighlight:
      return 'highlight';
    case MarkerAction.Select:
    case MarkerAction.Deselect:
    case MarkerAction.Toggle:
      return 'select';
    case MarkerAction.Clear:
      return 'both';
    default:
      return 'other';
  }
}

const adds = (action: MarkerAction) =>
  action === MarkerAction.Highlight || action === MarkerAction.Select || action === MarkerAction.Toggle;
const removes = (action: MarkerAction) =>
  action === MarkerAction.RemoveHighlight || action === MarkerAction.Deselect || action === MarkerAction.Clear;

/**
 * The marks set on what is drawn, for what is made later and unmarked (a level of detail made as a view wants it):
 * replayed in order they leave it marked as the rest is
 */
export interface MarkHistory {
  record(loci: Loci, action: MarkerAction): void;
  /** every mark kept, in order */
  replay(mark: (loci: Loci, action: MarkerAction) => void): void;
  clear(): void;
  readonly size: number;
}

/**
 * Kept short by what leaves the same marks: a mark of everything drops its kind's before it, one taking back what
 * nothing marked is not kept, and one taking back the only loci marked of its kind (a hover: highlight, remove) drops
 * the kind's. Why: a hover adds two marks, and a history of every hover is replayed on each level made.
 */
export function createMarkHistory(): MarkHistory {
  let entries: { loci: Loci; action: MarkerAction; family: Family }[] = [];

  const of = (family: 'highlight' | 'select') => (e: { family: Family }) => e.family === family;
  const hasAdds = (family: 'highlight' | 'select') => entries.some((e) => e.family === family && adds(e.action));
  /** whether every mark set of `family` is of `loci`: taking `loci` back leaves none */
  const onlyOf = (family: 'highlight' | 'select', loci: Loci) =>
    entries.every((e) => e.family !== family || !adds(e.action) || e.loci === loci || Loci.areEqual(e.loci, loci));
  const drop = (family: 'highlight' | 'select') => {
    const is = of(family);
    entries = entries.filter((e) => !is(e));
  };

  return {
    record(loci, action) {
      const family = getFamily(action);
      if (family === 'other') {
        entries.push({ loci, action, family });
        return;
      }
      const families: ('highlight' | 'select')[] = family === 'both' ? ['highlight', 'select'] : [family];
      if (isEveryLoci(loci) && action !== MarkerAction.Toggle) {
        for (const f of families) drop(f);
        // every one cleared: what marked parts of both is of no account either
        if (family === 'both') entries = entries.filter((e) => e.family !== 'both');
        if (!removes(action)) entries.push({ loci, action, family });
        return;
      }
      if (removes(action)) {
        let left = false;
        for (const f of families) {
          if (!hasAdds(f)) continue;
          if (onlyOf(f, loci)) drop(f);
          else left = true;
        }
        if (!left) return;
      }
      entries.push({ loci, action, family });
    },
    replay(mark) {
      for (const e of entries) mark(e.loci, e.action);
    },
    clear() {
      entries = [];
    },
    get size() {
      return entries.length;
    },
  };
}
