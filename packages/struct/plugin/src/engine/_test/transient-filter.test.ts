/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { StateTransform, StateTree } from '@molstar/core/state';
import { CreateGroup } from '@molstar/plugin/state/transforms/misc/group';
import { transientFilter } from '../transient-filter.js';

// Transient cells' filter (plugin › Engine › Transient cells): one document but for tagged cells; the children's
// order is the document's.

const tree = (children: readonly [string, string[]?][]) => {
  const t = StateTree.createEmpty().asTransient();
  for (const [ref, tags] of children)
    t.add(StateTransform.create(t.root.ref, CreateGroup, { label: ref }, { ref, ...(tags ? { tags } : {}) }));
  return t.asImmutable();
};

describe('the transient filter', () => {
  const f = transientFilter(['drawing']);

  it('two trees one document but for transient cells', () => {
    const a = tree([['x'], ['y']]);
    const b = a.asTransient();
    b.add(StateTransform.create(b.root.ref, CreateGroup, { label: 'd' }, { ref: 'd', tags: ['drawing'] }));
    expect(f.sameDocument(a, b.asImmutable())).toBe(true);
    expect(f.withoutTransient(b.asImmutable()).transforms.has('d')).toBe(false);
  });

  it('the same cells in another order are another document', () => {
    const a = tree([['x'], ['y']]);
    const b = a.asTransient();
    const y = b.transforms.get('y');
    b.remove('y');
    b.remove('x');
    b.add(y);
    b.add(a.transforms.get('x'));
    expect(f.sameDocument(a, b.asImmutable())).toBe(false);
  });
});
