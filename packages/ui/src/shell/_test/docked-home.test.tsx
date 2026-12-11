// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A view taken from its column and placed on the stage, then off (shell §2.1, Placements; A view's handle: a docked
// home).

import { afterEach, describe, expect, it } from 'vitest';
import { flush } from '../../dom/index.js';
import { findView } from '../layout.js';
import { type Mounted, mountShell, probeView } from './fixture.js';

let mounted: Mounted | undefined;
afterEach(() => {
  mounted?.dispose();
  mounted = undefined;
});

/** Files, Outline and Notes in the left column, in their order; Files shown. */
function mount(): Mounted {
  const m = mountShell(
    [
      probeView('files', { home: 'left', order: 1 }),
      probeView('outline', { home: 'left', order: 2 }),
      probeView('notes', { home: 'left', order: 3 }),
    ],
    { moves: 'all', sizes: { left: 200 } },
  );
  m.shell.setArea(1000, 600);
  for (const v of ['notes', 'outline', 'files']) m.shell.show(v);
  flush();
  return (mounted = m);
}

const groupOf = (m: Mounted, ref: string) => findView(m.shell.layout.value, ref)?.group;

describe('a view placed from its column, then off', () => {
  it('without a docked home: off hides it beside the content, out of its column', () => {
    const m = mount();
    const column = groupOf(m, 'files')!.id;
    expect(groupOf(m, 'files')!.views).toEqual(['files', 'outline', 'notes']);
    m.shell.place('files', 'beside', 'right', { by: 'person' });
    expect(groupOf(m, 'outline')!.views).toEqual(['outline', 'notes']);
    m.shell.place('files', 'off', undefined, { by: 'person' });
    expect(groupOf(m, 'files')!.id).not.toBe(column);
    expect(m.shell.layout.value.hidden).toContain('files');
  });
});
