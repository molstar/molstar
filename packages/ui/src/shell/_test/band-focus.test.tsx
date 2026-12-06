/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A band folded with the focus in its body (dom §7, shell §2.1 Bands): the focus goes to its folded button, never the
// page.

import { afterEach, expect, it } from 'vitest';
import { domView, flush } from '../../dom/index.js';
import type { ShellModel } from '../shell-model.js';
import { key, type Mounted, mountShell, probeView } from './fixture.js';

let m: Mounted | undefined;
afterEach(() => {
  m?.dispose();
  m = undefined;
});

/** Bands along the top whose bodies' Escape folds them; `track` among them. */
function mountBands(refs: string[]) {
  let shell!: ShellModel;
  m = mountShell(
    refs.map((id) =>
      probeView(id, {
        region: { size: 40 },
        moves: true,
        // A view whose own key folds its band (an app's "Done").
        render: domView(() => (
          <button
            type="button"
            data-done={id}
            onKeyDown={(e: KeyboardEvent) => e.key === 'Escape' && shell.bands.fold(id, true)}
          >
            Done
          </button>
        )),
      }),
    ),
    { moves: 'all' },
  );
  shell = m.shell;
  shell.setArea(800, 400);
  for (const id of refs) shell.place(id, 'band', 'top');
  flush();
  return m;
}

const foldByKey = (m: Mounted, id: string) => {
  const done = m.q<HTMLElement>(`[data-done="${id}"]`)!;
  done.focus();
  key(done, 'Escape');
};

it('a key in a band’s body folds it: the focus on its folded button (dom §7)', () => {
  const m = mountBands(['track']);
  foldByKey(m, 'track');
  const folded = m.q<HTMLElement>('[data-band-fold="unfold"][data-band-ref="track"] button');
  expect(folded).not.toBeNull();
  expect(document.activeElement).toBe(folded);
});

it('its folded button behind the stack’s “N more”: the focus on “N more”, never an ancestor (dom §7)', () => {
  const m = mountBands(['a', 'b', 'track']);
  m.shell.bands.fold('a', true);
  m.shell.bands.fold('b', true);
  flush();
  foldByKey(m, 'track');
  expect(m.q('[data-band-ref="track"]')).toBeNull();
  const more = m.q<HTMLElement>('[data-band-stack] [aria-expanded]');
  expect(more).not.toBeNull();
  expect(document.activeElement).toBe(more);
});
