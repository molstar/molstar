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

it('a key in a band’s body folds it: the focus on its folded button (dom §7)', () => {
  let shell!: ShellModel;
  m = mountShell(
    [
      probeView('track', {
        region: { size: 60 },
        moves: true,
        // A view whose own key folds its band (an app's "Done").
        render: domView(() => (
          <button
            type="button"
            data-done=""
            onKeyDown={(e: KeyboardEvent) => e.key === 'Escape' && shell.bands.fold('track', true)}
          >
            Done
          </button>
        )),
      }),
    ],
    { moves: 'all' },
  );
  shell = m.shell;
  shell.setArea(800, 400);
  shell.place('track', 'band', 'top');
  flush();
  const done = m.q<HTMLElement>('[data-done]')!;
  done.focus();
  key(done, 'Escape');
  const folded = m.q<HTMLElement>('[data-band-fold="unfold"][data-band-ref="track"] button');
  expect(folded).not.toBeNull();
  expect(document.activeElement).toBe(folded);
});
