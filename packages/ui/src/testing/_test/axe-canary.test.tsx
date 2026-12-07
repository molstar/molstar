/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { domView, flush } from '../../dom/index.js';
import { mountShell, probeView } from '../../shell/_test/fixture.js';
import { adoptStyles, releaseStyles } from '../../styles/registry.js';
import { axeViolations } from '../axe.js';

// The canary of the views' axe helper (`axeViolations`, dom § Tests: canaries): violations planted inside the real
// shell, its styles adopted as an app adopts them, under its root's `overflow: hidden` (which jsdom lays out at no size)
// and under one of their own, must be reported. Why: the helper went blind there once (every word under the root read
// as clipped, the name check matched nothing) and every axe test stayed green; this test fails when it reports nothing.

// the page-level rules a shell in a bare container cannot meet, as the shell's own axe test turns off
const Off = [
  'color-contrast-enhanced',
  'scrollable-region-focusable',
  'document-title',
  'html-has-lang',
  'html-lang-valid',
  'landmark-one-main',
  'page-has-heading-one',
  'bypass',
];

let current: { dispose(): void } | undefined;
afterEach(() => {
  current?.dispose();
  current = undefined;
  releaseStyles(document);
});

/** A shell with a view open whose body holds the planted controls inside an `overflow: hidden` box of their own. */
function plantedShell() {
  const planted = {
    def: {
      ...probeView('planted').def,
      render: domView(() => (
        <div data-planted="" style={{ overflow: 'hidden' }}>
          <button type="button" aria-label="Speed" data-mismatch="">
            2×
          </button>
          <button type="button" data-unnamed="" />
        </div>
      )),
    },
    probe: probeView('planted').probe,
  };
  adoptStyles(document);
  const m = mountShell([probeView('home', { place: 'head', order: 0 }), planted]);
  m.shell.show('planted');
  flush();
  current = m;
  return m;
}

describe('the axe helper sees inside the shell (its canary)', () => {
  it('reports a name without its visible words and an unnamed button, planted under the clipping root', async () => {
    const m = plantedShell();
    const mismatch = m.q('[data-mismatch]')!;
    expect(mismatch).not.toBeNull();
    // the composition the check guards: an ancestor the shell's own sheet clips, and the planted box's
    const clips = (el: Element) => getComputedStyle(el).overflow === 'hidden';
    const clipping: Element[] = [];
    for (let el = mismatch.parentElement; el; el = el.parentElement) if (clips(el)) clipping.push(el);
    expect(clipping.some((el) => el.hasAttribute('data-planted'))).toBe(true);
    expect(clipping.some((el) => !el.hasAttribute('data-planted') && m.root.contains(el))).toBe(true);

    const report = await axeViolations(m.root, Off);
    expect(report).toMatch(
      /^label-content-name-mismatch: .*\n {2}<button [^\n]*aria-label="Speed"[^\n]*>2×<\/button>/m,
    );
    expect(report).toMatch(/^button-name: .*\n {2}<button [^\n]*data-unnamed=""[^\n]*><\/button>/m);
    // nothing else: the shell itself passes, so the two lines are the planted ones
    expect(report.split('\n').filter((l) => !l.startsWith('  '))).toHaveLength(2);
  });
});
