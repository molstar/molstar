/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { afterEach, expect, it } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { applyGeneratedSheet } from '../../../testing/sheet.js';
import { ActionFooter } from '../../action-footer/action-footer.js';
import { Button } from '../button.js';

// Words that can be pressed look it at rest (styles §8.5), whatever the variant; an icon alone may have no fill.

afterEach(() => {
  document.body.innerHTML = '';
});

it('words have a fill at rest in every variant and in a footer; a ghost icon alone has none', () => {
  const sheets = ['../_generated/button.module.css.ts', '../../action-footer/_generated/action-footer.module.css.ts'];
  const remove = sheets.map((s) => applyGeneratedSheet(path.resolve(import.meta.dirname, s)));
  try {
    const host = document.createElement('div');
    document.body.append(host);
    const run = () => {};
    render(
      () => (
        <>
          <Button variant="ghost">Retry</Button>
          <Button variant="ghost" icon="eye">
            Show
          </Button>
          <Button variant="ghost" action={{ label: 'Clear', run }} labelled />
          <ActionFooter action={{ label: 'Apply', run }} secondary={{ label: 'Copy', run }} />
          <Button variant="ghost" icon="eye" title="Show" />
        </>
      ),
      host,
    );
    flush();
    // the edge comes with the fill (a custom property jsdom does not resolve)
    const edged = [...host.querySelectorAll('button')].map((b) => /-edge\)/.test(getComputedStyle(b).boxShadow));
    expect(edged).toEqual([true, true, true, true, true, false]);
    const css = readFileSync(path.resolve(import.meta.dirname, sheets[0]), 'utf8');
    expect(css).toMatch(/\.msui-button-ghost:where\(\[data-icon-only\]\) \{\s*background: none/);
  } finally {
    for (const r of remove) r();
  }
});
