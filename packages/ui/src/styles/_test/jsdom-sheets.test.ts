// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// jsdom refuses the registry's nested rules that do not begin with `&` and prints a warning per sheet; the test setup
// drops that message for the registry's own sheet and no other (`vitest.setup.ts`).

import { describe, expect, it, vi } from 'vitest';
import { adoptStyles, releaseStyles } from '../registry.js';
import '../../components/logo/_generated/wordmark.module.css.js';

const warnings = () => {
  const spy = vi.spyOn(console, 'error').mockImplementation(() => {});
  return { spy, printed: () => spy.mock.calls.map(String).filter((m) => m.includes('Could not parse CSS stylesheet')) };
};

describe('the warning of a sheet jsdom refuses', () => {
  it('is not printed for the registry’s sheet', () => {
    const { printed } = warnings();
    const style = document.createElement('style');
    document.head.append(style);
    adoptStyles(document);
    // the sheet the registry writes (as a `<style>` where no constructed sheet is adopted) is refused by the parser
    style.textContent = [...document.querySelectorAll('style[data-msui-styles]')].map((s) => s.textContent).join('\n');
    expect(style.sheet!.cssRules.length).toBeGreaterThan(0);
    releaseStyles(document);
    style.remove();
    expect(printed()).toEqual([]);
  });

  it('is printed for any other sheet', () => {
    const { printed } = warnings();
    const style = document.createElement('style');
    document.head.append(style);
    style.textContent = '.a { color: red; .b { color: blue; } }';
    style.remove();
    expect(printed()).toEqual(['Could not parse CSS stylesheet']);
  });
});
