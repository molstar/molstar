/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The type's weights and secondary text (styles §2), read from the foundations' own text.

import { readFileSync } from 'node:fs';
import { describe, expect, it } from 'vitest';

const css = readFileSync(new URL('../foundations.css', import.meta.url), 'utf8');
const rule = (selector: string) => {
  const at = css.indexOf(`${selector} {`);
  return at < 0 ? '' : css.slice(at, css.indexOf('}', at));
};

describe('type', () => {
  it('has three weights: titles and tabs Medium, strong labels (sections, the action) 600', () => {
    expect(css).toMatch(/--msui-weight-regular:\s*400;/);
    expect(css).toMatch(/--msui-weight-title:\s*500;/);
    expect(css).toMatch(/--msui-weight-strong:\s*600;/);
    expect(rule('.msui-header')).toContain('font-weight: var(--msui-weight-title)');
  });

  it('draws secondary text (`.msui-muted`) in the muted ink', () => {
    expect(rule('.msui-muted')).toContain('color: var(--msui-text-muted)');
  });
});
