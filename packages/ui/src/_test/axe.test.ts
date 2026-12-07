// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import axe from 'axe-core';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { axeViolations } from '../testing/axe.js';

// The views' axe helper (`testing/axe.ts`): a name holds the visible words (styles §10; WCAG 2.5.3, label in name), run
// wherever the helper runs, in jsdom too (where its canvas read threw and it reported nothing).

afterEach(() => {
  document.body.textContent = '';
});

function button(label: string, shown: string): HTMLElement {
  const host = document.createElement('div');
  const b = document.createElement('button');
  b.type = 'button';
  b.setAttribute('aria-label', label);
  b.textContent = shown;
  host.append(b);
  document.body.append(host);
  return host;
}

describe('axeViolations: a name holds the visible words', () => {
  it('reports a button showing "2×" named "Speed"', async () => {
    expect(await axeViolations(button('Speed', '2×'))).toMatch(/^label-content-name-mismatch: /);
  });

  it('passes it named "Speed, 2×", and an icon-only button named by its aria-label', async () => {
    expect(await axeViolations(button('Speed, 2×', '2×'))).toBe('');
    const host = document.createElement('div');
    host.innerHTML = '<button type="button" aria-label="Close"><svg aria-hidden="true"></svg></button>';
    document.body.append(host);
    expect(await axeViolations(host)).toBe('');
  });

  it('passes a button showing only the key it lists as its shortcut (the listed exception), never other words', async () => {
    const keyed = (shown: string, keys?: string) => {
      const host = button('Search', shown);
      if (keys) host.firstElementChild!.setAttribute('aria-keyshortcuts', keys);
      return host;
    };
    expect(await axeViolations(keyed('Ctrl+K', 'Control+K'))).toBe('');
    expect(await axeViolations(keyed('⌘K', 'Meta+K'))).toBe('');
    // the same chord, its modifiers in another order
    expect(await axeViolations(keyed('⇧⌘Z', 'Meta+Shift+Z'))).toBe('');
    expect(await axeViolations(keyed('Ctrl+Shift+Z', 'Shift+Control+z'))).toBe('');
    // a key alone is words, as a caption's name reads it (styles §10): never exempt
    expect(await axeViolations(keyed('F1', 'F1'))).toMatch(/^label-content-name-mismatch: /);
    expect(await axeViolations(keyed('⌘K'))).toMatch(/^label-content-name-mismatch: /);
    expect(await axeViolations(keyed('Ctrl+K'))).toMatch(/^label-content-name-mismatch: /);
    expect(await axeViolations(keyed('Ctrl+J', 'Control+K'))).toMatch(/^label-content-name-mismatch: /);
    expect(await axeViolations(keyed('Find Ctrl+K', 'Control+K'))).toMatch(/^label-content-name-mismatch: /);
  });

  it('reports a toggle (a menu checkbox, a switch) showing words its name lacks, which axe leaves incomplete', async () => {
    const host = document.createElement('div');
    host.innerHTML =
      '<div role="menu"><div role="menuitemcheckbox" tabindex="-1" aria-checked="true" aria-label="Show annotations">Labels</div></div>';
    document.body.append(host);
    expect(await axeViolations(host)).toMatch(/^label-content-name-mismatch: .*\n.*Show annotations/);
    host.innerHTML =
      '<button type="button" role="switch" aria-checked="false" aria-label="Show labels, annotations">Labels</button>';
    expect(await axeViolations(host)).toBe('');
  });

  it("gives its text canvas to axe alone: a view's canvas asked for during the run is the document's", async () => {
    const own = {} as RenderingContext;
    const spy = vi.spyOn(HTMLCanvasElement.prototype, 'getContext').mockReturnValue(own);
    try {
      const run = axeViolations(button('Speed', '2×'));
      const asked = [
        document.createElement('canvas').getContext('2d'),
        document.createElement('canvas').getContext('webgl2'),
      ];
      expect(await run).toMatch(/^label-content-name-mismatch: /);
      expect(asked).toEqual([own, own]);
    } finally {
      spy.mockRestore();
    }
  });

  it('reads the visible words inside an `overflow: hidden` container, which jsdom lays out at no size', async () => {
    const reader = axe as unknown as { VirtualNode: { prototype: { getComputedStylePropertyValue: unknown } } };
    const read = reader.VirtualNode.prototype.getComputedStylePropertyValue;
    const clipped = (label: string) => {
      const host = button(label, '2×');
      host.style.overflow = 'hidden';
      return host;
    };
    expect(await axeViolations(clipped('Speed'))).toMatch(/^label-content-name-mismatch: /);
    expect(await axeViolations(clipped('Speed, 2×'))).toBe('');
    // axe's reading is its own again after the run
    expect(reader.VirtualNode.prototype.getComputedStylePropertyValue).toBe(read);
  });

  it('never turns the rule off for a caller', async () => {
    await expect(axeViolations(button('Speed', '2×'), ['label-content-name-mismatch'])).rejects.toThrow(
      /label-content-name-mismatch/,
    );
  });
});
