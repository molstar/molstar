// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterEach, describe, expect, it, vi } from 'vitest';

// The page's splash (`index.html`'s `#splash` and its inline script, run here as the page would): drawn before any
// script, faded out and removed when the app says it is up (`struct-viewer:ready`, sent by `index.ts`) or a script
// fails; at once with reduced motion.

const html = readFileSync(resolve(process.cwd(), 'apps/struct-viewer/src/index.html'), 'utf8');
const code = /<script id="splash-script">([\s\S]*?)<\/script>/.exec(html)?.[1] ?? '';
const page = new DOMParser().parseFromString(html, 'text/html');

/** The page's splash in the document and its script run, with the given reduced-motion preference. */
function mount(reduce = false) {
  vi.stubGlobal(
    'matchMedia',
    vi.fn((q: string) => ({ matches: reduce && q.includes('reduce'), media: q }) as MediaQueryList),
  );
  const splash = document.importNode(page.getElementById('splash')!, true);
  document.body.append(splash);
  // biome-ignore lint/nursery/noImpliedEval: the page's own inline script, run as the page would
  new Function(code)();
  return splash;
}

afterEach(() => {
  document.getElementById('splash')?.remove();
  vi.useRealTimers();
  vi.unstubAllGlobals();
});

describe('the splash', () => {
  it('is on the page before any script: the wordmark over the app, hidden from assistive tech', () => {
    const splash = page.getElementById('splash')!;
    expect(splash.getAttribute('aria-hidden')).toBe('true');
    expect(splash.querySelectorAll('stop')).toHaveLength(4);
    expect(page.getElementById('app')!.compareDocumentPosition(splash) & Node.DOCUMENT_POSITION_FOLLOWING).toBeTruthy();
    // the app sends what the page waits for
    const index = readFileSync(resolve(process.cwd(), 'apps/struct-viewer/src/index.ts'), 'utf8');
    expect(index).toContain("new Event('struct-viewer:ready')");
  });

  it('stays until the app is up, fades out after its first paint, then is removed', async () => {
    vi.useFakeTimers();
    const splash = mount();
    await vi.advanceTimersByTimeAsync(1000);
    expect(splash.isConnected).toBe(true);
    document.dispatchEvent(new Event('struct-viewer:ready'));
    await vi.advanceTimersByTimeAsync(40);
    expect(splash.classList.contains('done')).toBe(true);
    expect(splash.isConnected).toBe(true);
    await vi.advanceTimersByTimeAsync(400);
    expect(splash.isConnected).toBe(false);
  });

  it('goes at once with reduced motion, and when a script fails', async () => {
    vi.useFakeTimers();
    const quiet = mount(true);
    document.dispatchEvent(new Event('struct-viewer:ready'));
    await vi.advanceTimersByTimeAsync(40);
    expect(quiet.classList.contains('done')).toBe(false);
    expect(quiet.isConnected).toBe(false);
    const failed = mount();
    window.dispatchEvent(new Event('error'));
    await vi.advanceTimersByTimeAsync(400);
    expect(failed.isConnected).toBe(false);
  });
});
