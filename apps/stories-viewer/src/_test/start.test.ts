// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { existsSync, readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { readStoryAddress } from '../address.js';
import { ReadyEvent } from '../app.js';
import { exampleStory, Examples } from '../examples.js';
import { readerSettings, TextKey, ThemeKey } from '../kept.js';

// What the page does before the app's code (`index.html`'s inline scripts, run as the page would), against what the app
// does with the same address and the same storage; the settings; the examples listed.

const html = readFileSync(resolve(process.cwd(), 'apps/stories-viewer/src/index.html'), 'utf8');
const page = new DOMParser().parseFromString(html, 'text/html');
const root = document.documentElement;
const run = (id: string, search = '') =>
  // biome-ignore lint/nursery/noImpliedEval: the page's own inline script, run as the page would
  new Function('location', page.getElementById(id)!.textContent!)({ search });

afterEach(() => {
  localStorage.clear();
  root.removeAttribute('data-msui-theme');
  root.removeAttribute('data-story');
  document.body.replaceChildren();
  vi.restoreAllMocks();
});

describe('before the first paint', () => {
  it('the theme the app will have: the address’s, else the kept one, else the system’s', () => {
    for (const kept of [undefined, 'dark', 'light', 'toString'])
      for (const search of ['', '?theme=dark', '?theme=auto', '?theme=pink', '?embed=1', '?embed=1&theme=light']) {
        localStorage.clear();
        if (kept) localStorage.setItem(ThemeKey, kept);
        run('early', search);
        const { theme, isEmbedded } = readStoryAddress(search);
        const app = readerSettings({ ...(theme ? { theme } : {}), keep: !isEmbedded });
        expect(root.getAttribute('data-msui-theme'), `${kept} ${search}`).toBe(app.theme.value);
      }
  });

  it('a story’s page is drawn where a story is named, and survives a blocked storage', () => {
    run('early', '?story-id=a');
    expect(root.hasAttribute('data-story')).toBe(true);
    root.removeAttribute('data-story');
    vi.spyOn(Storage.prototype, 'getItem').mockImplementation(() => {
      throw new Error('blocked');
    });
    run('early', '');
    expect(root.hasAttribute('data-story')).toBe(false);
    expect(root.getAttribute('data-msui-theme')).toBe('auto');
  });

  it('goes when the app is up; where the app cannot start, says so', () => {
    const put = () => document.body.append(document.importNode(page.getElementById('start')!, true));
    put();
    run('start-script');
    document.dispatchEvent(new Event(ReadyEvent));
    expect(document.getElementById('start')).toBeNull();
    window.dispatchEvent(new Event('error'));
    expect(document.querySelector('[role=alert]')).toBeNull();
    put();
    run('start-script');
    window.dispatchEvent(new Event('error'));
    expect(document.querySelector('[role=alert]')!.textContent).toContain('could not start');
  });
});

describe('what a reader sets', () => {
  it('is kept under the page’s own keys; the address’s theme is for the visit, until the reader picks one', () => {
    const first = readerSettings();
    first.setText('large');
    first.setTheme('dark');
    expect(localStorage.getItem(TextKey)).toBe('large');
    const visit = readerSettings({ theme: 'light' });
    expect([visit.theme.value, visit.text.value]).toEqual(['light', 'large']);
    expect(localStorage.getItem(ThemeKey)).toBe('dark');
    expect(Object.keys(localStorage).every((k) => k.startsWith('stories-viewer/'))).toBe(true);
  });

  it('in somebody’s page nothing is read or kept; a storage that refuses throws nothing', () => {
    localStorage.setItem(ThemeKey, 'dark');
    const embedded = readerSettings({ keep: false });
    expect(embedded.theme.value).toBe('auto');
    embedded.setTheme('light');
    embedded.setText('small');
    expect(localStorage.getItem(ThemeKey)).toBe('dark');
    expect(localStorage.getItem(TextKey)).toBeNull();
    const refuses = () => {
      throw new Error('blocked');
    };
    const s = readerSettings({ storage: { getItem: refuses, setItem: refuses, removeItem: refuses } });
    s.setText('small');
    s.setTheme('dark');
    expect([s.text.value, s.theme.value]).toEqual(['small', 'dark']);
  });
});

describe('the examples', () => {
  it('each opens, by the name it is listed under, with its picture beside the page', async () => {
    const index = readFileSync(resolve(process.cwd(), 'apps/stories-viewer/src/index.ts'), 'utf8');
    for (const e of Examples) {
      const story = JSON.parse(await exampleStory(e.id));
      expect(story.metadata.title).toBe(e.title);
      expect(story.snapshots.length).toBeGreaterThan(1);
      expect(existsSync(resolve(process.cwd(), 'apps/stories-viewer/src', e.picture)), e.picture).toBe(true);
      expect(index).toContain(`import './${e.picture}'`);
    }
    await expect(exampleStory('none')).rejects.toThrow('There is no example "none".');
  });
});
