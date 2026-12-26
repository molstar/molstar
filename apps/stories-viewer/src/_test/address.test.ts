// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterEach, describe, expect, it } from 'vitest';
import { pageStep, readStoryAddress, stepOfHash, storyLinks } from '../address.js';

// The addresses of the first stories viewer, which are out there: its own page's inline script is run beside this app's
// reading of the same address, and both read the same document and lead to the same places.

const v1 = new DOMParser().parseFromString(
  readFileSync(resolve(process.cwd(), 'apps/mvs-stories/src/index.html'), 'utf8'),
  'text/html',
);
const script = [...v1.querySelectorAll('body script:not([src])')].map((s) => s.textContent).join('\n');

/** What v1's page does with an address: what it reads, and where its links lead. */
function ofV1(search: string) {
  document.body.replaceChildren(
    ...[...document.importNode(v1.body, true).childNodes].filter((n) => n.nodeName !== 'SCRIPT'),
  );
  let read: string | undefined;
  const mvsStories = {
    loadFromID: (id: string) => (read = `https://stories.molstar.org/api/story/${id}/data`),
    loadFromURL: (url: string) => (read = url),
  };
  const page = { location: { search } };
  // biome-ignore lint/nursery/noImpliedEval: v1's own inline script, run as its page would
  new Function('window', 'mvsStories', script)(page, mvsStories);
  const link = (id: string) =>
    document.getElementById(id)!.style.display === 'none'
      ? undefined
      : document.getElementById(`${id}-link`)!.getAttribute('href')!;
  return { read, edit: link('open-in-stories') };
}

describe("v1's addresses", () => {
  const Story = 'https://files.example.org/a story.mvsj?x=1&y=2';
  const Session = 'https://files.example.org/session.mvstory?v=2';
  const q = (o: Record<string, string>) => `?${new URLSearchParams(o)}`;
  const cases: Record<string, string> = {
    'a published story': q({ 'story-id': 'abc-123' }),
    'a published story, its format said': q({ 'story-id': 'abc-123', 'data-format': 'mvsx' }),
    'a document by its address': q({ 'story-url': Story }),
    'an archive by its address': q({ 'story-url': 'https://files.example.org/s.mvsx', 'data-format': 'mvsx' }),
    'a document and its session': q({ 'story-url': Story, 'story-session-url': Session }),
    'a published story wins over an address': q({ 'story-id': 'abc-123', 'story-url': Story }),
    'a published story wins over a session': q({ 'story-id': 'abc-123', 'story-session-url': Session }),
    'a session alone': q({ 'story-session-url': Session }),
    'nothing named': '',
    'names with nothing after them': '?story-id=&story-url=&data-format=',
  };
  for (const [name, search] of Object.entries(cases)) {
    it(name, () => {
      const address = readStoryAddress(search);
      expect({ read: address.url, edit: storyLinks(address).edit }).toEqual(ofV1(search));
    });
  }

  it("the test runs v1's script (a story by its id is read there)", () => {
    expect(ofV1('?story-id=abc').read).toBe('https://stories.molstar.org/api/story/abc/data');
  });
});

describe('an address of this page', () => {
  it('reads a relative one from where the page is, and what is no address as it is', () => {
    expect(readStoryAddress('?story-url=a/b.mvsj', 'https://x.org/v2/').url).toBe('https://x.org/v2/a/b.mvsj');
    expect(readStoryAddress('?story-url=https://', 'https://x.org/').url).toBe('https://');
  });

  it('an id cannot lead out of its place', () => {
    expect(readStoryAddress('?story-id=..%2F..%2Fx').url).toBe(
      'https://stories.molstar.org/api/story/..%2F..%2Fx/data',
    );
  });

  it('`theme` for the visit, `embed` in somebody’s page, `example` when no story is named', () => {
    expect(readStoryAddress('?theme=dark&embed=1&example=kinase')).toEqual({
      theme: 'dark',
      isEmbedded: true,
      example: 'kinase',
    });
    expect(readStoryAddress('?theme=pink&embed=yes&example=kinase&story-id=a')).toEqual({
      isEmbedded: false,
      id: 'a',
      url: 'https://stories.molstar.org/api/story/a/data',
    });
  });

  it('the step after `#`; a malformed one names none', () => {
    expect(stepOfHash('#rogue%20kinase')).toBe('rogue kinase');
    expect(stepOfHash('#100%')).toBeUndefined();
    expect(stepOfHash('')).toBeUndefined();
  });
});

describe('the step in the address', () => {
  afterEach(() => history.replaceState(null, '', '/'));

  it('is replaced, no entry of Back made, and followed when the address changes', async () => {
    const step = pageStep();
    const entries = history.length;
    expect(step.named.value).toBeUndefined();
    step.show('the pocket');
    expect(location.hash).toBe('#the%20pocket');
    expect(history.length).toBe(entries);
    expect(step.named.value).toBe('the pocket');
    location.hash = '#next';
    await new Promise((r) => window.addEventListener('hashchange', r, { once: true }));
    expect(step.named.value).toBe('next');
    step.stop();
  });
});
