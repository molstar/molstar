/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { PLUGIN_VERSION } from '@molstar/engine/version';
import { describe, expect, it } from 'vitest';
import { pageLayout, repeatsName, sentence, startsWithHeading, whyNotRead } from '../words.js';

it('is the scene alone for a story with no words, or when the reader hides them', () => {
  expect(pageLayout([{ description: ' ' }, { description: '' }], false)).toBe('scene');
  expect(pageLayout([{ description: '' }, { description: 'a' }], false)).toBe('both');
  expect(pageLayout([{ description: 'a' }], true)).toBe('scene');
  // still opening: the text's place is kept
  expect(pageLayout([], false)).toBe('both');
});

it('draws the title only over a text with no heading of its own', () => {
  expect(startsWithHeading('\n### A kinase\ntext')).toBe(true);
  expect(startsWithHeading('text\n# later')).toBe(false);
  expect(startsWithHeading(undefined)).toBe(false);
});

it('a name the first heading of the step says is not said twice', () => {
  const step = (title: string, description = '') => ({ title, description });
  expect(repeatsName('How it binds', step('Intro', '# How *it*  Binds\nText'))).toBe(true);
  expect(repeatsName('How it binds', step('How it binds', 'Text'))).toBe(true);
  expect(repeatsName('How it binds', step('How it binds', '## The pocket\nText'))).toBe(false);
  expect(repeatsName('How it binds', step('Intro', 'How it binds'))).toBe(false);
  expect(repeatsName(undefined, step('Intro'))).toBe(false);
  expect(repeatsName('How it binds', undefined)).toBe(false);
});

it('a message is a sentence for a reader', () => {
  expect(sentence('Error: TypeError: no file')).toBe('No file.');
  expect(sentence('http://s.test/a.mvsj: the scheme http: is not allowed')).toBe(
    'http://s.test/a.mvsj: only https: addresses are read.',
  );
  expect(
    sentence(
      "10.0.0.1 is on the private network (allowed by listing 10.0.0.1 in config.security.app.url.hosts, or config.security.app.url.privateNetwork: 'allow')",
    ),
  ).toBe('10.0.0.1 is on the private network.');
  expect(sentence('  ')).toBe('');
});

describe('why a story could not be read', () => {
  const at = 'https://stories.example.org/s.mvsj';
  it('names the whole address and the likely reason', () => {
    const why = (text: string, address = at, page = 'https://lab.example.org/lesson') =>
      whyNotRead(text, address, page);
    expect(why('Failed to fetch.')).toMatch(/^https:\/\/stories\.example\.org\/s\.mvsj could not be read.*CORS/);
    expect(why('Failed to fetch.', at, at)).not.toContain('CORS');
    expect(why('Failed to fetch.', 'file:///a/s.mvsj', 'file:///a/page.html')).toContain('serve its folder');
    expect(why('Unexpected token \'<\', "<!DOCTYPE "... is not valid JSON.')).toBe(
      `${at} is a web page, not a story file.`,
    );
    expect(why('Load failed: s.mvsj: Failed to download data. Possible reasons: Resource is not available.')).toContain(
      'CORS',
    );
    expect(why('Load failed: s.mvsj: Download failed with status code 404.')).toBe(`There is no file at ${at}.`);
    expect(why('Load failed: s.mvsj: Download failed with status code 503.')).toContain('answered 503');
    expect(why('Not found.')).toBe(`Not found. (${at})`);
    expect(why(`No ${at}.`)).toBe(`No ${at}.`);
    expect(why('It is so.', '')).toBe('It is so.');
  });
});

it('the README names this version, by its whole address', () => {
  const readme = readFileSync(resolve(process.cwd(), 'packages/struct/mvs/stories/README.md'), 'utf8');
  const named = [...readme.matchAll(/mvs-stories@([^/]+)\/build\/mvs-story\.js/g)].map((m) => m[1]);
  expect(named.length).toBeGreaterThan(0);
  for (const version of named) expect(version).toBe(PLUGIN_VERSION);
});
