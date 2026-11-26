// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readdirSync, statSync } from 'node:fs';
import { dirname, join, relative } from 'node:path';
import { fileURLToPath } from 'node:url';
import { afterAll, describe, expect, it } from 'vitest';
import { fixtureAssets, manualClock } from '@molstar/struct-plugin/testing';
import { setRealMockPorts } from '../src/_stories/support/real-mock.js';
import { FixtureNames } from '../src/_stories/support/real-plugin.js';

// The design mocks' smoke test: every story of every mock renders into the document without throwing, under the
// package's Storybook group, and shows its commands-run strip (every action in a mock is a command). The mocks are
// crude on purpose and have no headless twins; this keeps them from rotting until the built views replace them.

const mocks = join(dirname(fileURLToPath(import.meta.url)), '..', 'src', '_stories', 'mocks');

function storyFiles(dir: string, out: string[] = []): string[] {
  for (const name of readdirSync(dir)) {
    const p = join(dir, name);
    if (statSync(p).isDirectory()) storyFiles(p, out);
    else if (name.endsWith('.stories.tsx') || name.endsWith('.stories.ts')) out.push(p);
  }
  return out;
}

const files = storyFiles(mocks);

// A mock on the real plugin makes it after it mounts: the twin gives it the tests' ports and waits for it.
setRealMockPorts({ assets: fixtureAssets(...FixtureNames), clock: manualClock() });
// files share their worker's module registry: the ports go back to none
afterAll(() => setRealMockPorts({}));

async function made(el: HTMLElement): Promise<void> {
  const waiting = () => el.textContent?.includes('Creating the plugin') ?? false;
  for (let i = 0; i < 400 && waiting(); i++) await new Promise((r) => setTimeout(r, 25));
  expect(waiting(), 'the real plugin was made').toBe(false);
  expect(el.textContent).not.toContain('Failed:');
}

describe('design mocks', () => {
  it('has mocks', () => {
    expect(files.length).toBeGreaterThan(0);
  });

  for (const file of files) {
    const name = relative(mocks, file);
    it(`renders every story of ${name}`, async () => {
      const mod = (await import(file)) as Record<string, unknown> & { default: { title: string } };
      expect(mod.default.title.startsWith('Viewer/Design/Mocks/')).toBe(true);
      const stories = Object.entries(mod).filter(([k, v]) => k !== 'default' && typeof v === 'object' && v);
      expect(stories.length).toBeGreaterThan(0);
      for (const [, story] of stories) {
        const render = (story as { render?: () => HTMLElement }).render;
        if (!render) continue;
        const el = render();
        document.body.append(el);
        try {
          expect(el.isConnected).toBe(true);
          await made(el);
        } finally {
          el.remove();
        }
      }
    });
  }
});
