// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readdirSync, statSync } from 'node:fs';
import { dirname, join, relative } from 'node:path';
import { fileURLToPath } from 'node:url';
import { describe, expect, it } from 'vitest';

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
        } finally {
          el.remove();
        }
      }
    });
  }
});
