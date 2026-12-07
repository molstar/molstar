// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The viewer's start registers Struct*'s glyphs and label words (viewer › Composition; plugin › Commands, Icons, Label
// words) for a plugin made elsewhere. Its calls are watched through the plugin's root (`vi.mock`, which runs this file
// isolated); the plugin's own calls go through `commands/icons.js` and `commands/label-words.js`, so they are not
// counted here.

import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import type { StructPlugin } from '@molstar/struct-plugin';

const calls = vi.hoisted(() => ({ icons: 0, words: 0 }));
vi.mock('@molstar/struct-plugin', async (importOriginal) => {
  const actual = await importOriginal<typeof import('@molstar/struct-plugin')>();
  return {
    ...actual,
    registerStructIcons: () => {
      calls.icons++;
      actual.registerStructIcons();
    },
    addStructLabelWords: () => {
      calls.words++;
      actual.addStructLabelWords();
    },
  };
});

const { defaultPlugin, mountViewer } = await import('./fixture.js');
const { Icon } = await import('@molstar/ui/components/icon/icon');
const { StructIcons } = await import('@molstar/struct-plugin/commands/icons');

let plugin: StructPlugin;
let close: () => Promise<void>;
beforeAll(async () => {
  plugin = await defaultPlugin();
  expect(calls).toEqual({ icons: 0, words: 0 });
  ({ close } = await mountViewer(plugin));
});
afterAll(async () => {
  await close();
  plugin.dispose();
});

describe("the viewer's start", () => {
  it("registers Struct*'s glyphs and label words once", () => {
    expect(calls).toEqual({ icons: 1, words: 1 });
  });

  it('a glyph draws by name', () => {
    expect(Icon({ name: 'cartoon' }).innerHTML).toBe(Icon({ name: StructIcons.cartoon }).innerHTML);
  });
});
