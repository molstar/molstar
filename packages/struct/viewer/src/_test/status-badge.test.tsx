// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { readdirSync, readFileSync } from 'node:fs';
import { join } from 'node:path';
import { styleText } from '@molstar/ui/styles/registry';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { DefaultStructViewerSpec } from '../index.js';
import { loadHelpPanel } from '../views/help/help-tab.js';
import { defaultPlugin, microtasks, mountViewer } from './fixture.js';

// The status mark (viewer › Home, Help): the spec's `badge` shows beside Home's wordmark, none when the spec has none.

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
});
afterAll(() => plugin.dispose());

describe('the status badge (viewerSpec.badge)', () => {
  it('shows beside the name when the spec says so', async () => {
    const m = await mountViewer(plugin, { ...DefaultStructViewerSpec(), badge: 'Beta' });
    const badge = m.el.querySelector('[data-struct-badge]');
    expect(badge?.textContent).toBe('Beta');
    await m.close();
  });

  it('is scoped to the viewer root, read before the spec’s import cycle closes', () => {
    // `ViewerRoot` lives in `root.ts` (no imports): read from `theme.ts`, inside theme → spec → views, it was still
    // unset when the app's entry loaded the views, and the badge's rule was `[undefined] [data-struct-badge]`.
    expect(styleText()).not.toContain('[undefined]');
    const src = join(process.cwd(), 'packages/struct/viewer/src');
    const files = readdirSync(src, { recursive: true, encoding: 'utf8' }).filter(
      (f) => /\.tsx?$/.test(f) && !f.includes('_test'),
    );
    const fromTheme = files.filter((f) =>
      /import \{[^}]*\bViewerRoot\b[^}]*\} from '[./]+theme\.js'/.test(readFileSync(join(src, f), 'utf8')),
    );
    expect(fromTheme).toEqual([]);
  });

  it('is not drawn by the default spec', async () => {
    const m = await mountViewer(plugin);
    expect(m.el.querySelector('[data-struct-badge]')).toBeNull();
    await m.close();
  });
});

describe('Help’s beta line (data-help-badge)', () => {
  const open = async (spec?: Parameters<typeof mountViewer>[1]) => {
    const m = await mountViewer(plugin, spec);
    await loadHelpPanel();
    expect((await m.viewer.run('help.show')).ok).toBe(true);
    await microtasks();
    await loadHelpPanel();
    await microtasks();
    return m;
  };

  it('is shown when the spec has a badge', async () => {
    const m = await open({ ...DefaultStructViewerSpec(), badge: 'Beta' });
    expect(m.el.querySelector('[data-help-badge]')?.textContent).toContain('still being tested');
    await m.close();
  });

  it('is absent by default', async () => {
    const m = await open();
    expect(m.el.querySelector('[data-help-panel]')).not.toBeNull();
    expect(m.el.querySelector('[data-help-badge]')).toBeNull();
    await m.close();
  });
});
