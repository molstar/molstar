// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import type { ViewRenderer } from '@molstar/ui/dom';
import { ShellModel } from '@molstar/ui/shell/shell-model';
import { StateTreeView } from '../views/state-tree/state-tree-view.js';
import { SettingsView } from '../views/settings/settings-tab.js';
import { SnapshotsView } from '../views/snapshots/snapshots-tab.js';
import { AnimationView } from '../views/animation/animation-tab.js';
import { ExportView } from '../views/export/export-view.js';
import { HistoryTabView } from '../views/history/history-tab.js';
import { standardParts } from '@molstar/ui/shell/standard-parts';

// A rail panel whose chunk fails to load (viewer › Places, a lazy chunk that fails: a redeploy since the page opened, the
// network) says so with the shell's Retry (`lazyView`, ui shell §2 Lazy views), never an empty panel: the State tree's first open after the app was
// rebuilt under an open page (slice-5's review: "the panel empty; after a page reload it shows the tree").

// hoisted above the imports: each factory throws as a failed fetch of its chunk does
vi.mock('../views/state-tree/state-tree-page.js', () => {
  throw new Error('Failed to fetch dynamically imported module');
});
vi.mock('../views/settings/settings-view.js', () => {
  throw new Error('Failed to fetch dynamically imported module');
});
vi.mock('../views/snapshots/snapshots-view.js', () => {
  throw new Error('Failed to fetch dynamically imported module');
});
vi.mock('../views/animation/animation-view.js', () => {
  throw new Error('Failed to fetch dynamically imported module');
});
vi.mock('../views/export/export-panel.js', () => {
  throw new Error('Failed to fetch dynamically imported module');
});
vi.mock('../views/history/history-view.js', () => {
  throw new Error('Failed to fetch dynamically imported module');
});

const settle = () => new Promise((r) => setTimeout(r, 0));

describe('a lazy panel whose chunk fails', () => {
  const panels: [string, ViewRenderer<never>][] = [
    ['The State tree', StateTreeView as ViewRenderer<never>],
    ['The Settings panel', SettingsView as ViewRenderer<never>],
    ['The Snapshots panel', SnapshotsView as ViewRenderer<never>],
    ['The Animation panel', AnimationView as ViewRenderer<never>],
    ['The Export panel', ExportView as ViewRenderer<never>],
    ['The History panel', HistoryTabView as ViewRenderer<never>],
  ];
  for (const [what, view] of panels) {
    it(`${what}: one line saying it could not load, with Retry, never empty`, async () => {
      const host = document.createElement('div');
      const stop = view.mount(host, { shell: new ShellModel({ parts: standardParts() }) } as never, undefined as never);
      await settle();
      await settle();
      expect(host.querySelector('[role="status"] span')?.textContent).toBe(`${what} could not load`);
      expect(host.querySelector('[role="status"] button')?.textContent).toBe('Retry');
      stop();
    });
  }
});
