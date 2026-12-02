// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { manualClock, testStructPlugin } from '@molstar/struct-plugin/testing';
import { createStructViewer, DefaultStructViewerSpec, type StructViewer } from '@molstar/struct-viewer';
import { flush } from '@molstar/ui/dom';
import { afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { DebugHelpers } from '../struct-plugin.js';
import { DebugHelpersViews, DebugSectionId, loadDebugSection } from '../struct-viewer.js';

// Debug helpers' viewer part (the package's `_spec`, Viewer part): one folded section in Settings, a form of the eight
// options (off); a toggle is the command, and the plugin part loads when the section is first shown.

let plugin: StructPlugin | undefined;
let viewer: StructViewer | undefined;
let el: HTMLElement | undefined;
afterEach(async () => {
  await viewer?.dispose();
  await plugin?.dispose();
  el?.remove();
  plugin = viewer = el = undefined;
});
beforeAll(async () => {
  await loadDebugSection();
});

const microtasks = async (n = 12) => {
  for (let i = 0; i < n; i++) await Promise.resolve();
};

describe('debug helpers (Struct* viewer part)', () => {
  it('Settings lists the section; opening it loads nothing; a toggle loads the part and runs the command and the model follows', async () => {
    plugin = await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
      extensions: [DebugHelpers],
      clock: manualClock(),
    });
    el = document.createElement('div');
    document.body.append(el);
    viewer = await createStructViewer(plugin, el, { ...DefaultStructViewerSpec(), extensions: [DebugHelpersViews] });
    viewer.shell.setArea(1200, 800);
    const state = () => plugin!.extensions.list.value.find((e) => e.id === 'debug-helpers')?.state;
    expect(state()).toBe('stub');
    expect((await viewer.run('view.open', { view: 'core.tab.settings' })).ok).toBe(true);
    // the Settings tab is a lazy chunk: waited on (a busy machine's budget, a wait is a generous budget: CI is slower than a laptop)
    await vi.waitFor(
      async () => {
        await viewer!.settle();
        await microtasks();
        flush();
        expect(el!.textContent).toContain('Debug helpers');
      },
      { timeout: 60_000, interval: 5 },
    );
    expect(DebugSectionId).toBe('debug-helpers.section.helpers');
    // the section is folded: its form opens it, the toggles the eight options, all off
    const section = [...el.querySelectorAll<HTMLElement>('summary, button, [role=button]')].find((b) =>
      /Debug helpers/.test(b.textContent ?? ''),
    );
    section?.click();
    // the section is drawn from the stub's own data: opening Settings and the section loads nothing (its switches
    // waited on, then the part still a stub)
    await vi.waitFor(
      async () => {
        await viewer!.settle();
        flush();
        expect(el!.querySelectorAll('[data-field] [role=switch]').length).toBeGreaterThanOrEqual(8);
      },
      { timeout: 60_000, interval: 5 },
    );
    expect(state()).toBe('stub');
    const names = [
      'Scene bounding spheres',
      'Visible scene bounding spheres',
      'Object bounding spheres',
      'Instance bounding spheres',
      'Clip objects',
      'Mesh normals',
      'Image edges',
      'Direct volume edges',
    ];
    const switchOf = (name: string) =>
      [...el!.querySelectorAll<HTMLElement>('[data-field]')]
        .find((r) => r.querySelector('[role=switch]') && r.textContent?.trim().startsWith(name))
        ?.querySelector<HTMLElement>('[role=switch]');
    const boxes = names.map(switchOf);
    expect(boxes.every((b) => b?.getAttribute('aria-checked') === 'false')).toBe(true);
    expect(boxes).toHaveLength(8);
    boxes[5]!.click();
    // the first switch turned on loads the part (a dynamic import: waited on until it loaded, the budget a busy
    // machine's, a wait is a generous budget: CI is slower than a laptop)
    await vi.waitFor(
      async () => {
        await viewer!.settle();
        expect(state()).toBe('loaded');
      },
      { timeout: 15_000, interval: 5 },
    );
    await viewer.settle();
    await microtasks();
    const o = (plugin.models.ext['debug-helpers'] as { debug: { options: { value: Record<string, boolean> } } }).debug
      .options.value;
    expect(Object.entries(o).filter(([, v]) => v)).toEqual([['meshNormals', true]]);
  });
});
