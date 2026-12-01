// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { BehaviorSubject, type ReadonlyState, State } from '@molstar/core/reactive';
import type { CanvasHost } from '@molstar/struct-plugin';
import type { ToolbarMenuRow } from '@molstar/ui/components/toolbar/toolbar';
import { flush } from '@molstar/ui/dom';
import { railGroup } from '@molstar/ui/shell/layout';
import type { StructPlugin } from '@molstar/struct-plugin';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { type StructViewer, type ToolbarPart, toolbarGroups, withXr, XrPort } from '../index.js';
import { loadGroupInspectors } from '../views/sequence/sequence-band.js';
import { defaultPlugin, load1cbs, microtasks, mountViewer } from './fixture.js';

// The view menu (viewer › Stage › The toolbar; viewer › Layout, Layout modes): its rows follow their parts' states
// (Fullscreen once the shell knows, XR once the browser answers), Illumination and XR as v5's viewport toggles, the
// Layout group's modes, Sequence opening Scene at its row, a row's run closing the menu.
let plugin: StructPlugin;
let viewer: StructViewer;
let close: () => Promise<void>;
beforeAll(async () => {
  plugin = await defaultPlugin();
  ({ viewer, close } = await mountViewer(plugin));
});
afterAll(async () => {
  await close();
  await plugin.dispose();
});

const menu = () => {
  const groups = toolbarGroups(
    viewer,
    viewer.spec.places.filter((p): p is ToolbarPart => p.place === 'canvas-toolbar'),
  );
  return groups.at(-1)!.items[0].menu as ReadonlyState<readonly ToolbarMenuRow[]>;
};
const row = (m: ReadonlyState<readonly ToolbarMenuRow[]>, id: string) =>
  m.value.find((r) => r.id === `core.toolbar.${id}`);
const settle = async () => {
  await plugin.settle();
  await microtasks();
};

describe('the view menu', () => {
  it('Fullscreen: greyed only with the reason, followed as the shell learns it (never a reason kept from before)', () => {
    const m = menu();
    const at = viewer.shell.fullscreenAvailable.value;
    viewer.shell.setFullscreenAvailable('Fullscreen is not allowed here');
    expect(row(m, 'fullscreen')!.disabled).toBe('Fullscreen is not allowed here');
    viewer.shell.setFullscreenAvailable(true);
    expect(row(m, 'fullscreen')!.disabled).toBeUndefined();
    expect(row(m, 'fullscreen')!.pressed).toBe(viewer.shell.fullscreen);
    viewer.shell.setFullscreenAvailable(at);
  });

  it('Illumination: a checkable item, the look one canvas.set', async () => {
    const m = menu();
    const on = () => plugin.models.canvas.look().value.illumination.on;
    const was = on();
    row(m, 'illumination')!.run!();
    await settle();
    expect(on()).toBe(!was);
    expect(row(m, 'illumination')!.pressed!.value).toBe(!was);
    row(m, 'illumination')!.run!();
    await settle();
    expect(on()).toBe(was);
  });

  it("XR: shown while the browser offers a session (the device's auto), checked while presenting; never: gone", async () => {
    const m = menu();
    expect(row(m, 'xr')).toBeUndefined();
    const supported = new BehaviorSubject(false);
    const presenting = new BehaviorSubject(false);
    const calls: string[] = [];
    const xr = viewer.xr as XrPort;
    xr.bind({
      isSupported: supported,
      isPresenting: presenting,
      request: async () => void (calls.push('request'), presenting.next(true)),
      end: async () => void (calls.push('end'), presenting.next(false)),
    });
    expect(row(m, 'xr')).toBeUndefined();
    supported.next(true);
    expect(row(m, 'xr')!.pressed!.value).toBe(false);
    row(m, 'xr')!.run!();
    await settle();
    expect([calls, row(m, 'xr')!.pressed!.value]).toEqual([['request'], true]);
    row(m, 'xr')!.run!();
    await settle();
    expect([calls, row(m, 'xr')!.pressed!.value]).toEqual([['request', 'end'], false]);
    const device = plugin.models.settings.device.value;
    plugin.models.settings.set('device', { ...device, xr: 'never' });
    expect(row(m, 'xr')).toBeUndefined();
    plugin.models.settings.set('device', device);
    xr.unbind();
    expect(row(m, 'xr')).toBeUndefined();
  });

  it("the Layout group's Controls: the panel's state and the controls' display (v5's regionState, controlsDisplay)", async () => {
    const m = menu();
    const items = row(m, 'controls')!.items!;
    expect(items.map((r) => r.label)).toEqual([
      'Full',
      'Collapsed',
      'Hidden',
      'By the width',
      'Beside the canvas',
      'Bottom sheet',
    ]);
    expect(items.filter((r) => r.heading).map((r) => r.heading)).toEqual(['Panel', 'Display']);
    const { shell } = viewer;
    shell.show('core.tab.scene');
    items[1].run!();
    await settle();
    expect([shell.railShown.value, railGroup(shell.layout.value)?.collapsed, items[1].pressed!.value]).toEqual([
      true,
      true,
      true,
    ]);
    items[2].run!();
    await settle();
    // the controls row says what it does now (decided), no check: hidden, it offers to show them
    expect([shell.railShown.value, items[2].pressed!.value, row(menu(), 'show-controls')!.label]).toEqual([
      false,
      true,
      'Show controls',
    ]);
    expect(row(menu(), 'show-controls')!.pressed).toBeUndefined();
    items[0].run!();
    await settle();
    expect([shell.railShown.value, !!railGroup(shell.layout.value)?.collapsed, items[0].pressed!.value]).toEqual([
      true,
      false,
      true,
    ]);
    expect(row(menu(), 'show-controls')!.label).toBe('Hide controls');
    items[5].run!();
    await settle();
    expect([shell.mode.value, items[5].pressed!.value]).toEqual(['compact', true]);
    items[3].run!();
    await settle();
    expect([shell.modeOption.value, shell.mode.value]).toEqual(['auto', 'desktop']);
  });

  it('Sequence opens Scene with the Sequence row picked, its inspector below; the menu closes as the row runs', async () => {
    await load1cbs(plugin);
    flush();
    await settle();
    viewer.shell.show('core.tab.home');
    flush();
    const more = viewer.root.querySelector<HTMLButtonElement>('button[aria-label="View options"]')!;
    more.click();
    flush();
    await microtasks();
    const sequence = [...document.querySelectorAll<HTMLElement>('[data-menu-row]')].find(
      (r) => r.textContent?.trim() === 'Sequence',
    )!;
    expect(sequence).toBeDefined();
    sequence.click();
    await settle();
    flush();
    expect(document.querySelector('[role="menu"]')).toBeNull();
    expect(railGroup(viewer.shell.layout.value)?.active).toBe('core.tab.scene');
    const picked = viewer.root.querySelector('[data-scene-panel] [aria-selected="true"]');
    expect(picked?.textContent).toContain('Sequence');
    // its inspector's chunk, loaded by the pick, in before the file ends
    await loadGroupInspectors();
    await settle();
  });
});

describe('XR over the canvas host', () => {
  it("withXr: the canvas made follows its engine's XR, let go when the canvas goes", async () => {
    const xr = new XrPort();
    let disposed = 0;
    const engine = {
      isSupported: new BehaviorSubject(true),
      isPresenting: new BehaviorSubject(false),
      request: async () => {},
      end: async () => {},
    };
    const host: CanvasHost = {
      kind: 'dom',
      size: new State<readonly [number, number]>([1, 1]).asReadonly,
      create: async () => ({ canvas3d: { xr: engine } as never, context: {} as never, dispose: () => void disposed++ }),
    };
    const made = await withXr(host, xr).create();
    expect(xr.supported.value).toBe(true);
    made.dispose();
    expect([xr.supported.value, disposed]).toEqual([false, 1]);
  });
});
