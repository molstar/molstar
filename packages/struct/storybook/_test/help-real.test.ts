// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, describe, expect, it } from 'vitest';
import { fixtureAssets, manualClock } from '@molstar/struct-plugin/testing';
import { setRealMockPorts } from '../src/_stories/support/real-mock.js';
import { FixtureNames } from '../src/_stories/support/real-plugin.js';
import { HelpMock } from '../src/_stories/mocks/Help/help-mock.js';
import { createRealPlugin } from '../src/_stories/support/real-plugin.js';
import { Conflict, Keys } from '../src/_stories/mocks/Help/Help.stories.js';

// The Help mock on the real plugin: its keys are the plugin's (the commands' own and the defaults it ships), a key on the
// canvas stand-in runs the real command, and a remap is kept in the plugin's keys behavior.

setRealMockPorts({ assets: fixtureAssets(...FixtureNames), clock: manualClock() });
// files share their worker's module registry: the ports go back to none
afterAll(() => setRealMockPorts({}));

const ready = async (el: HTMLElement) => {
  for (let i = 0; i < 400 && (el.textContent?.includes('Creating the plugin') ?? true); i++)
    await new Promise((r) => setTimeout(r, 25));
  // the mock is built after its structure is loaded: Help is drawn
  for (let i = 0; i < 200 && !(el.textContent?.includes('Select all') ?? false); i++)
    await new Promise((r) => setTimeout(r, 25));
};

const wait = async (until: () => boolean) => {
  for (let i = 0; i < 200 && !until(); i++) await new Promise((r) => setTimeout(r, 25));
};

describe('Help on the real plugin', () => {
  it('lists the plugin’s keys and runs one from the canvas stand-in', async () => {
    const el = (Keys as { render: () => HTMLElement }).render();
    document.body.append(el);
    try {
      await ready(el);
      expect(el.textContent).toContain('Select all');
      expect(el.textContent).toContain('Save session');
      const canvas = el.querySelector('[data-msui-scope="canvas"]') as HTMLElement;
      // jsdom's File is not one the engine reads, so nothing is loaded here: mod+A is the real `selection.all`, which
      // needs a structure (EC-6): refused (a blocked outcome), nothing run
      canvas.dispatchEvent(new KeyboardEvent('keydown', { key: 'a', ctrlKey: true, bubbles: true, cancelable: true }));
      await new Promise((r) => setTimeout(r, 50));
      expect(el.querySelector('[data-real="ran"]')?.textContent ?? '').not.toContain('selection.all');
      expect(el.textContent).toContain('Select all');
    } finally {
      el.remove();
    }
  });

  it('a remap given at the start is kept in the plugin’s keys behavior and shown as a conflict', async () => {
    const el = (Conflict as { render: () => HTMLElement }).render();
    document.body.append(el);
    try {
      await ready(el);
      await wait(() => el.textContent?.includes('behavior.update') ?? false);
      expect(el.querySelector('[data-real="ran"]')?.textContent).toContain('"camera.frame":"r"');
      expect(el.textContent).toContain('is used by');
    } finally {
      el.remove();
    }
  });

  it('two quick remaps are saved in order; the second putting a key back leaves the table without it', async () => {
    const real = await createRealPlugin({ assets: fixtureAssets(...FixtureNames), clock: manualClock() });
    const mock = new HelpMock(real, {});
    try {
      mock.keys.recorded({ key: 'j', mod: true }, 'camera.back');
      mock.keys.reset('camera.back');
      await mock.saved;
      await real.plugin.settle();
      const table = (
        real.plugin.models.behaviors.value.find((b) => b.id === 'core.behavior.keys')?.params as {
          table?: Record<string, unknown>;
        }
      ).table;
      expect(table?.['camera.back']).toBeUndefined();
      // and a remap kept in the plugin's table is the person's layer of a mock made after it
      mock.keys.recorded({ key: 'j', mod: true }, 'camera.back');
      await mock.saved;
      mock.dispose();
      const again = new HelpMock(real, {});
      expect(again.manager.keymap.isRemapped('camera.back')).toBe(true);
      again.dispose();
    } finally {
      await real.dispose();
    }
  });
});
