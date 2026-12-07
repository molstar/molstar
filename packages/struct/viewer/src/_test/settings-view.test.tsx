/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { flush } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import { until } from '@molstar/test-harness/wait';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { memoryStorage } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { loadSettingsPanel } from '../views/settings/settings-tab.js';
import { State } from '@molstar/core/reactive';
import type { KeptItem } from '../index.js';
import { defaultPlugin, key, microtasks, mountViewer } from './fixture.js';

// The Settings tab in jsdom (viewer › Settings): its sections, the search, Behaviors, Storage.

let plugin: StructPlugin;
let el: HTMLElement;
let close: () => Promise<void>;
beforeAll(async () => {
  plugin = await defaultPlugin();
  ({ el, close } = await mountViewer(plugin));
});
afterAll(async () => {
  await close();
  await plugin.dispose();
});

/** The Settings tab open, its chunk mounted. */
async function openTab() {
  await loadSettingsPanel();
  expect((await plugin.commands.run('view.open', { view: 'core.tab.settings' })).ok).toBe(true);
  await microtasks();
  await loadSettingsPanel();
  flush();
  await plugin.settle();
  flush();
}

const section = (id: string) => el.querySelector<HTMLElement>(`[data-settings-group="${id}"]`)!;
const search = () => el.querySelector<HTMLInputElement>('input[aria-label="Search settings"]')!;
const type = (text: string) => {
  const input = search();
  input.value = text;
  input.dispatchEvent(new Event('input', { bubbles: true }));
  flush();
};

describe('the Settings tab (viewer › Settings)', () => {
  it('replaces the stand-in: Appearance, Camera, Performance, Advanced, Behaviors, Storage', async () => {
    await openTab();
    expect(el.textContent).not.toContain('Settings.');
    for (const id of ['appearance', 'camera', 'performance', 'advanced', 'behaviors', 'storage'])
      expect(section(id), id).toBeTruthy();
    // the device's groups are marked: neither undone nor saved
    section('performance').querySelector<HTMLButtonElement>('button')!.click();
    flush();
    expect(section('performance').textContent).toContain('This device');
  });

  it('the search filters by label and description and opens what matches; the rest hides', async () => {
    await openTab();
    type('pixel scale');
    expect(section('performance').hidden).toBe(false);
    expect(section('appearance').hidden).toBe(true);
    expect(section('performance').querySelector('[aria-expanded="true"]')).toBeTruthy();
    type('focus surroundings');
    expect(
      section('behaviors')
        .querySelector('[data-settings-behavior="focus.behavior.surroundings"]')!
        .hasAttribute('hidden'),
    ).toBe(false);
    expect(
      section('behaviors').querySelector<HTMLElement>('[data-settings-behavior="camera.behavior.frame-on-load"]')!
        .hidden,
    ).toBe(true);
    type('');
    expect(section('appearance').hidden).toBe(false);
  });

  it('Behaviors: the focus’s surroundings first; Options draws its form, an edit sends one changed param; Reset', async () => {
    await openTab();
    const behaviors = section('behaviors');
    // a closed Expandable stays mounted, paused (dom §6): open it by its header
    const header = behaviors.querySelector<HTMLButtonElement>('[aria-expanded]')!;
    if (header.getAttribute('aria-expanded') !== 'true') header.click();
    flush();
    const row = () => behaviors.querySelector<HTMLElement>('[data-settings-behavior]')!;
    expect(row().getAttribute('data-settings-behavior')).toBe('focus.behavior.surroundings');
    const button = (label: string) =>
      [...row().querySelectorAll('button')].find(
        (b) => (b.getAttribute('aria-label') ?? b.textContent?.trim()) === label,
      );
    // one row (styles §8.5): its label, what it runs on as the description, Options, the switch last
    const line = row().querySelector<HTMLElement>('[data-settings-behavior-row]')!;
    expect(line.textContent).toContain('Runs when asked');
    expect(line.lastElementChild!.lastElementChild!.getAttribute('role')).toBe('switch');
    expect(row().querySelector('[data-settings-behavior-meta]')).toBeNull();
    // the Options icon drawn, never its name as text over the description (ui's Button: a name is its Icon)
    expect(button('Options')!.textContent).toBe('');
    expect(button('Options')!.querySelector('svg')).not.toBeNull();
    // the description cut by the row's rule: a part of its own, faded where cut, whole in the row's side tooltip
    const description = [...line.querySelectorAll<HTMLElement>('[data-tip-part]')].at(-1)!;
    expect(description.textContent).toBe('Runs when asked');
    expect(line.hasAttribute('data-tip-row')).toBe(true);
    button('Options')!.click();
    flush();
    expect(button('Options')!.getAttribute('aria-pressed')).toBe('true');
    await until(async () => {
      await microtasks();
      return !row().textContent?.includes('Reading its options');
    });
    flush();
    // its options' form under the row
    expect(row().querySelectorAll('.msui-params-params-form-form').length).toBe(1);
    const runs: { id: string; args: object }[] = [];
    const sub = plugin.events.command.subscribe((e) => runs.push({ id: e.id, args: e.args as object }));
    try {
      const box = [...row().querySelectorAll<HTMLElement>('[role="switch"], [role="checkbox"]')].at(-1)!;
      box.click();
      await plugin.settle();
      flush();
      const update = runs.find((r) => r.id === 'behavior.update')!;
      expect(Object.keys((update.args as { params: object }).params)).toHaveLength(1);
      expect(button('Reset')!.textContent).toBe('');
      expect(button('Reset')!.querySelector('svg')).not.toBeNull();
      button('Reset')!.click();
      await plugin.settle();
      flush();
      expect(runs.some((r) => r.id === 'behavior.reset')).toBe(true);
      expect(button('Reset')).toBeUndefined();
    } finally {
      sub.unsubscribe();
    }
  });

  it('a search with no behavior in a category drops its heading; with none at all, the Behaviors section', async () => {
    await openTab();
    type('focus');
    const behaviors = section('behaviors');
    expect(behaviors.hidden).toBe(false);
    // every heading shown has a shown row of its own after it
    for (const h of behaviors.querySelectorAll<HTMLElement>('h3')) {
      if (h.closest('[hidden]')) continue;
      const next = h.parentElement!.querySelector('[data-settings-behavior]:not([hidden])');
      expect(next, h.textContent ?? '').not.toBeNull();
    }
    expect(
      [...behaviors.querySelectorAll('h3')].filter((h) => !h.closest('[hidden]')).map((h) => h.textContent),
    ).not.toContain('Core');
    type('pixel');
    expect(behaviors.hidden).toBe(true);
    type('');
    expect(behaviors.hidden).toBe(false);
  });

  it('a section’s own open state returns when the search clears', async () => {
    await openTab();
    const camera = section('camera');
    const expanded = () => camera.querySelector('[aria-expanded]')!.getAttribute('aria-expanded');
    expect(expanded()).toBe('false');
    type('rotate');
    expect(expanded()).toBe('true');
    type('');
    expect(expanded()).toBe('false');
  });

  it('Storage: this viewer keeps nothing between visits (no store composed)', async () => {
    await openTab();
    section('storage').querySelector<HTMLButtonElement>('button')!.click();
    await until(() => {
      flush();
      expect(section('storage').textContent).toContain('This viewer keeps nothing between visits.');
    });
  });
});

describe('one Settings over the canvas and the preferences (viewer › Settings)', () => {
  it('the canvas first, marked part of the scene; the preferences after; one search over both, a part with no match hidden', async () => {
    await openTab();
    const part = (id: string) => el.querySelector<HTMLElement>(`[data-settings-part="${id}"]`)!;
    const canvas = (id: string) => el.querySelector<HTMLElement>(`[data-canvas-section="${id}"]`)!;
    expect(part('canvas').textContent).toContain('saved in snapshots and sessions');
    expect(part('preferences').textContent).toContain('never in a snapshot or a session');
    // the canvas's sections before the preferences' groups (document order)
    expect(
      canvas('background').compareDocumentPosition(section('appearance')) & Node.DOCUMENT_POSITION_FOLLOWING,
    ).toBeTruthy();
    expect(search().getAttribute('aria-label')).toBe('Search settings');
    // "outline": Lighting and effects opens with its Outline row only; the preferences' part hides with its heading
    type('outline');
    const lighting = canvas('lighting');
    expect(lighting.hidden).toBe(false);
    expect(lighting.querySelector('[aria-expanded="true"]')).toBeTruthy();
    expect(canvas('background').hidden).toBe(true);
    const shownLabels = [...lighting.querySelectorAll<HTMLElement>('.msui-params-params-form-row')]
      .filter((r) => !r.closest('[hidden]'))
      .map((r) => r.querySelector('.msui-params-params-form-label')?.textContent?.trim());
    expect(shownLabels).toContain('Outline');
    expect(shownLabels).not.toContain('Fog');
    // "fog": nothing of the preferences, so their part hides with its heading
    type('fog');
    expect(part('preferences').hidden).toBe(true);
    // "messages": Appearance's Messages only; the canvas's part hides with its heading
    type('messages');
    expect(part('canvas').hidden).toBe(true);
    expect(section('appearance').hidden).toBe(false);
    type('');
    expect(part('canvas').hidden).toBe(false);
    expect(canvas('background').hidden).toBe(false);
  });

  it('Lighting and effects: Illumination one row like Fog, its switch and its sliders; its rows behind the switch', async () => {
    await openTab();
    type('');
    const lighting = el.querySelector<HTMLElement>('[data-canvas-section="lighting"]')!;
    const rows = () =>
      [...lighting.querySelectorAll<HTMLElement>('.msui-params-params-form-row')]
        .filter((r) => !r.closest('[hidden]'))
        .map((r) => r.querySelector('.msui-params-params-form-label')?.textContent?.trim());
    const switchOf = (label: string) => {
      const row = [...lighting.querySelectorAll<HTMLElement>('.msui-params-params-form-row')].find(
        (r) => r.querySelector('.msui-params-params-form-label')?.textContent?.trim() === label,
      );
      return row?.querySelector<HTMLButtonElement>('[role=switch]');
    };
    expect(rows()).toContain('Illumination');
    expect(switchOf('Illumination')).toBeTruthy();
    expect(switchOf('Fog')).toBeTruthy();
    // no heading over it, none of its rows while off, and no reason repeated under each
    expect(rows()).not.toContain('Steps');
    expect(rows()).not.toContain('Enabled');
    const headings = () => [...lighting.querySelectorAll('h3')].filter((h) => !h.closest('[hidden]'));
    expect(headings().map((h) => h.textContent)).toContain('Lighting');
    expect(headings().map((h) => h.textContent)).not.toContain('Illumination');
    expect(lighting.textContent).not.toContain('Turn on Illumination');
    // on: its sliders button, opening all its rows (the engine marks none essential: nothing under Advanced)
    const was = plugin.models.canvas.look().value.illumination;
    switchOf('Illumination')!.click();
    await plugin.settle();
    flush();
    expect(plugin.models.canvas.look().value.illumination).toEqual({ on: true, params: was.params });
    lighting.querySelector<HTMLButtonElement>('[aria-label="Illumination settings"]')!.click();
    flush();
    expect(rows()).toEqual(
      expect.arrayContaining(['Illumination', 'Denoise', 'Steps', 'Bounces', 'Ray distance', 'Shadow softness']),
    );
    const advanced = [...lighting.querySelectorAll<HTMLButtonElement>('button[aria-expanded]')].find(
      (b) => b.textContent?.trim() === 'Advanced' && !b.closest('[hidden]'),
    );
    expect(advanced).toBeUndefined();
    switchOf('Illumination')!.click();
    await plugin.settle();
    flush();
    expect(plugin.models.canvas.look().value.illumination.on).toBe(false);
  });

  it('opened at a canvas section with words (`lookFocus`): that section opens, the search shows the row', async () => {
    await openTab();
    expect((await plugin.commands.run('view.open', { view: 'settings', section: 'lighting|Fog' })).ok).toBe(true);
    flush();
    expect(search().value).toBe('Fog');
    const lighting = el.querySelector<HTMLElement>('[data-canvas-section="lighting"]')!;
    expect(lighting.hidden).toBe(false);
    type('');
    // a retired name opens Settings (`core.card.canvas`, `canvas`: RetiredParts)
    expect((await plugin.commands.run('view.open', { view: 'canvas' })).ok).toBe(true);
  });
});

describe('Storage lists what the page keeps (StructViewerOptions.kept)', () => {
  it('"Theme · Dark" with Forget; Enter on Forget forgets it, the focus on the Storage toggle, then nothing kept', async () => {
    const page = await defaultPlugin();
    const kept = new State<readonly KeptItem[]>([]);
    let forgot = 0;
    kept.set([
      {
        name: 'Theme',
        value: 'Dark',
        forget: () => {
          forgot++;
          kept.set([]);
        },
      },
    ]);
    const v = await mountViewer(page, undefined, { kept });
    try {
      await loadSettingsPanel();
      await page.commands.run('view.open', { view: 'core.tab.settings' });
      await until(async () => {
        await microtasks();
        await loadSettingsPanel();
        return !!v.el.querySelector('[data-settings-group="storage"]');
      });
      flush();
      const storage = v.el.querySelector<HTMLElement>('[data-settings-group="storage"]')!;
      const head = storage.querySelector<HTMLButtonElement>('button')!;
      head.click();
      await until(async () => {
        await microtasks();
        flush();
        return !!storage.querySelector('[data-settings-kept="Theme"]');
      });
      const row = storage.querySelector<HTMLElement>('[data-settings-kept="Theme"]')!;
      expect(row.textContent).toContain('Theme · Dark');
      // kept by the page: not "nothing kept", Forget everything offered
      expect(storage.textContent).not.toContain('This viewer keeps nothing between visits.');
      expect(storage.querySelector('[data-settings-forget-all]')).toBeTruthy();
      // the search finds it by its name and value
      const find = (text: string) => {
        const input = v.el.querySelector<HTMLInputElement>('input[aria-label="Search settings"]')!;
        input.value = text;
        input.dispatchEvent(new Event('input', { bubbles: true }));
        flush();
      };
      find('theme dark');
      expect(storage.hidden).toBe(false);
      find('pixel scale');
      expect(storage.hidden).toBe(true);
      find('');
      const forget = row.querySelector<HTMLButtonElement>('[data-settings-forget]')!;
      forget.focus();
      key(forget, 'Enter');
      forget.click();
      await until(async () => {
        await microtasks();
        flush();
        return document.activeElement === head;
      });
      expect(forgot).toBe(1);
      expect(storage.querySelector('[data-settings-kept]')).toBeNull();
      expect(storage.textContent).toContain('This viewer keeps nothing between visits.');
    } finally {
      await v.close();
      await page.dispose();
    }
  });
});

describe("Forget everything with no store that keeps (the page's items alone)", () => {
  it("forgets the page's items, never this visit's settings; emptied, the focus on Storage's toggle", async () => {
    const page = await defaultPlugin();
    const kept = new State<readonly KeptItem[]>([]);
    kept.set([{ name: 'Theme', value: 'Dark', forget: () => kept.set([]) }]);
    const v = await mountViewer(page, undefined, { kept });
    try {
      // a preference of this visit (the plugin keeps nothing between visits)
      await page.commands.run('settings.set', { area: 'device', values: { pixelScale: 0.5 } });
      await loadSettingsPanel();
      await page.commands.run('view.open', { view: 'core.tab.settings' });
      await until(async () => {
        await microtasks();
        await loadSettingsPanel();
        return !!v.el.querySelector('[data-settings-group="storage"]');
      });
      flush();
      const storage = v.el.querySelector<HTMLElement>('[data-settings-group="storage"]')!;
      const head = storage.querySelector<HTMLButtonElement>('button')!;
      head.click();
      await until(async () => {
        await microtasks();
        flush();
        return !!storage.querySelector('[data-settings-forget-all]');
      });
      const forgetAll = () => storage.querySelector<HTMLButtonElement>('[data-settings-forget-all] button')!;
      // it says what it forgets: the page's theme
      expect(forgetAll().getAttribute('aria-description')).toBe('Forgets what this browser keeps: theme');
      forgetAll().focus();
      key(forgetAll(), 'Enter');
      forgetAll().click();
      await microtasks();
      flush();
      expect(forgetAll().textContent).toBe('Forget everything: sure?');
      key(forgetAll(), 'Enter');
      forgetAll().click();
      await until(async () => {
        await microtasks();
        flush();
        return document.activeElement === head;
      });
      expect(kept.value).toEqual([]);
      expect(storage.querySelector('[data-settings-forget-all]')).toBeNull();
      expect(page.models.settings.device.value.pixelScale).toBe(0.5);
    } finally {
      await v.close();
      await page.dispose();
    }
  });
});

describe('Storage with a store that keeps', () => {
  it('Forget everything: the first press asks in place, the second forgets; folding withdraws the question', async () => {
    const kept = await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
      storage: { ...memoryStorage(), keepsBetweenVisits: true },
    });
    const v = await mountViewer(kept);
    try {
      await kept.commands.run('settings.set', { area: 'device', values: { pixelScale: 0.5 } });
      await kept.settle();
      await loadSettingsPanel();
      await kept.commands.run('view.open', { view: 'core.tab.settings' });
      await until(async () => {
        await microtasks();
        await loadSettingsPanel();
        return !!v.el.querySelector('[data-settings-group="storage"]');
      });
      flush();
      const storage = v.el.querySelector<HTMLElement>('[data-settings-group="storage"]')!;
      const head = storage.querySelector<HTMLButtonElement>('button')!;
      head.click();
      await until(async () => {
        await microtasks();
        return !!storage.querySelector('[data-settings-forget-all]');
      });
      flush();
      const forgetAll = () => storage.querySelector<HTMLElement>('[data-settings-forget-all] button')!;
      forgetAll().click();
      await microtasks();
      flush();
      expect(forgetAll().textContent).toBe('Forget everything: sure?');
      // folded and opened again: asked again
      head.click();
      head.click();
      flush();
      expect(forgetAll().textContent).toBe('Forget everything');
      forgetAll().click();
      await microtasks();
      flush();
      forgetAll().click();
      await until(async () => {
        await microtasks();
        expect(kept.models.settings.device.value.pixelScale ?? 1).toBe(1);
      });
      await kept.settle();
      expect(kept.models.settings.device.value.pixelScale ?? 1).toBe(1);
    } finally {
      await v.close();
      await kept.dispose();
    }
  });
});
