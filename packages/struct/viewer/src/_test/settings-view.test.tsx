/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { flush } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { memoryStorage } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { loadCanvasCard } from '../views/looks/canvas-card-view.js';
import { loadSettingsPanel } from '../views/settings/settings-tab.js';
import { defaultPlugin, microtasks, mountViewer } from './fixture.js';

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
    for (let i = 0; i < 50 && row().textContent?.includes('Reading its options'); i++) await microtasks();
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
    for (let i = 0; i < 10; i++) await microtasks();
    flush();
    expect(section('storage').textContent).toContain('This viewer keeps nothing between visits.');
  });
});

describe('Settings’ search reaches the look (viewer › Settings › The look)', () => {
  it('"fog" lists the canvas card’s Fog row under its own heading; Open shows it in the card; "pixel" lists none', async () => {
    await openTab();
    const look = () => section('look');
    type('pixel');
    expect(look().hidden).toBe(true);
    type('fog');
    expect(look().hidden).toBe(false);
    expect(look().querySelector('h3')?.textContent).toBe('Canvas settings');
    const row = look().querySelector<HTMLElement>('[data-settings-look="fog/Fog"]')!;
    expect(row.textContent).toContain('Lighting and effects › Fog');
    expect(look().querySelector('[data-settings-look="outline/Outline"]')).toBeNull();
    await loadCanvasCard();
    [...row.querySelectorAll('button')].find((b) => b.textContent?.trim() === 'Open')!.click();
    for (let i = 0; i < 10; i++) await microtasks();
    await loadCanvasCard();
    flush();
    // the card at the row: its search set to it, Lighting and effects open, Fog's row shown, Outline's not
    const input = el.querySelector<HTMLInputElement>('input[aria-label="Search canvas settings"]')!;
    expect(input.value).toBe('Fog');
    const lighting = el.querySelector<HTMLElement>('[data-canvas-section="lighting"]')!;
    expect(lighting.querySelector('[aria-expanded="true"]')).toBeTruthy();
    const shownLabels = [...lighting.querySelectorAll<HTMLElement>('.msui-params-params-form-row')]
      .filter((r) => !r.closest('[hidden]'))
      .map((r) => r.querySelector('.msui-params-params-form-label')?.textContent?.trim());
    expect(shownLabels).toContain('Fog');
    expect(shownLabels).not.toContain('Outline');
    input.value = '';
    input.dispatchEvent(new Event('input', { bubbles: true }));
    // the canvas settings docked over Settings (viewer › Layout): Settings back, its search emptied
    await openTab();
    type('');
    flush();
  });
});

describe('the canvas settings card’s search (styles §8.4)', () => {
  it('"outline": Lighting and effects opens with its Outline row only, the rest hides; a one-row form has no heading', async () => {
    await loadCanvasCard();
    expect((await plugin.commands.run('view.open', { view: 'core.card.canvas' })).ok).toBe(true);
    await microtasks();
    await loadCanvasCard();
    flush();
    const input = el.querySelector<HTMLInputElement>('input[aria-label="Search canvas settings"]')!;
    const card = (id: string) => el.querySelector<HTMLElement>(`[data-canvas-section="${id}"]`)!;
    // no heading over a one-row form: Occlusion, Fog are their own rows
    const lighting = card('lighting');
    expect(
      [...lighting.querySelectorAll('.msui-view-heading, [class*="heading"]')].map((h) => h.textContent),
    ).not.toContain('Occlusion');
    input.value = 'outline';
    input.dispatchEvent(new Event('input', { bubbles: true }));
    flush();
    expect(lighting.hidden).toBe(false);
    expect(lighting.querySelector('[aria-expanded="true"]')).toBeTruthy();
    expect(card('background').hidden).toBe(true);
    // the rows that show: Outline's, not Fog's
    const shownLabels = [...lighting.querySelectorAll<HTMLElement>('.msui-params-params-form-row')]
      .filter((r) => !r.closest('[hidden]'))
      .map((r) => r.querySelector('.msui-params-params-form-label')?.textContent?.trim());
    expect(shownLabels).toContain('Outline');
    expect(shownLabels).not.toContain('Fog');
    input.value = '';
    input.dispatchEvent(new Event('input', { bubbles: true }));
    flush();
    expect(card('background').hidden).toBe(false);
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
      for (let i = 0; i < 50 && !v.el.querySelector('[data-settings-group="storage"]'); i++) {
        await microtasks();
        await loadSettingsPanel();
      }
      flush();
      const storage = v.el.querySelector<HTMLElement>('[data-settings-group="storage"]')!;
      const head = storage.querySelector<HTMLButtonElement>('button')!;
      head.click();
      for (let i = 0; i < 20 && !storage.querySelector('[data-settings-forget-all]'); i++) await microtasks();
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
      for (let i = 0; i < 20 && kept.models.settings.device.value.pixelScale !== undefined; i++) await microtasks();
      await kept.settle();
      expect(kept.models.settings.device.value.pixelScale ?? 1).toBe(1);
    } finally {
      await v.close();
      await kept.dispose();
    }
  });
});
