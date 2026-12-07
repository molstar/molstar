/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { flush } from '@molstar/ui/dom';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { defaultPlugin, microtasks, mountViewer } from './fixture.js';

// The unknown-hosts prompt (viewer › Stage › Hosts): an open that names hosts outside the list waits for it in the
// stage's bottom row, each host and what it serves; Allow once or Cancel answers it and it goes.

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

const prompt = () => el.querySelector<HTMLElement>('[data-hosts-prompt]');
const press = (label: string) =>
  [...(prompt()?.querySelectorAll<HTMLButtonElement>('button') ?? [])].find((b) => b.textContent?.includes(label));
const hosts = [{ host: 'rcsb.org', reads: [{ what: 'structure', count: 2 }] }];

describe('the unknown-hosts prompt', () => {
  it('asks in the bottom row, naming each host and what it serves; Allow once allows them for this open', async () => {
    const answer = plugin.models.hostsPrompt.ask(hosts, { file: 'story.mvsx' });
    await microtasks();
    flush();
    expect(press('Allow once')?.textContent).toContain('rcsb.org: 2 structures');
    // its title holds its caption (label in name): read as caption then title, the hosts said once
    const allow = press('Allow once')!;
    const caption = 'Allow once: rcsb.org: 2 structures';
    const name = allow.getAttribute('aria-label') ?? allow.title;
    expect(name).toBe(`${caption} (these hosts, for this file)`);
    expect(name.split('rcsb.org').length - 1).toBe(1);
    press('Allow once')!.click();
    expect(await answer).toEqual({ allowed: new Set(['rcsb.org']) });
    await microtasks();
    flush();
    expect(prompt()?.querySelector('button')).toBeFalsy();
  });

  it('its Allow once caption is kept whole on the real toolbar (read without hover, a touch screen too); Cancel’s as any', async () => {
    const many = Array.from({ length: 6 }, (_, i) => ({
      host: `mirror-${i + 1}.example.org`,
      reads: [{ what: 'structure', count: 1 }],
    }));
    const answer = plugin.models.hostsPrompt.ask(many);
    await microtasks();
    flush();
    const allow = press('Allow once')!;
    expect(allow.textContent).toContain('mirror-6.example.org');
    expect(allow.hasAttribute('data-caption-whole')).toBe(true);
    // never cut, so no tip stands in for it
    expect(allow.hasAttribute('data-tip-overflow')).toBe(false);
    expect(press('Cancel')!.hasAttribute('data-caption-whole')).toBe(false);
    press('Cancel')!.click();
    expect(await answer).toEqual({ cancelled: true });
    await microtasks();
    flush();
  });

  it('Cancel: nothing opens', async () => {
    const answer = plugin.models.hostsPrompt.ask(hosts);
    await microtasks();
    flush();
    press('Cancel')!.click();
    expect(await answer).toEqual({ cancelled: true });
  });
});
