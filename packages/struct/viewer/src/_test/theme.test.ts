// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { flush } from '@molstar/ui/dom';
import { styleText } from '@molstar/ui/styles/registry';
import { Color } from '@molstar/core/util/color';
import type { StructPlugin } from '@molstar/struct-plugin';
import { CanvasCardModel } from '../views/looks/canvas-card-model.js';
import { createStructViewer, DefaultStructViewerSpec, type StructViewerSpec, ViewerCss, ViewerRoot } from '../index.js';
import { nextTheme, ThemeNames } from '@molstar/ui/styles/theme';
import { SettingsViewModel } from '../views/settings/settings-model.js';
import { pickedTheme, setPageTheme } from '../theme.js';
import { defaultPlugin, mountViewer } from './fixture.js';

// UI themes and style isolation (F-THEME-1, F-THEME-2; viewer › Themes).

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
});
afterAll(async () => {
  await plugin?.dispose();
});
// each test starts with nothing kept (a theme kept by one would be the next one's)
beforeEach(async () => {
  await plugin.commands.run('storage.clear', { confirm: true });
});

const theme = () => (plugin.models.settings.group('layout').value as { theme?: string }).theme;

describe('UI themes', () => {
  it("F-THEME-1: light, dark, blue, high contrast, auto; the spec's until changed, then kept; the root follows", async () => {
    expect(ThemeNames).toEqual(['auto', 'light', 'dark', 'blue', 'contrast']);
    expect(nextTheme('contrast')).toBe('auto');
    const m = await mountViewer(plugin, { ...DefaultStructViewerSpec(), theme: 'blue' });
    try {
      const root = m.el.querySelector(`[${ViewerRoot}]`)!;
      expect(root.getAttribute('data-msui-theme')).toBe('blue');
      const r = await plugin.commands.run('view.next-theme', {});
      expect(r.ok && r.value).toEqual({ theme: 'contrast' });
      flush();
      expect(theme()).toBe('contrast');
      expect(root.getAttribute('data-msui-theme')).toBe('contrast');
      // the rail's Theme item offers every theme, the current one checked
      expect(m.el.querySelector('nav button[aria-label="Theme"]')).toBeTruthy();
    } finally {
      await m.close();
    }
    // kept: the next viewer over the plugin starts with it, whatever its spec says
    const n = await mountViewer(plugin, { ...DefaultStructViewerSpec(), theme: 'light' });
    expect(n.viewer.theme.value).toBe('contrast');
    await n.close();
  });

  it('a pick is kept, the theme the page shows already too; the page’s taken back shows it', async () => {
    const m = await mountViewer(plugin, { ...DefaultStructViewerSpec(), theme: 'blue' });
    const picked: unknown[] = [];
    const sub = pickedTheme(plugin).subscribe((t) => picked.push(t));
    setPageTheme(plugin, 'dark');
    expect(picked.at(-1)).toBeUndefined();
    await plugin.commands.run('settings.set', { area: 'layout', values: { theme: 'dark' } });
    expect(picked.at(-1)).toBe('dark');
    setPageTheme(plugin, 'light');
    expect([m.viewer.theme.value, picked.at(-1)]).toEqual(['light', 'dark']);
    setPageTheme(plugin, undefined);
    expect(m.viewer.theme.value).toBe('dark');
    await plugin.settle();
    sub.unsubscribe();
    await m.close();
    // the next visit's
    const n = await mountViewer(plugin, { ...DefaultStructViewerSpec(), theme: 'light' });
    expect(n.viewer.theme.value).toBe('dark');
    await n.close();
  });

  it('the theme’s light or dark is the plugin’s `uiTheme` (what the background behavior follows); blue and contrast are dark', async () => {
    const m = await mountViewer(plugin, { ...DefaultStructViewerSpec(), theme: 'light' });
    try {
      expect(plugin.models.settings.uiTheme.value).toBe('light');
      for (const [t, kind] of [
        ['dark', 'dark'],
        ['blue', 'dark'],
        ['contrast', 'dark'],
        ['light', 'light'],
      ] as const) {
        await plugin.commands.run('settings.set', { area: 'layout', values: { theme: t } });
        expect(plugin.models.settings.uiTheme.value, t).toBe(kind);
      }
    } finally {
      await m.close();
    }
  });

  it('the background follows the theme by the spec’s default: light white, dark black; a person’s background stays', async () => {
    const follows = 'look.behavior.background-follows-ui';
    expect(DefaultStructViewerSpec().backgroundFollowsTheme).toBe(true);
    const fresh = await defaultPlugin();
    const m = await mountViewer(fresh, { ...DefaultStructViewerSpec(), theme: 'light' });
    try {
      await fresh.settle();
      expect(fresh.behaviors.list().find((b) => b.id === follows)?.enabled).toBe(true);
      expect(fresh.models.canvas.shownBackground().value).toBe(0xffffff);
      await fresh.commands.run('settings.set', { area: 'layout', values: { theme: 'dark' } });
      await fresh.settle();
      expect(fresh.models.canvas.shownBackground().value).toBe(0x000000);
      await fresh.commands.run('canvas.set', { look: { background: { color: 0x336699 } } }, { origin: 'person' });
      await fresh.settle();
      expect(fresh.models.canvas.shownBackground().value).toBeUndefined();
    } finally {
      await m.close();
      await fresh.dispose();
    }
  });

  it('the background set up at the start is no edit: no step, no changed view, nothing kept, no Reset in Settings', async () => {
    for (const background of [undefined, '#fbf7ef']) {
      const fresh = await defaultPlugin();
      const m = await mountViewer(fresh, { ...DefaultStructViewerSpec(), ...(background ? { background } : {}) });
      const settings = new SettingsViewModel(fresh);
      const follows = () => fresh.behaviors.list().find((b) => b.id === 'look.behavior.background-follows-ui')!;
      try {
        await fresh.settle();
        expect(follows().enabled).toBe(true);
        expect(fresh.models.history.steps.value).toEqual([]);
        expect([...m.viewer.shell.changedViews.changed.value]).toEqual([]);
        expect(settings.changed(follows())).toBe(false);
        // the person's own switch is one: Reset goes back to what the page set up
        await settings.setEnabled(follows().id, false);
        expect(settings.changed(follows())).toBe(true);
        await settings.reset(follows().id);
        expect(follows().enabled).toBe(true);
        expect(settings.changed(follows())).toBe(false);
      } finally {
        settings.dispose();
        await m.close();
        await fresh.dispose();
      }
    }
  });

  it('the background given: one color, or one a theme’s light and dark; what is no color, or lets the page through, refused', async () => {
    const shown = async (background: StructViewerSpec['background'], theme: 'light' | 'dark') => {
      const fresh = await defaultPlugin();
      try {
        const m = await mountViewer(fresh, { theme, background, backgroundFollowsTheme: false });
        await fresh.settle();
        const { canvas } = fresh.models;
        const out = [canvas.shownBackground().value, canvas.look().value.background.color];
        await m.close();
        return out;
      } finally {
        await fresh.dispose();
      }
    };
    const own = 0x000000;
    expect(await shown('#fbf7ef', 'dark')).toEqual([0xfbf7ef, own]);
    const two = { light: 0xfbf7ef, dark: 'rgb(22, 32, 43)' };
    expect(await shown(two, 'light')).toEqual([0xfbf7ef, own]);
    expect(await shown(two, 'dark')).toEqual([0x16202b, own]);
    await expect(shown('transparent', 'light')).rejects.toThrow('not opaque');
    await expect(shown('nonsense', 'light')).rejects.toThrow('"nonsense" is not a color');
  });

  it("Settings' Background row shows the color the canvas shows; Transparent leaves it the theme's", async () => {
    const fresh = await defaultPlugin();
    const m = await mountViewer(fresh, { ...DefaultStructViewerSpec(), theme: 'light' });
    const card = new CanvasCardModel(fresh);
    const color = () => (card.form('background').values.value as { color: number }).color;
    try {
      await fresh.settle();
      expect(fresh.models.canvas.look().value.background.color).not.toBe(0xffffff);
      expect(color()).toBe(0xffffff);
      await fresh.commands.run('settings.set', { area: 'layout', values: { theme: 'dark' } });
      await fresh.settle();
      expect(color()).toBe(0x000000);
      await fresh.commands.run('settings.set', { area: 'layout', values: { theme: 'light' } });
      await fresh.settle();
      card.form('background').set('transparent', true);
      await fresh.settle();
      expect(fresh.models.canvas.look().value.background.transparent).toBe(true);
      expect(fresh.models.canvas.backgroundSet().value).toBe(false);
      expect(fresh.models.canvas.shownBackground().value).toBe(0xffffff);
      expect(color()).toBe(0xffffff);
    } finally {
      card.dispose();
      await m.close();
      await fresh.dispose();
    }
  });

  it("Settings' Background row: black, the look's own color, is picked over the theme's white; white and black after it", async () => {
    const fresh = await defaultPlugin();
    const m = await mountViewer(fresh, { ...DefaultStructViewerSpec(), theme: 'light' });
    const card = new CanvasCardModel(fresh);
    const canvas = fresh.models.canvas;
    const form = card.form('background');
    /** What the canvas draws, and what the row says. */
    const both = () => [
      canvas.shownBackground().value ?? canvas.committedLook().value.background.color,
      (form.values.value as { color: number }).color,
    ];
    const pick = async (color: number) => {
      form.set('color', Color(color));
      await fresh.settle();
    };
    try {
      await fresh.settle();
      const standard = canvas.committedLook().value.background.color as number;
      expect(both()).toEqual([0xffffff, 0xffffff]);
      await pick(standard);
      expect(canvas.backgroundSet().value).toBe(true);
      expect(both()).toEqual([standard, standard]);
      // the theme's own white, on purpose: it stays in a dark theme
      await pick(0xffffff);
      await fresh.commands.run('settings.set', { area: 'layout', values: { theme: 'dark' } });
      await fresh.settle();
      expect(both()).toEqual([0xffffff, 0xffffff]);
      await fresh.commands.run('settings.set', { area: 'layout', values: { theme: 'light' } });
      // undone: the black picked first, then the look no person set, the theme's again; black is picked once more
      await fresh.commands.run('history.undo', {});
      await fresh.settle();
      expect(both()).toEqual([standard, standard]);
      await fresh.commands.run('history.undo', {});
      await fresh.settle();
      expect(canvas.backgroundSet().value).toBe(false);
      expect(both()).toEqual([0xffffff, 0xffffff]);
      await pick(standard);
      expect(both()).toEqual([standard, standard]);
    } finally {
      card.dispose();
      await m.close();
      await fresh.dispose();
    }
  });

  it("Settings' Background row dragged and cancelled: the theme's background again, followed", async () => {
    const fresh = await defaultPlugin();
    const m = await mountViewer(fresh, { ...DefaultStructViewerSpec(), theme: 'light' });
    const card = new CanvasCardModel(fresh);
    const canvas = fresh.models.canvas;
    const form = card.form('background');
    try {
      await fresh.settle();
      const before = canvas.committedLook().value.background.color;
      form.begin('color');
      form.set('color', Color(0x336699));
      await fresh.settle();
      form.cancel('color');
      await fresh.commands.transactions.idle();
      await fresh.settle();
      expect(canvas.committedLook().value.background.color).toBe(before);
      expect(canvas.backgroundSet().value).toBe(false);
      expect(canvas.shownBackground().value).toBe(0xffffff);
      expect((form.values.value as { color: number }).color).toBe(0xffffff);
    } finally {
      card.dispose();
      await m.close();
      await fresh.dispose();
    }
  });

  it("Settings' Background row is the person's: its color shows in either theme, the theme's no longer over it", async () => {
    const fresh = await defaultPlugin();
    const m = await mountViewer(fresh, { ...DefaultStructViewerSpec(), theme: 'dark' });
    const card = new CanvasCardModel(fresh);
    try {
      await fresh.settle();
      expect(fresh.models.canvas.shownBackground().value).toBe(0x000000);
      // the row's edit: a transaction on the look's section (`canvas.set` with the row's gesture, no origin)
      card.form('background').set('color', Color(0x336699));
      await fresh.settle();
      expect(fresh.models.canvas.look().value.background.color).toBe(0x336699);
      expect(fresh.models.canvas.backgroundSet().value).toBe(true);
      expect(fresh.models.canvas.shownBackground().value).toBeUndefined();
      await fresh.commands.run('settings.set', { area: 'layout', values: { theme: 'light' } });
      await fresh.settle();
      expect(fresh.models.canvas.shownBackground().value).toBeUndefined();
    } finally {
      card.dispose();
      await m.close();
      await fresh.dispose();
    }
  });

  it('a dark UI leaves the canvas unchanged where the spec turns the following off: the chrome follows the canvas', async () => {
    const m = await mountViewer(plugin, { ...DefaultStructViewerSpec(), backgroundFollowsTheme: false });
    try {
      await plugin.commands.run('canvas.set', { look: { background: { color: 0xffffff } } });
      const look = plugin.models.canvas.look().value;
      const before = { background: m.viewer.stage.background.value, ink: m.viewer.stage.ink.value.theme };
      await plugin.commands.run('settings.set', { area: 'layout', values: { theme: 'dark' } });
      flush();
      expect(m.viewer.theme.value).toBe('dark');
      expect(plugin.models.canvas.look().value).toBe(look);
      expect(m.viewer.stage.background.value).toBe(before.background);
      expect(m.viewer.stage.ink.value.theme).toBe(before.ink);
      expect(before.ink).toBe('light');
    } finally {
      await m.close();
    }
  });
});

describe('high contrast', () => {
  it('the chrome over a dark canvas is high contrast as the panels are; over a light one, light', async () => {
    const m = await mountViewer(plugin, { ...DefaultStructViewerSpec(), theme: 'contrast' });
    try {
      await plugin.commands.run('canvas.set', { look: { background: { color: 0x000000 } } });
      await plugin.settle();
      flush();
      const ink = m.el.querySelector('[data-msui-stage] [data-msui-theme]')!;
      expect(m.viewer.stage.ink.value.theme).toBe('contrast');
      expect(ink.getAttribute('data-msui-theme')).toBe('contrast');
      await plugin.commands.run('canvas.set', { look: { background: { color: 0xffffff } } });
      await plugin.settle();
      flush();
      expect(ink.getAttribute('data-msui-theme')).toBe('light');
    } finally {
      await m.close();
    }
  });
});

describe('style isolation', () => {
  it("F-THEME-2: the viewer's styles are in @molstar/ui's layers and every rule is scoped to its root", () => {
    expect(ViewerCss.trim().startsWith('@layer msui.')).toBe(true);
    // (an at-rule, `@media`, is no selector: the rules in it are)
    const selectors = [...ViewerCss.matchAll(/^[ \t]*([^@{}\s][^{}]*)\{/gm)].map((m) => m[1].trim());
    expect(selectors.length).toBeGreaterThan(0);
    for (const s of selectors)
      for (const part of s.split(',')) expect(part.trim().startsWith(`[${ViewerRoot}]`)).toBe(true);
  });

  it('registered once with the rest of the UI, after the layer order (host styles outside the layers win)', async () => {
    const m = await mountViewer(plugin);
    try {
      const text = styleText();
      expect(text.startsWith('@layer msui.reset')).toBe(true);
      expect(text.split(ViewerCss)).toHaveLength(2);
      // the root is a UI root: another Mol* UI on the page keeps its own
      expect(m.el.querySelector(`[${ViewerRoot}]`)!.classList.contains('msui-root')).toBe(true);
    } finally {
      await m.close();
    }
  });

  it('a viewer made on a detached element adopts its styles only once placed, never as a <style> in the host', async () => {
    const el = document.createElement('div');
    const viewer = await createStructViewer(plugin, el);
    try {
      const shadowHost = document.createElement('div');
      const shadow = shadowHost.attachShadow({ mode: 'open' });
      const adopted = () => shadow.adoptedStyleSheets?.length ?? 0;
      const styles = () => [...shadow.children].filter((c) => c.matches('style[data-msui-styles]')).length;
      document.body.append(shadowHost);
      expect(adopted() + styles()).toBe(0);
      shadow.append(el);
      flush();
      expect(adopted() + styles()).toBe(1);
      expect(el.querySelector('style')).toBeNull();
      el.remove();
      await new Promise((r) => setTimeout(r, 0));
      expect(adopted() + styles()).toBe(0);
      shadowHost.remove();
    } finally {
      await viewer.dispose();
    }
  });
});
