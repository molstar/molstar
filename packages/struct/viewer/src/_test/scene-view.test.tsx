// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { DomProbe, flush } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import { defaultPlugin, load1cbs, microtasks, mountViewer } from './fixture.js';

// Scene's view (viewer › Scene) over a real plugin and the real shell, a test per row: F-SCENE-1…6 (the tree, eyes,
// lazy rows, search, the inspector, the picked row), F-LOOK-1 (Component options), F-REPR-1…3 (the quick section),
// EC-37, and the inspector's representative (a representation's full form in one frame; an edit re-renders its field).

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
});
afterAll(async () => {
  await plugin?.dispose();
});

type Mounted = Awaited<ReturnType<typeof mountViewer>>;
let m: Mounted | undefined;
let ran: { id: string; args: unknown }[] = [];
let stop: (() => void) | undefined;
afterEach(async () => {
  stop?.();
  await m?.close();
  m = undefined;
  ran = [];
  await plugin.commands.run('scene.inspect', { node: null });
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});

async function open(loaded = true) {
  if (loaded) await load1cbs(plugin);
  m = await mountViewer(plugin);
  const sub = plugin.events.command.subscribe((e) => ran.push({ id: e.id, args: e.args }));
  stop = () => sub.unsubscribe();
  await m.viewer.run('view.open', { view: 'scene' });
  await settle();
  return m;
}

const settle = async () => {
  await plugin.settle();
  await microtasks(8);
};

const scene = () => m!.el.querySelector('[data-msui-view="core.tab.scene"]') as HTMLElement;
const rows = () => [...scene().querySelectorAll<HTMLElement>('[role="treeitem"]')];
const rowText = (r: HTMLElement) => r.textContent ?? '';
const row = (text: string | RegExp) =>
  rows().find((r) => (typeof text === 'string' ? rowText(r).startsWith(text) : text.test(rowText(r))))!;
const inspector = () => scene().querySelector('[data-scene-inspector]') as HTMLElement;
const button = (root: HTMLElement, title: string) =>
  [...root.querySelectorAll<HTMLButtonElement>('button')].find(
    (b) => b.title === title || b.getAttribute('aria-label') === title || b.textContent?.trim() === title,
  )!;
const click = async (el: HTMLElement) => {
  el.click();
  flush();
  await settle();
};
const nodeOf = (kind: string) =>
  [
    ...(function* () {
      const s = plugin.models.scene;
      const visit = function* (id: string): Generator<{ id: string; kind: string; parent?: string }> {
        for (const c of [...s.children(id).value, ...s.children(id, 'components').value]) {
          yield c;
          yield* visit(c.id);
        }
      };
      for (const r of s.roots.value) {
        yield r;
        yield* visit(r.id);
      }
    })(),
  ].find((n) => n.kind === kind)!;

describe('Scene', () => {
  it('F-SCENE-1: nothing loaded says so, with Open Home', async () => {
    await open(false);
    expect(scene().textContent).toContain('Nothing loaded. Open Home or drop a file here.');
    expect(button(scene(), 'Open Home')).toBeDefined();
  });

  it('F-SCENE-1: the tree: the structure with its facts, Entities, Sequence, Components and their representations', async () => {
    await open();
    const labels = rows().map(rowText);
    expect(labels[0]).toMatch(/^1CBS/);
    expect(labels.some((l) => l.startsWith('Entities'))).toBe(true);
    expect(labels.some((l) => l.startsWith('Components'))).toBe(true);
    expect(rows().filter((r) => r.getAttribute('aria-level') === '3').length).toBeGreaterThan(0);
    // the toolbar: Preset, Styles, Search, Component options
    for (const t of ['Preset', 'Styles', 'Search the scene', 'Component options'])
      expect(button(scene(), t)).toBeDefined();
    expect(inspector().textContent).toContain('Pick a row to see it here.');
  });

  it('F-SCENE-6, F-SCENE-5: a row picked is inspected: its header, kind, the type strip, the swatches, the full form', async () => {
    await open();
    const repr = nodeOf('representation');
    const label = plugin.models.scene.get(repr.id)!.label;
    await click(rows().find((x) => Number(x.getAttribute('aria-level')) >= 3 && rowText(x).startsWith(label))!);
    expect(ran.at(-1)).toMatchObject({ id: 'scene.inspect', args: { node: repr.id } });
    expect(rows().find((x) => x.getAttribute('aria-selected') === 'true')).toBeDefined();
    const text = inspector().textContent!;
    expect(text).toContain('Representation');
    expect(inspector().querySelector('[role="radiogroup"], [role="group"]')).not.toBeNull();
    expect(text).toContain('Type');
    expect(text).toContain('Opacity');
    expect(text).toContain('Color Theme');
    // the title names the component the representation is of
    expect(text.startsWith(plugin.models.scene.get(repr.parent!)!.label)).toBe(true);
  });

  it('F-REPR-1, EC-38: a type from the strip runs representation.update at type.name, in place', async () => {
    await open();
    const repr = nodeOf('representation');
    await plugin.commands.run('scene.inspect', { node: repr.id });
    await settle();
    const spacefill = [...inspector().querySelectorAll<HTMLElement>('[role="radio"], button')].find(
      (b) => b.getAttribute('aria-label') === 'Spacefill' || b.title === 'Spacefill',
    )!;
    await click(spacefill);
    expect(ran.at(-1)).toMatchObject({
      id: 'representation.update',
      args: { ref: repr.id, path: 'type.name', value: 'spacefill' },
    });
    expect(inspector().textContent).toContain('Spacefill');
  });

  it('F-SCENE-2: the eye on a row hides its node; EC-37: a removed node closes its inspector', async () => {
    await open();
    const comp = nodeOf('component');
    const r = row(plugin.models.scene.get(comp.id)!.label);
    await click(button(r, `Show or hide ${plugin.models.scene.get(comp.id)!.label}`));
    expect(ran.at(-1)).toMatchObject({ id: 'scene.set-visibility', args: { node: comp.id, visible: false } });
    expect(plugin.models.scene.get(comp.id)!.visible).toBe(false);
    await plugin.commands.run('scene.inspect', { node: comp.id });
    await settle();
    expect(inspector().textContent).toContain('Component');
    await plugin.commands.run('component.remove', { ref: comp.id });
    await settle();
    expect(inspector().textContent).toContain('Pick a row to see it here.');
  });

  it('the "…" of a component opens its menu: Focus, Rename, Remove; F-COMP: Rename in place', async () => {
    await open();
    const comp = nodeOf('component');
    const label = plugin.models.scene.get(comp.id)!.label;
    await click(button(row(label), `More for ${label}`));
    const items = [...document.querySelectorAll('[role="menuitem"]')].map((e) => e.textContent?.trim());
    expect(items).toEqual(expect.arrayContaining(['Focus', 'Rename', 'Remove']));
    // Rename: a field over the row; Enter runs component.rename
    await click(
      [...document.querySelectorAll<HTMLElement>('[role="menuitem"]')].find((e) => e.textContent?.trim() === 'Rename')!,
    );
    const input = document.querySelector<HTMLInputElement>('[aria-label="Component name"]')!;
    input.value = 'Protein';
    input.dispatchEvent(new Event('input', { bubbles: true }));
    input.dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true }));
    await settle();
    expect(ran.at(-1)).toMatchObject({ id: 'component.rename', args: { ref: comp.id, label: 'Protein' } });
    expect(row('Protein')).toBeDefined();
  });

  it("F-SCENE-4: Search takes the toolbar's place; typing lists the matches; none says so", async () => {
    await open();
    await click(button(scene(), 'Search the scene'));
    const input = scene().querySelector<HTMLInputElement>('input[aria-label="Search the scene"]')!;
    expect(input).not.toBeNull();
    input.value = 'nothing-like-this';
    input.dispatchEvent(new Event('input', { bubbles: true }));
    flush();
    await settle();
    expect(scene().textContent).toContain("Nothing matches 'nothing-like-this'.");
    await click(button(scene(), 'Close the search'));
    expect(button(scene(), 'Preset')).toBeDefined();
  });

  it('Preset and Styles open the command menu at their group (view.open with the group)', async () => {
    await open();
    await click(button(scene(), 'Preset'));
    expect(ran.find((x) => x.id === 'view.open' && (x.args as { view: string }).view === 'commands')).toMatchObject({
      args: { view: 'commands', context: { group: 'preset' } },
    });
  });

  it('F-LOOK-1: Component options is the look as a form in a popover; a change runs look.set with its key', async () => {
    await open();
    await click(button(scene(), 'Component options'));
    const pop = document.querySelector<HTMLElement>('[role="dialog"][aria-label="Component options"]')!;
    expect(pop).not.toBeNull();
    const toggle = pop.querySelector<HTMLInputElement>('input[type="checkbox"], [role="switch"]')!;
    toggle.click();
    flush();
    await settle();
    const set = ran.find((x) => x.id === 'look.set');
    expect(Object.keys((set?.args as { values: object }).values)).toHaveLength(1);
  });

  it('the pointer over a row lights it (hover.set on the scene surface)', async () => {
    await open();
    rows()[0].dispatchEvent(new Event('pointerenter'));
    await settle();
    expect(ran.find((x) => x.id === 'hover.set')).toMatchObject({ args: { surface: 'scene' } });
    rows()[0].dispatchEvent(new Event('pointerleave'));
    await settle();
    expect(ran.at(-1)).toMatchObject({ id: 'hover.clear' });
  });

  it("the inspector's representative: a representation's full form in one frame; an edit re-renders its field only", async () => {
    await open();
    const repr = nodeOf('representation');
    let rendered = 0;
    DomProbe.on = (kind) => {
      if (kind === 'render') rendered++;
    };
    try {
      await plugin.commands.run('scene.inspect', { node: repr.id });
      flush();
      // in one frame: the header, the quick section and the full form's first level
      expect(inspector().querySelectorAll('input, [role="combobox"], button').length).toBeGreaterThan(10);
      await settle();
      // every fold open, level by level (the type's params, Advanced, a group in it)
      for (let k = 0; k < 4; k++) {
        const folds = [
          ...inspector().querySelectorAll<HTMLButtonElement>(
            'button[aria-expanded="false"]:not([aria-haspopup]):not([role="combobox"])',
          ),
        ];
        if (!folds.length) break;
        for (const d of folds) d.click();
        flush();
      }
      const fields = inspector().querySelectorAll('input, [role="combobox"], button').length;
      const before = rendered;
      await plugin.commands.run('representation.update', { ref: repr.id, path: 'type.params.aspectRatio', value: 7 });
      await settle();
      // the changed field's row (and nothing of the other rows)
      expect(fields).toBeGreaterThan(100);
      expect(rendered - before).toBeLessThanOrEqual(2);
    } finally {
      DomProbe.on = undefined;
    }
  });
});
