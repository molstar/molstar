// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { describe, expect, it } from 'vitest';
import { DomProbe, flush, flushFrame, render } from '@molstar/ui/dom';
import { pointer } from '@molstar/ui/testing/gestures';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParamsForm } from '@molstar/ui/forms/params/params-form';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { loadCommandMenu } from '../views/menu/menu-view.js';
import { whereItLives } from '../views/scene/scene-inspector-view.js';
import { crowdedCif, key, microtasks } from './fixture.js';
import { sceneView } from './scene-view-fixture.js';
import { entitiesCif } from '@molstar/struct-plugin/testing';
import { isMac } from '@molstar/ui/keys/keys';

// Scene's view (viewer › Scene) over a real plugin and the real shell, the rows' actions: F-SCENE-2 (eyes), F-SCENE-4
// (search), F-LOOK-1 (Component options), the menus, the keys, EC-31, EC-35, EC-37, EC-248, F-FOCUS, and the
// inspector's representative (a representation's full form in one frame; an edit re-renders its field). The tree and
// the inspector are scene-view.test.tsx.

const S = sceneView();
const {
  open,
  popover,
  newest,
  settle,
  scene,
  rows,
  rowText,
  row,
  inspector,
  button,
  click,
  rowOfNode,
  pick,
  nodeOf,
  hostEl,
} = S;

describe('Scene', () => {
  it('F-SCENE-2: the eye on a row hides its node; EC-37: a removed node closes its inspector', async () => {
    await open();
    const comp = nodeOf('component');
    const r = row(S.plugin.models.scene.get(comp.id)!.label);
    await click(button(r, `Visibility of ${S.plugin.models.scene.get(comp.id)!.label}`));
    // a parent's eye hides what is under it too, in one group
    expect(S.plugin.models.scene.get(comp.id)!.visible).toBe(false);
    expect(S.plugin.models.scene.children(comp.id).value.every((n) => !n.visible)).toBe(true);
    await pick(comp.id);
    expect(inspector().textContent).toContain('Component');
    await S.plugin.commands.run('component.remove', { ref: comp.id });
    await settle();
    expect(inspector().textContent).toContain('Pick a row to see it here.');
  });

  it("each eye has one name and says whether it shows by aria-pressed alone; no two rows' eyes share a name", async () => {
    await open();
    const eyes = () =>
      [...scene().querySelectorAll<HTMLButtonElement>('[role="treeitem"] button[aria-pressed]')].filter((b) =>
        /^Visibility of /.test(b.getAttribute('aria-label') ?? ''),
      );
    const names = eyes().map((b) => b.getAttribute('aria-label'));
    // the structure, its components and their representations: the same representation label under each component
    expect(names.length).toBeGreaterThan(3);
    expect(new Set(names).size).toBe(names.length);
    expect(names.some((n) => /^Visibility of .+, .+/.test(n!))).toBe(true);
    const comp = nodeOf('component');
    const label = S.plugin.models.scene.get(comp.id)!.label;
    const eye = () => button(row(label), `Visibility of ${label}`);
    expect(eye()!.getAttribute('aria-pressed')).toBe('true');
    await click(eye()!);
    // hidden: the same name, not pressed
    expect(eye()!.getAttribute('aria-pressed')).toBe('false');
  });

  it('a parent shown with a child hidden: its eye reads hidden, its line says "some hidden", the row not dimmed', async () => {
    await open();
    const comp = nodeOf('component');
    const label = S.plugin.models.scene.get(comp.id)!.label;
    const child = S.plugin.models.scene.children(comp.id).value[0];
    const eye = () => button(rowOfNode(comp.id), `Visibility of ${label}`)!;
    expect(rowText(rowOfNode(comp.id))).not.toContain('some hidden');
    await S.plugin.commands.run('scene.set-visibility', { node: child.id, visible: false });
    await settle();
    // the parent itself draws: its eye in the cascade's hidden state, its line says why
    expect(S.plugin.models.scene.get(comp.id)!.visible).toBe(true);
    expect(eye().getAttribute('aria-pressed')).toBe('false');
    expect(rowText(rowOfNode(comp.id))).toContain('some hidden');
    expect(rowOfNode(comp.id).hasAttribute('data-muted')).toBe(false);
    // the parent hidden too: hidden, not "some hidden"
    await S.plugin.commands.run('scene.set-visibility', { node: comp.id, visible: false });
    await settle();
    expect(rowOfNode(comp.id).hasAttribute('data-muted')).toBe(true);
    expect(rowText(rowOfNode(comp.id))).not.toContain('some hidden');
    // all shown again: the line as it was
    await click(eye());
    expect(eye().getAttribute('aria-pressed')).toBe('true');
    expect(rowText(rowOfNode(comp.id))).not.toContain('some hidden');
  });

  it("the inspector header's eye reads its row's state: a child's eye pressed in the tree turns it, its press the tree's", async () => {
    await open();
    const comp = nodeOf('component');
    const label = S.plugin.models.scene.get(comp.id)!.label;
    const child = S.plugin.models.scene.children(comp.id).value[0];
    await pick(comp.id);
    const header = () => button(inspector(), `Visibility of ${label}`)!;
    const rowEye = () => button(rowOfNode(comp.id), `Visibility of ${label}`)!;
    expect(header().getAttribute('aria-pressed')).toBe('true');
    // the child's eye in the tree: the parent's row and the header read hidden alike
    await click(button(rowOfNode(child.id), `Visibility of ${S.plugin.models.scene.get(child.id)!.label}, ${label}`)!);
    expect(S.plugin.models.scene.get(child.id)!.visible).toBe(false);
    expect(rowEye().getAttribute('aria-pressed')).toBe('false');
    expect(header().getAttribute('aria-pressed')).toBe('false');
    // the header's line says it as the row's does
    expect(header().closest('[data-scene-inspector]')!.textContent).toContain('some hidden');
    // the header's press is the row's: everything under it shown again
    await click(header());
    expect(S.plugin.models.scene.get(child.id)!.visible).toBe(true);
    expect(header().getAttribute('aria-pressed')).toBe('true');
    expect(rowEye().getAttribute('aria-pressed')).toBe('true');
  });

  it("a representation's header eye is named as its row's: what it hides, not its component", async () => {
    await open();
    const repr = nodeOf('representation');
    await pick(repr.id);
    const name = (root: HTMLElement) => root.querySelector('[data-eye]')!.getAttribute('aria-label');
    const { label, parent } = S.plugin.models.scene.get(repr.id)!;
    expect(name(inspector())).toBe(`Visibility of ${label}, ${S.plugin.models.scene.get(parent!)!.label}`);
    expect(name(inspector())).toBe(name(rowOfNode(repr.id)));
  });

  it("the inspector header's eye shows its run busy with its row folded away", async () => {
    await open();
    const comp = nodeOf('component');
    const label = S.plugin.models.scene.get(comp.id)!.label;
    await pick(comp.id);
    // the Components group folded: the component's row is not on screen, the tree lets its row state go
    await click(row('Components').querySelector<HTMLElement>('[data-tree-toggle]')!);
    expect(rowOfNode(comp.id) ?? null).toBeNull();
    const header = () => button(inspector(), `Visibility of ${label}`)!;
    header().click();
    flush();
    expect(header().getAttribute('aria-busy')).toBe('true');
    await settle();
    expect(header().hasAttribute('aria-busy')).toBe(false);
    expect(S.plugin.models.scene.get(comp.id)!.visible).toBe(false);
  });

  it('two structures, even of one name: no two rows eyes share a name (the structure after the parent)', async () => {
    await open();
    const names = () =>
      [...scene().querySelectorAll<HTMLButtonElement>('[role="treeitem"] button[aria-pressed]')]
        .map((b) => b.getAttribute('aria-label')!)
        .filter((n) => /^Visibility of /.test(n));
    const one = names();
    expect(one.every((n) => !/, 1CBS/i.test(n))).toBe(true);
    const r = await S.plugin.api.data.loadData(
      {
        data: readFileSync(resolve(import.meta.dirname, '../../../../../data/examples/1cbs_updated.cif'), 'utf8'),
        format: 'mmcif',
        copy: true,
      } as never,
      { origin: 'host' },
    );
    expect(r.ok).toBe(true);
    await settle();
    const all = names();
    expect(all.length).toBeGreaterThan(one.length);
    expect(all.filter((n, i) => all.indexOf(n) !== i)).toEqual([]);
    // the first structure's rows took its label, the copy's its own: "(2)" tells them apart
    expect(all.some((n) => /, 1CBS$/i.test(n))).toBe(true);
    expect(all.some((n) => /, 1CBS \(2\)$/i.test(n))).toBe(true);
  });

  it("a keyboard press on an eye keeps the focus on that row's eye, its name kept, its state flipped", async () => {
    await open();
    const comp = nodeOf('component');
    const label = S.plugin.models.scene.get(comp.id)!.label;
    const eyeOf = () => rowOfNode(comp.id).querySelector<HTMLButtonElement>('button[aria-pressed]')!;
    for (const k of [' ', 'Enter']) {
      const before = eyeOf();
      const pressed = before.getAttribute('aria-pressed');
      before.focus();
      expect(document.activeElement).toBe(before);
      // a button's key is its click (the browser's), the tree's keys leave it alone
      const e = key(before, k);
      if (!e.defaultPrevented) before.click();
      await settle();
      const active = document.activeElement as HTMLElement | null;
      expect(active, k).toBe(eyeOf());
      expect(active?.getAttribute('aria-label')).toBe(`Visibility of ${label}`);
      expect(active?.getAttribute('aria-pressed')).toBe(pressed === 'true' ? 'false' : 'true');
    }
    // Space on the row itself shows or hides it, the focus staying on the row
    const row0 = rowOfNode(comp.id);
    row0.focus();
    key(row0, ' ');
    await settle();
    expect(rowOfNode(comp.id).contains(document.activeElement)).toBe(true);
  });

  it('the "…" of a component opens its menu: Focus, Rename, Remove; F-COMP: Rename in place', async () => {
    // the viewer's own container only: a menu left in the shared document by another file is not this one's
    await open();
    const comp = nodeOf('component');
    const label = S.plugin.models.scene.get(comp.id)!.label;
    await click(button(row(label), `More for ${label}`));
    const items = [...S.m!.el.querySelectorAll('[role="menuitem"]')].map((e) => e.textContent?.trim());
    expect(items).toEqual(expect.arrayContaining(['Focus', 'Rename', 'Remove']));
    // Rename: a field over the row; Enter runs component.rename
    await click(
      [...S.m!.el.querySelectorAll<HTMLElement>('[role="menuitem"]')].find((e) => e.textContent?.trim() === 'Rename')!,
    );
    const input = S.m!.el.querySelector<HTMLInputElement>('[aria-label="Component name"]')!;
    input.value = 'Protein';
    input.dispatchEvent(new Event('input', { bubbles: true }));
    input.dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true }));
    await settle();
    expect(S.ran.at(-1)).toMatchObject({ id: 'component.rename', args: { ref: comp.id, label: 'Protein' } });
    expect(row('Protein')).toBeDefined();
  });

  it('the mark of an own look stays in sight and opens its reset; the row is not picked', async () => {
    await open();
    const repr = nodeOf('representation');
    const mark = () => button(rowOfNode(repr.id), 'Has its own look');
    expect(mark()).toBeUndefined();
    const args = { ref: repr.id, path: 'type.params.ignoreLight', value: true };
    await S.plugin.commands.run('representation.update', args as never);
    await settle();
    expect(mark()!.hasAttribute('data-row-state')).toBe(true);
    await click(mark());
    const items = [...S.m!.el.querySelectorAll<HTMLElement>('[role="menuitem"]')];
    expect(items.length).toBe(1);
    await click(items[0]);
    await settle();
    expect(S.ran.at(-1)).toMatchObject({ id: 'representation.follow-look', args: { ref: repr.id } });
    expect(mark()).toBeUndefined();
    expect(rowOfNode(repr.id).getAttribute('aria-selected')).not.toBe('true');
  });

  it('Rename opens over the row as it is now, though it was made again under its menu', async () => {
    await open();
    const comp = nodeOf('component');
    const label = S.plugin.models.scene.get(comp.id)!.label;
    const before = rowOfNode(comp.id);
    await click(button(row(label), `More for ${label}`));
    const rename = [...S.m!.el.querySelectorAll<HTMLElement>('[role="menuitem"]')].find(
      (e) => e.textContent?.trim() === 'Rename',
    )!;
    // its structure folded and unfolded at once: the row is another element, its menu still open
    const structure = rowOfNode(nodeOf('structure').id);
    key(structure, 'ArrowLeft');
    flush();
    key(structure, 'ArrowRight');
    flush();
    await microtasks();
    expect(before.isConnected).toBe(false);
    await click(rename);
    expect(newest('[aria-label="Component name"]')).not.toBeNull();
  });

  it('a right-click on the "…" whose menu is open: that closes, the row’s own opens', async () => {
    await open();
    const comp = nodeOf('component');
    const label = S.plugin.models.scene.get(comp.id)!.label;
    const more = button(row(label), `More for ${label}`)!;
    await click(more);
    const o = { bubbles: true, cancelable: true, button: 2, clientX: 5, clientY: 5 };
    more.dispatchEvent(new PointerEvent('pointerdown', o));
    more.dispatchEvent(new MouseEvent('contextmenu', o));
    await settle();
    expect(S.m!.el.querySelectorAll('[role="menu"]')).toHaveLength(1);
    key(document.activeElement as HTMLElement, 'Escape');
  });

  it('a row’s menu, by a right-click or its "…", closes as the row goes', async () => {
    await open();
    for (const by of ['right', 'more']) {
      await S.plugin.commands.run('component.add', { target: 'A:12', label: 'Mine' });
      await settle();
      const id = [...S.plugin.models.scene.children(nodeOf('structure').id, 'components').value].find(
        (c) => c.label === 'Mine',
      )!.id;
      if (by === 'more') await click(button(rowOfNode(id), 'More for Mine')!);
      else {
        rowOfNode(id).dispatchEvent(
          new MouseEvent('contextmenu', { bubbles: true, cancelable: true, button: 2, clientX: 5, clientY: 5 }),
        );
        await settle();
      }
      const menus = () => S.m!.el.querySelectorAll('[role="menu"]').length;
      expect(menus()).toBe(1);
      await S.plugin.commands.run('component.remove', { ref: id });
      await settle();
      expect(menus()).toBe(0);
    }
  });

  it('the "…" of a representation: Show legend, unchecked until asked for; on by itself; off and on again', async () => {
    await open();
    await S.plugin.commands.run('view.legends', { show: false });
    await S.plugin.commands.run('representation.color-by', { target: 'all', theme: 'element-symbol' });
    await settle();
    const repr = nodeOf('representation');
    const label = S.plugin.models.scene.get(repr.id)!.label;
    const legend = async () => {
      await click(button(rowOfNode(repr.id), `More for ${label}`));
      return S.m!.el.querySelector<HTMLElement>('[role="menuitemcheckbox"]')!;
    };
    const item = await legend();
    expect(item.textContent).toContain('Show legend');
    // legends are off by default (the corner): the row is unchecked, a press shows this one alone
    expect(item.getAttribute('aria-checked')).toBe('false');
    await click(item);
    await settle();
    expect(S.ran.at(-1)).toMatchObject({ id: 'representation.set-legend', args: { ref: repr.id, show: true } });
    // this one alone: the person's choice for all of them stays
    expect(S.plugin.models.settings.group('layout').value).toMatchObject({ legends: false });
    expect(S.plugin.models.lookMenu.hiddenLegends.value.has(repr.id)).toBe(false);
    expect((await legend()).getAttribute('aria-checked')).toBe('true');
    await click(S.m!.el.querySelector<HTMLElement>('[role="menuitemcheckbox"]')!);
    expect(S.ran.at(-1)).toMatchObject({ id: 'representation.set-legend', args: { ref: repr.id, show: false } });
    expect((await legend()).getAttribute('aria-checked')).toBe('false');
    await click(S.m!.el.querySelector<HTMLElement>('[role="menuitemcheckbox"]')!);
    await settle();
    expect(S.plugin.models.lookMenu.hiddenLegends.value.has(repr.id)).toBe(false);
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

  it('Preset and Styles open the command menu at their group (view.open-commands)', async () => {
    // the menu's view is a chunk loaded at the first open
    await loadCommandMenu();
    await open();
    await click(button(scene(), 'Preset'));
    expect(S.ran.find((x) => x.id === 'view.open-commands')).toMatchObject({ args: { group: 'preset' } });
    expect(S.m!.viewer.menu.opened.value).toMatchObject({ group: 'preset' });
    const menu = S.m!.el.querySelector<HTMLElement>('[role="dialog"][aria-label="Commands"]')!;
    expect(menu.querySelector('input')!.getAttribute('placeholder')).toBe('Search in Preset');
    S.m!.viewer.menu.close();
    await click(button(scene(), 'Styles'));
    expect(S.m!.viewer.menu.opened.value).toMatchObject({ group: 'styles' });
    S.m!.viewer.menu.close();
  });

  it('F-LOOK-1: Component options is the look as a form in a popover; a change runs look.set with its key', async () => {
    await open();
    await click(button(scene(), 'Component options'));
    const pop = popover('Component options')!;
    expect(pop).not.toBeNull();
    const toggle = pop.querySelector<HTMLInputElement>('input[type="checkbox"], [role="switch"]')!;
    toggle.click();
    flush();
    await settle();
    const set = S.ran.find((x) => x.id === 'look.set');
    expect(Object.keys((set?.args as { values: object }).values)).toHaveLength(1);
  });

  it('the pointer over a row lights it (hover.set on the scene surface)', async () => {
    await open();
    rows()[0].dispatchEvent(new Event('pointerover', { bubbles: true }));
    await settle();
    expect(S.ran.find((x) => x.id === 'hover.set')).toMatchObject({ args: { surface: 'scene' } });
    rows()[0].closest('[data-scene-panel] [data-view-part]')!.dispatchEvent(new Event('pointerleave'));
    await settle();
    expect(S.ran.at(-1)).toMatchObject({ id: 'hover.clear' });
  });

  it("the inspector's representative: a representation's full form in one frame; an edit re-renders its field only", async () => {
    await open();
    const repr = nodeOf('representation');
    let rendered = 0;
    let written = 0;
    DomProbe.on = (kind) => {
      if (kind === 'render') rendered++;
      else written++;
    };
    try {
      rowOfNode(repr.id).click();
      flush();
      await settle();
      // in one frame: the header, the quick section and the full form's first level
      expect(inspector().querySelectorAll('input, [role="combobox"], button').length).toBeGreaterThan(10);
      await settle();
      // every fold open, level by level (the type's params, Advanced, a group in it)
      const openFolds = () => {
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
      };
      openFolds();
      // quiet before the baseline: a render the folds started late is not the edit's
      await settle();
      const fields = inspector().querySelectorAll('input, [role="combobox"], button').length;
      expect(fields).toBeGreaterThan(100);
      // an edit driven through the form: the field typed in, its command run, the node read back and loaded
      const input = () => {
        const label = [...inspector().querySelectorAll<HTMLElement>('[id^=msui-field]')].find(
          (e) => e.textContent === 'Aspect ratio',
        )!;
        return inspector().querySelector<HTMLInputElement>(`input[type="text"][aria-labelledby~="${label.id}"]`)!;
      };
      // a first edit, unmeasured: what it loads late (a theme's or a type's part: the form made again for a new
      // definition, viewer › Scene › Inspector) is in before the measured one, whatever ran in the file before
      input().value = '6';
      input().dispatchEvent(new Event('change', { bubbles: true }));
      flush();
      await settle();
      openFolds();
      await settle();
      const before = [rendered, written];
      input().value = '7';
      input().dispatchEvent(new Event('change', { bubbles: true }));
      flush();
      await settle();
      expect(S.ran.filter((x) => x.id === 'representation.update').at(-1)).toMatchObject({
        args: { path: 'type.params.aspectRatio', value: 7 },
      });
      // the changed field's row, and nothing of the other rows; its few writes (the value, the header's reset shown:
      // the first param that differs, the status line's words and its Undo: a button of what its command says)
      expect(rendered - before[0]).toBe(1);
      expect(written - before[1]).toBeLessThanOrEqual(14);
    } finally {
      DomProbe.on = undefined;
    }
  });

  it("L1: the status line says a type switch in the person's terms, never a param path", async () => {
    await open();
    const repr = nodeOf('representation');
    await pick(repr.id);
    const ball = [...inspector().querySelectorAll<HTMLElement>('[role="radio"], button')].find(
      (b) => b.getAttribute('aria-label') === 'Ball & Stick' || b.title === 'Ball & Stick',
    )!;
    await click(ball);
    const text = S.m!.viewer.status.current.value?.text ?? '';
    expect(text).toBe(`${S.plugin.models.scene.get(repr.parent!)!.label} shown as Ball & Stick`);
    expect(text).not.toMatch(/type\.name|'/);
  });

  it('Mod+Z with the focus on the type strip is History’s undo (a radio keeps no editing chord): the type back, the focus on the strip', async () => {
    await open();
    const repr = nodeOf('representation');
    await pick(repr.id);
    const radio = (label: string) =>
      [...inspector().querySelectorAll<HTMLElement>('[role="radio"]')].find(
        (b) => b.getAttribute('aria-label') === label || b.title === label,
      )!;
    await click(radio('Molecular Surface'));
    await settle();
    await click(radio('Gaussian Surface'));
    await settle();
    expect(S.plugin.models.scene.get(repr.id)!.label).toBe('Gaussian Surface');
    radio('Gaussian Surface').focus();
    const before = S.ran.length;
    const e = key(document.activeElement!, 'z', isMac() ? { metaKey: true } : { ctrlKey: true });
    await settle();
    expect(e.defaultPrevented).toBe(true);
    expect(S.ran.slice(before).map((r) => r.id)).toContain('history.undo');
    expect(S.plugin.models.scene.get(repr.id)!.label).toBe('Molecular Surface');
    expect(radio('Molecular Surface').getAttribute('aria-checked')).toBe('true');
    // the radio pressed stays where it was: the focus is still on the strip
    expect(document.activeElement?.closest('[role="radiogroup"]')).not.toBeNull();
  });

  it("the keys: Escape unpicks; F2 renames the picked component; a double-click focuses the row's target", async () => {
    await open();
    const comp = nodeOf('component');
    await pick(comp.id);
    key(rowOfNode(comp.id), 'F2');
    await settle();
    expect(newest('[aria-label="Component name"]')).not.toBeNull();
    key(newest('[aria-label="Component name"]')!, 'Escape');
    await settle();
    key(rowOfNode(comp.id), 'Escape');
    await settle();
    expect(rows().find((x) => x.getAttribute('aria-selected') === 'true')).toBeUndefined();
    expect(inspector().textContent).toContain('Pick a row to see it here.');
    rowOfNode(comp.id).dispatchEvent(new MouseEvent('dblclick', { bubbles: true }));
    await settle();
    expect(S.ran.filter((x) => x.id === 'focus.set').at(-1)).toMatchObject({ args: { target: `@${comp.id}` } });
  });

  it('Preset acts on the picked structure: the menu at its group, a sentence opened from it has the target', async () => {
    await open();
    await pick(nodeOf('component').id);
    await click(button(scene(), 'Preset'));
    const target = `@${nodeOf('structure').id}`;
    expect(S.ran.find((x) => x.id === 'view.open-commands')).toMatchObject({
      args: { group: 'preset', values: { target } },
    });
    // what the menu offers to every command picked in it
    expect(S.m!.viewer.menu.opened.value).toMatchObject({ group: 'preset', values: { target } });
    S.plugin.commands.open('structure.apply-preset', { offered: S.m!.viewer.menu.opened.value!.values! });
    expect(S.plugin.commands.active.value?.args().target).toBe(target);
    S.m!.viewer.menu.close();
  });

  it('Component options: a slider dragged is live and one step, Escape puts the look back with none', async () => {
    await open();
    await click(button(scene(), 'Component options'));
    // the material's numbers are in its folded group
    for (const fold of popover('Component options')!.querySelectorAll<HTMLElement>('[aria-expanded=false]')) {
      if (/material/i.test(fold.textContent ?? '')) await click(fold);
    }
    const range = popover('Component options')!.querySelector<HTMLInputElement>('input[type=range]')!;
    const look = async () => JSON.stringify((await S.plugin.api.look!.get()).value);
    const steps = () => S.plugin.models.history.steps.value.length;
    const [was, before] = [await look(), steps()];
    const from = range.value;
    const press = (type: string) => range.dispatchEvent(pointer(type, { x: 0, y: 0 }));
    const to = async (v: string) => {
      range.value = v;
      range.dispatchEvent(new Event('input', { bubbles: true }));
      flushFrame();
      await settle();
    };
    const places = [0.25, 0.5, 0.75].map((t) => {
      const [min, max, step] = [Number(range.min), Number(range.max), Number(range.step)];
      return String(min + Math.round(((max - min) * t) / step) * step);
    });
    press('pointerdown');
    for (const v of places) await to(v);
    expect(await look()).not.toBe(was);
    range.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    press('pointerup');
    await settle();
    expect([await look(), range.value, steps()]).toEqual([was, from, before]);
    press('pointerdown');
    for (const v of places) await to(v);
    press('pointerup');
    await settle();
    expect(await look()).not.toBe(was);
    expect(steps()).toBe(before + 1);
  });

  it('Component options follows an undo while open', async () => {
    await open();
    await click(button(scene(), 'Component options'));
    const pop = () => popover('Component options')!;
    const toggle = () => pop().querySelector<HTMLInputElement>('input[type="checkbox"], [role="switch"]')!;
    const before = toggle().checked ?? toggle().getAttribute('aria-checked');
    toggle().click();
    flush();
    await settle();
    await S.plugin.commands.run('history.undo');
    await settle();
    expect(toggle().checked ?? toggle().getAttribute('aria-checked')).toBe(before);
  });

  it('EC-31: a long name: the row and the inspector carry it whole; the eye and "…" titles follow a rename', async () => {
    await open();
    const comp = nodeOf('component');
    const long = 'Cellular retinoic acid-binding protein type II, the whole polymer chain';
    await S.plugin.commands.run('component.rename', { ref: comp.id, label: long });
    await settle();
    await pick(comp.id);
    expect(rowText(rowOfNode(comp.id))).toContain(long);
    expect(inspector().textContent).toContain(long);
    expect(button(rowOfNode(comp.id), `More for ${long}`)).toBeDefined();
    expect(button(rowOfNode(comp.id), `Visibility of ${long}`)).toBeDefined();
  });

  it('EC-248: a param the form draws no control for opens where it lives (the state tree at the node)', async () => {
    await open();
    const form = new ParamsFormModel({
      source: { type: 'node-ref', defaultValue: 'x', label: 'Source' } as unknown as PD.Any,
    });
    const host = hostEl();
    const dispose = render(
      () => (
        <ParamsForm
          form={form}
          elsewhere={whereItLives({ plugin: S.plugin, viewer: S.m!.viewer } as never)('node-1')}
        />
      ),
      host,
    );
    [...host.querySelectorAll('button')].find((b) => b.textContent === 'Open where it lives')!.click();
    await settle();
    expect(S.ran.at(-1)).toMatchObject({
      id: 'view.open',
      args: { view: 'state-tree', context: { node: 'node-1', path: 'source' } },
    });
    dispose();
  });

  it('EC-35: 2,000 chains shown in full: a one-node change renders a bounded few, one pointer listener for the rows', async () => {
    const r = await S.plugin.api.data.loadData({ data: crowdedCif(2000), format: 'mmcif' }, { origin: 'host' });
    expect(r.ok, r.message).toBe(true);
    await open(false);
    await click(row('Entities'));
    rowOfNode(nodeOf('structure').id);
    const entitiesRow = row('Entities');
    entitiesRow.querySelector<HTMLElement>('[data-tree-toggle]')!.click();
    flush();
    await settle();
    const entity = rows().find((x) => x.getAttribute('aria-level') === '3')!;
    entity.querySelector<HTMLElement>('[data-tree-toggle]')!.click();
    flush();
    await settle();
    // the one row that is not data (viewer › Scene › Other rows): a link, no eye and no menu
    const more = row(/^Show all \(2,000\)/);
    expect(more.hasAttribute('data-link')).toBe(true);
    expect(more.querySelectorAll('button')).toHaveLength(0);
    // (Show fewer, after the 2,000 rows, is out of the tree's window here: the same row kind, drawn the same)
    await click(more);
    let rendered = 0;
    DomProbe.on = (kind) => {
      if (kind === 'render') rendered++;
    };
    try {
      const comp = nodeOf('component');
      await S.plugin.commands.run('scene.set-visibility', { node: comp.id, visible: false });
      await settle();
      expect(rendered).toBeLessThanOrEqual(10);
    } finally {
      DomProbe.on = undefined;
    }
  });

  it('F-FOCUS: focused from Entities (a double-click), the Focus group its row with Keep this view and Clear focus, its options in the inspector', async () => {
    await open();
    const focusKey = (k: string) =>
      scene().querySelector(`[data-scene-key="${k}"]`)?.closest<HTMLElement>('[role="treeitem"]') as HTMLElement;
    // nothing focused: no Focus group, nothing offered there (focusing is Entities' and the canvas')
    expect(rows().some((r) => rowText(r).startsWith('Focus'))).toBe(false);
    await click(row('Entities').querySelector<HTMLElement>('[data-tree-toggle]')!);
    await settle();
    await click(row('RETINOIC ACID').querySelector<HTMLElement>('[data-tree-toggle]')!);
    await settle();
    const rea = row('REA 200 | A [B in the file]');
    rea.dispatchEvent(new MouseEvent('dblclick', { bubbles: true }));
    flush();
    await settle();
    expect(S.ran.filter((x) => x.id === 'focus.set').at(-1)).toBeDefined();
    const focused = focusKey('focus:current');
    expect(focused).toBeDefined();
    expect(rowText(focused)).toMatch(/^REA 200 \| A \[B in the file\]/);
    expect(button(focused, 'Keep this view')).toBeDefined();
    expect(button(focused, 'Clear focus')).toBeDefined();
    // picked: its options in the inspector, the radius among them; a click frames nothing (it picks only)
    const frames = () => S.ran.filter((x) => x.id === 'camera.frame').length;
    const framed = frames();
    await click(focused);
    expect(frames()).toBe(framed);
    expect(inspector().textContent).toContain('Show surroundings');
    // Frame again: the first of the header's common actions
    const frameAgain = [...inspector().querySelectorAll<HTMLButtonElement>('button')].find(
      (b) => b.textContent?.trim() === 'Frame again',
    )!;
    await click(frameAgain);
    expect(frames()).toBe(framed + 1);
    const label = [...inspector().querySelectorAll<HTMLElement>('[id^=msui-field]')].find(
      (e) => e.textContent === 'Radius',
    )!;
    const input = inspector().querySelector<HTMLInputElement>(`input[type="text"][aria-labelledby~="${label.id}"]`)!;
    input.value = '9';
    input.dispatchEvent(new Event('change', { bubbles: true }));
    flush();
    await settle();
    expect(S.plugin.models.focus.current.value?.options.surroundings).toBe(9);
    // Enter in the number field keeps the camera where it is: Frame again is its button's press only
    const framedBefore = frames();
    input.focus();
    key(input, 'Enter');
    await microtasks();
    await settle();
    expect(frames()).toBe(framedBefore);
    // each thing said once: the radius, the drawing's switch among the options, its params in one closed fold
    const names = () =>
      [...inspector().querySelectorAll<HTMLElement>('[id^=msui-field]')].map((e) => e.textContent).filter(Boolean);
    expect(names().filter((n) => n === 'Surroundings')).toEqual([]);
    expect(names().slice(0, 4)).toEqual(['Radius', 'Show interactions', 'Frame', 'Show surroundings']);
    expect(inspector().textContent).not.toContain('Ignore light');
    const fold = () => button(inspector(), 'How they are drawn');
    await click(fold());
    expect(inspector().textContent).toContain('Ignore light');
    const turn = () => {
      const l = [...inspector().querySelectorAll<HTMLElement>('[id^=msui-field]')].find(
        (e) => e.textContent === 'Show surroundings',
      )!;
      return inspector().querySelector<HTMLElement>(`[role="switch"][aria-labelledby~="${l.id}"]`)!;
    };
    await click(turn());
    expect(turn().getAttribute('aria-checked')).toBe('false');
    expect(fold()).toBeUndefined();
    await click(turn());
    // the focus's own: the viewer switches the background's at its start
    const switched = S.ran
      .filter((x) => x.id === 'behavior.set-enabled')
      .map((x) => x.args as { id: string; on: boolean })
      .filter((a) => a.id === 'focus.behavior.surroundings');
    expect(switched.map((a) => a.on)).toEqual([false, true]);
    expect(fold()).toBeDefined();
    // the person's layer forgotten: the next test starts from the composition's
    await S.plugin.commands.run('behavior.reset', { id: 'focus.behavior.surroundings' });
    await settle();
    await click(button(focusKey('focus:current'), 'Clear focus'));
    expect(S.plugin.models.focus.current.value).toBeUndefined();
    expect(focusKey('focus:current')).toBeFalsy();
    expect(inspector().textContent).toContain('Pick a row to see it here.');
  });
});

describe("Scene's Focus group: a click picks only", () => {
  it('a recent row: a click picks it (its facts in the inspector, nothing run); Focus again in its header; Enter picks', async () => {
    await open();
    const focusRow = (k: string) =>
      scene().querySelector(`[data-scene-key^="${k}"]`)?.closest<HTMLElement>('[role="treeitem"]') as HTMLElement;
    await click(row('Entities').querySelector<HTMLElement>('[data-tree-toggle]')!);
    await settle();
    await click(row('RETINOIC ACID').querySelector<HTMLElement>('[data-tree-toggle]')!);
    await settle();
    for (const label of ['REA 200 | A [B in the file]', 'RETINOIC ACID']) {
      row(label).dispatchEvent(new MouseEvent('dblclick', { bubbles: true }));
      flush();
      await settle();
    }
    await click(row('Recent'));
    const recent = focusRow('focus:recent:');
    expect(rowText(recent)).toMatch(/^REA 200/);
    const again = () => S.ran.filter((x) => x.id === 'focus.again').length;
    await click(recent);
    expect(again()).toBe(0);
    expect(recent.getAttribute('aria-selected')).toBe('true');
    await settle();
    expect(inspector().textContent).toContain('Recent focus');
    const action = [...inspector().querySelectorAll<HTMLButtonElement>('button')].find(
      (b) => b.textContent?.trim() === 'Focus again',
    )!;
    // a keyboard press (Enter on the focused button, its click)
    action.focus();
    key(action, 'Enter');
    action.click();
    flush();
    await settle();
    await settle();
    expect(again()).toBe(1);
    // focused again: the focused row picked in its place, its options shown
    expect(focusRow('focus:current').getAttribute('aria-selected')).toBe('true');
    expect(inspector().textContent).toContain('Show surroundings');
    // the focus on the focused row's inspector's first action (dom §7), never the page
    const first = inspector().querySelector<HTMLElement>('[data-scene-actions] button')!;
    expect(document.activeElement).toBe(first);
    // Enter on a recent row picks it, as on every row
    const other = focusRow('focus:recent:');
    other.focus();
    key(other, 'Enter');
    await settle();
    expect(other.getAttribute('aria-selected')).toBe('true');
    expect(again()).toBe(1);
  });
});

describe("Scene's Entities and the inspector apart", () => {
  it("a glycan's saccharides: each row's icon its SNFG symbol (shape, colors), its name in the tooltip", async () => {
    const r = await S.plugin.api.data.loadData({ data: entitiesCif(), format: 'mmcif' } as never, { origin: 'host' });
    expect(r.ok).toBe(true);
    await open(false);
    await click(row('Entities').querySelector<HTMLElement>('[data-tree-toggle]')!);
    await settle();
    await click(row('Man3GlcNAc2').querySelector<HTMLElement>('[data-tree-toggle]')!);
    await settle();
    const glyph = (text: string) => row(text).querySelector<SVGSVGElement>('svg[data-snfg]')!;
    // SNFG's GlcNAc a blue cube, Man a green sphere (the engine's colors: the S.plugin's tests hold them to its map)
    const nag = glyph('NAG 701 | A [D in the file]');
    expect(nag.dataset.snfg).toBe('cube');
    expect(nag.querySelector('polygon')!.getAttribute('fill')).toBe('#0090bc');
    const man = glyph('MAN 704 | A [D in the file]');
    expect(man.dataset.snfg).toBe('sphere');
    expect(man.querySelector('circle')!.getAttribute('fill')).toBe('#00a651');
    expect(man.closest('[data-tip]')!.getAttribute('data-tip')).toMatch(/\(MAN\)$/);
    expect(man.getAttribute('aria-label')).toMatch(/\(MAN\)$/);
    // a ligand's row keeps its kind icon
    expect(row('PROTOPORPHYRIN').querySelector('svg[data-snfg]')).toBeNull();
  });

  it('a focus from Entities keeps every row open as it was (the Focus group added below)', async () => {
    const r = await S.plugin.api.data.loadData({ data: entitiesCif(), format: 'mmcif' } as never, { origin: 'host' });
    expect(r.ok).toBe(true);
    await open(false);
    await click(row('Entities').querySelector<HTMLElement>('[data-tree-toggle]')!);
    await settle();
    await click(row('PROTOPORPHYRIN').querySelector<HTMLElement>('[data-tree-toggle]')!);
    await settle();
    const hem = row('HEM 508 | A [B in the file]');
    hem.click();
    hem.click();
    hem.dispatchEvent(new MouseEvent('dblclick', { bubbles: true }));
    flush();
    await settle();
    expect(S.plugin.models.focus.current.value).toBeDefined();
    expect(row('Entities').getAttribute('aria-expanded')).toBe('true');
    expect(row('PROTOPORPHYRIN').getAttribute('aria-expanded')).toBe('true');
    expect(row('HEM 508 | A [B in the file]')).toBeDefined();
  });

  it('Scene shown again (another tab, then Scene): its rows open and shown in full as the person left them', async () => {
    await open();
    await click(row('Entities').querySelector<HTMLElement>('[data-tree-toggle]')!);
    await settle();
    expect(row('Entities').getAttribute('aria-expanded')).toBe('true');
    await S.m!.viewer.run('view.open', { view: 'home' });
    await settle();
    await S.m!.viewer.run('view.open', { view: 'scene' });
    await settle();
    expect(row('Entities').getAttribute('aria-expanded')).toBe('true');
  });
});
