// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { flush, render } from '@molstar/ui/dom';
import { viewOpen } from '@molstar/ui/shell/layout';
import type { StructPlugin } from '@molstar/struct-plugin';
import { until as waitUntil } from '@molstar/test-harness/wait';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { RootRef, StateTreePageModel } from '../views/state-tree/state-tree-model.js';
import { StateTreeBody, StateTreeTools } from '../views/state-tree/state-tree-page.js';
import { loadStateTreePage } from '../views/state-tree/state-tree-view.js';
import { defaultPlugin, load1cbs, microtasks, mountViewer } from './fixture.js';
import { broken, Fragile, failedCell, fakeHost, fragile, Holder } from './state-tree-fixture.js';

// The state tree page in jsdom (viewer › State tree) over a real plugin and the real shell: opened by its command at
// Scene's pick, the rows, the filter, a fold, the cell's Update, a v5 action from "…"; over a fake tree (a failed cell
// stays only from outside a command): the failed count, Retry, the split, 10,000 rows kept virtual.

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
  await loadStateTreePage();
});
afterAll(async () => {
  await plugin?.dispose();
});

type Mounted = Awaited<ReturnType<typeof mountViewer>>;
let m: Mounted | undefined;
let ran: { id: string; args: Record<string, unknown> }[] = [];
let stop: (() => void) | undefined;
const disposers: (() => void)[] = [];
afterEach(async () => {
  stop?.();
  for (const d of disposers.splice(0)) d();
  await m?.close();
  m = undefined;
  ran = [];
  fragile.max = Number.POSITIVE_INFINITY;
  for (const el of document.querySelectorAll('[role="menu"]')) el.remove();
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});

const settle = async () => {
  await (m ? m.viewer.settle() : plugin.settle());
  await microtasks();
};

async function open() {
  await load1cbs(plugin);
  plugin.models.history.clear();
  m = await mountViewer(plugin);
  const sub = plugin.events.command.subscribe((e) => {
    if (!(e.id === 'settings.set' && (e.args as { area?: string }).area === 'layout'))
      ran.push({ id: e.id, args: e.args as Record<string, unknown> });
  });
  stop = () => sub.unsubscribe();
  return m;
}

const page = () => m!.el.querySelector<HTMLElement>('[data-state-tree-page]');
const rowsIn = (root: ParentNode) => [...root.querySelectorAll<HTMLElement>('[role="treeitem"]')];
const rowOf = (root: ParentNode, ref: string) =>
  root.querySelector(`[data-state-tree-ref="${ref}"]`)?.closest<HTMLElement>('[role="treeitem"]') ?? null;
const button = (root: ParentNode, name: string) =>
  [...root.querySelectorAll<HTMLButtonElement>('button')].find(
    (b) => b.title === name || b.getAttribute('aria-label') === name || b.textContent?.trim() === name,
  );
const click = async (el: HTMLElement) => {
  el.click();
  flush();
  await settle();
};
// waited on, a busy machine's budget (a wait is a generous budget: CI is slower than a laptop), not 50 macrotasks
const until = (test: () => boolean) =>
  waitUntil(
    () => {
      flush();
      expect(test()).toBe(true);
    },
    { timeout: 60_000, interval: 5 },
  );
const nodeOf = (kind: string) => plugin.models.stateTree.nodes.find((n) => n.kind === kind)!;

async function openPage(args: object = {}) {
  await m!.viewer.run('view.state-tree', args);
  await settle();
  await until(() => !!page());
}

describe('the panel (F-TREE-1)', () => {
  it('opens by its command at the cell of Scene’s picked row, in Scene’s place, split as it', async () => {
    await open();
    await m!.viewer.run('view.open', { view: 'scene' });
    await settle();
    const scene = m!.el.querySelector<HTMLElement>('[data-msui-view="core.tab.scene"]')!;
    const cartoon = nodeOf('representation');
    const row = scene.querySelector(`[data-scene-key="${cartoon.ref}"]`)!.closest<HTMLElement>('[role="treeitem"]')!;
    await click(row);
    await openPage();
    expect(m!.viewer.shell.page.value).toBeUndefined();
    expect(viewOpen(m!.viewer.shell.layout.value, 'core.tab.scene')).toBe(true);
    expect(rowOf(page()!, cartoon.ref)!.getAttribute('aria-selected')).toBe('true');
    // the part below shows that cell, a divider between (ui's ViewSplit)
    const column = page()!.querySelector<HTMLElement>('[data-state-tree-cell]')!;
    expect(column.textContent).toContain(cartoon.label);
    expect(page()!.querySelector('[role="separator"][aria-label="Resize the cell"]')).not.toBeNull();
    // in Scene, not on the rail; no Add under the root (the root is filled from Home)
    expect(m!.el.querySelector('nav button[aria-label="State tree"]')).toBeNull();
    expect(button(page()!, 'Add under the root')).toBeUndefined();
    // the old page's id still opens it
    expect((await m!.viewer.run('view.open', { view: 'core.page.state-tree' })).ok).toBe(true);
    // at a node named
    const structure = nodeOf('structure');
    await openPage({ node: structure.ref });
    expect(rowOf(page()!, structure.ref)!.getAttribute('aria-selected')).toBe('true');
  });

  it('view.state-tree names its node as the state commands do: a ref or a selector of one; several are ambiguous', async () => {
    await open();
    await openPage({ node: 'representation[label=Cartoon]' });
    expect(rowOf(page()!, nodeOf('representation').ref)!.getAttribute('aria-selected')).toBe('true');
    const r = await m!.viewer.run('view.state-tree', { node: 'representation' });
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.state.ambiguous' } });
  });

  it('a failed row’s mark says its reason, following the cell', async () => {
    await open();
    const ref = await failedCell(plugin);
    await openPage({ node: ref });
    const mark = () => rowOf(page()!, ref)!.querySelector<HTMLElement>('[data-state-tree-failed]');
    expect(mark()!.getAttribute('data-tip')).toContain('broken on purpose');
    broken.fail = false;
    await m!.viewer.run('state.update', { ref, params: {}, force: true });
    await settle();
    expect(mark()).toBeNull();
  });

  it('rows: a level a step (aria-level), the label and kind icon, no transformer id; a chevron folds the cell', async () => {
    await open();
    await openPage();
    const all = rowsIn(page()!);
    expect(all.length).toBe(plugin.models.stateTree.nodes.length);
    expect(all.map((r) => Number(r.getAttribute('aria-level')))).toEqual(
      plugin.models.stateTree.nodes.map((n) => n.depth + 1),
    );
    expect(page()!.querySelector('[role="tree"]')!.textContent).not.toMatch(/ms-plugin\./);
    const structure = nodeOf('structure');
    const toggle = rowOf(page()!, structure.ref)!.querySelector<HTMLElement>('[data-tree-toggle]')!;
    await click(toggle);
    expect(ran.find((r) => r.id === 'state.set-collapsed')?.args).toEqual({ ref: structure.ref, collapsed: true });
    await until(() => !rowOf(page()!, nodeOf('component').ref));
    expect(plugin.models.history.steps.value.length).toBe(0);
  });

  it('the filter keeps the matches and the cells above them; nothing matching says so with Clear', async () => {
    await open();
    await openPage();
    const input = m!.el.querySelector<HTMLInputElement>('input[aria-label="Filter cells"]')!;
    input.value = 'cartoon';
    input.dispatchEvent(new Event('input', { bubbles: true }));
    flush();
    const shown = rowsIn(page()!).map((r) =>
      r.querySelector('[data-state-tree-ref]')!.getAttribute('data-state-tree-ref'),
    );
    expect(shown.at(-1)).toBe(nodeOf('representation').ref);
    expect(shown).toContain(nodeOf('structure').ref);
    expect(shown.length).toBeLessThan(plugin.models.stateTree.nodes.length);
    input.value = 'zzz';
    input.dispatchEvent(new Event('input', { bubbles: true }));
    flush();
    expect(page()!.textContent).toContain("Nothing matches 'zzz'.");
    await click(button(page()!, 'Clear')!);
    expect(rowsIn(page()!).length).toBe(plugin.models.stateTree.nodes.length);
  });
});

describe('a row’s async state (ui styles §8.5, ui’s `Pending`)', () => {
  it('Scene’s eye and the state tree’s, on a deferred command: one key, both aria-busy at once and pressable (a press turns it back), a spinner in the eye’s place after a wait, until it settles', async () => {
    await open();
    // the visibility commands held until released (deferred), every other run as it is
    const gates: (() => void)[] = [];
    const commands = plugin.commands as unknown as { run(id: string, ...rest: unknown[]): Promise<unknown> };
    const original = commands.run.bind(commands);
    const spy = vi
      .spyOn(commands, 'run')
      .mockImplementation((id: string, ...rest: unknown[]) =>
        id === 'scene.set-visibility' || id === 'state.set-visibility'
          ? new Promise<void>((go) => gates.push(go)).then(() => original(id, ...rest))
          : original(id, ...rest),
      );
    disposers.push(() => spy.mockRestore());
    /** The eye of a row, and what the row and the eye say. */
    const state = (row: HTMLElement) => {
      const eye = row.querySelector<HTMLButtonElement>('button[aria-pressed]')!;
      return {
        row: row.getAttribute('aria-busy'),
        eye: eye.getAttribute('aria-busy'),
        disabled: eye.getAttribute('aria-disabled') === 'true',
        spinner: !!eye.querySelector('.msui-working-spinner'),
        // the eye's own icon kept, hidden while the spinner is in its place
        eyeHidden: !!eye.querySelector('[data-spinner="slot"] > svg'),
      };
    };
    const idle = { row: null, eye: null, disabled: false, spinner: false, eyeHidden: false };
    const pressed = { row: 'true', eye: 'true', disabled: false, spinner: false, eyeHidden: false };
    const busy = { ...pressed, spinner: true, eyeHidden: true };
    const cartoon = nodeOf('representation');

    // one: Scene's row
    await m!.viewer.run('view.open', { view: 'scene' });
    await settle();
    const scene = () => m!.el.querySelector<HTMLElement>('[data-msui-view="core.tab.scene"]')!;
    const sceneRow = () =>
      scene().querySelector(`[data-scene-key="${cartoon.ref}"]`)!.closest<HTMLElement>('[role="treeitem"]')!;
    expect(state(sceneRow())).toEqual(idle);
    sceneRow().querySelector<HTMLButtonElement>('button[aria-pressed]')!.click();
    flush();
    await microtasks();
    expect(state(sceneRow())).toEqual(pressed);
    await until(() => state(sceneRow()).spinner);
    expect(state(sceneRow())).toEqual(busy);

    // two: the state tree's row, while Scene's still runs: the same edit, at work with no press of its own
    await openPage({ node: cartoon.ref });
    const treeRow = () => rowOf(page()!, cartoon.ref)!;
    expect(treeRow().querySelector('button[aria-pressed]')!.getAttribute('aria-pressed')).toBe('false');
    await until(() => state(treeRow()).spinner);
    expect(state(treeRow())).toEqual(busy);

    // released: each settles, and the row says so
    expect(gates).toHaveLength(1);
    for (const go of gates.splice(0)) go();
    await settle();
    // once shown it stays a while (ui action §5)
    await until(() => !state(treeRow()).spinner);
    expect(state(treeRow())).toEqual(idle);
    m!.viewer.stateTree.back();
    await settle();
    await until(() => !state(sceneRow()).spinner);
    expect(state(sceneRow())).toEqual(idle);
  });
});

describe('the cell’s column (F-TREE-1)', () => {
  /** A holder at the root, opened at it. */
  async function holderPicked() {
    await open();
    const r = await m!.viewer.run('state.apply', { parent: RootRef, transformer: Holder.id, params: { n: 1 } });
    const ref = (r as { value?: { ref: string } }).value!.ref;
    plugin.models.history.clear();
    await openPage({ node: ref });
    const column = () => page()!.querySelector<HTMLElement>('[data-state-tree-cell]')!;
    await until(() => !!column().querySelector('[data-state-tree-form] input[type="text"]'));
    return { ref, column };
  }
  const setField = (column: HTMLElement, value: string) => {
    const input = column.querySelector<HTMLInputElement>('[data-state-tree-form] input[type="text"]')!;
    input.value = value;
    input.dispatchEvent(new Event('input', { bubbles: true }));
    input.dispatchEvent(new Event('change', { bubbles: true }));
    flush();
  };

  it('its params a draft: Update runs one state.update with the changed params, one step; undo puts the form back', async () => {
    const { ref, column } = await holderPicked();
    const update = button(column(), 'Update')!;
    expect(update.getAttribute('aria-disabled')).toBe('true');
    setField(column(), '3');
    expect(column().textContent).toContain('1 changed');
    await click(button(column(), 'Update')!);
    expect(ran.filter((r) => r.id === 'state.update').map((r) => r.args)).toEqual([{ ref, params: { n: 3 } }]);
    expect(plugin.models.history.steps.value.length).toBe(1);
    expect(plugin.models.stateTree.get(ref)!.label).toBe('Holder 3');
    await m!.viewer.run('history.undo');
    await settle();
    await until(
      () => column().querySelector<HTMLInputElement>('[data-state-tree-form] input[type="text"]')!.value === '1',
    );
  });

  it('a failed Update is refused: the cell keeps its values, the form the edit, the reason in the status line', async () => {
    const { column } = await holderPicked();
    const child = await m!.viewer.run('state.apply', {
      parent: page()!
        .querySelector('[aria-selected="true"] [data-state-tree-ref]')!
        .getAttribute('data-state-tree-ref')!,
      transformer: Fragile.id,
    });
    const f = (child as { value?: { ref: string } }).value!.ref;
    await openPage({ node: f });
    await until(() => !!column().querySelector('[data-state-tree-form] input[type="text"]'));
    fragile.max = 2;
    setField(column(), '5');
    await click(button(column(), 'Update')!);
    expect(plugin.models.stateTree.get(f)!.failed).toBe(false);
    expect(column().querySelector<HTMLInputElement>('[data-state-tree-form] input[type="text"]')!.value).toBe('5');
    expect(m!.viewer.status.current.value?.text ?? '').toMatch(/failed with those values/);
  });

  it('a v5 action from "…" opens its form in the column; Apply runs state.run-action', async () => {
    await open();
    const structure = nodeOf('structure');
    await openPage({ node: structure.ref });
    const more = button(rowOf(page()!, structure.ref)!, `More for ${structure.label}`)!;
    await click(more);
    await until(() => !!document.querySelector('[role="menu"]'));
    const item = [...document.querySelectorAll<HTMLElement>('[role="menuitem"]')].find(
      (i) => i.textContent?.trim() === 'Custom Structure Properties…',
    )!;
    await click(item);
    const column = page()!.querySelector<HTMLElement>('[data-state-tree-cell]')!;
    await until(() => !!button(column, 'Apply'));
    expect(column.textContent).toContain(`under ${structure.label}`);
    await click(button(column, 'Apply')!);
    await until(() => ran.some((r) => r.id === 'state.run-action'));
    expect(ran.find((r) => r.id === 'state.run-action')!.args).toMatchObject({
      ref: structure.ref,
      action: expect.any(String),
    });
  });
});

describe('over a fake tree', () => {
  it('Cancel, in the header and the footer, says why it cannot run while what is added is applied', async () => {
    const { host, model, el } = body(12);
    let done!: (r: { ok: true; result: object }) => void;
    host.run = () => new Promise((r) => (done = r as never));
    model.startAdding('c0', 'transformer', { id: 't', name: 'A transformer' } as never);
    await until(() => !!model.adding.value!.form.value);
    flush();
    const cancels = () =>
      [...el.querySelectorAll<HTMLButtonElement>('button')].filter(
        (b) => b.getAttribute('aria-label') === 'Cancel' || b.textContent?.trim() === 'Cancel',
      );
    expect(cancels().map((b) => b.getAttribute('aria-disabled'))).toEqual([null, null]);
    button(el.querySelector('[data-state-tree-cell]')!, 'Add')!.click();
    flush();
    expect(cancels().map((b) => b.getAttribute('aria-disabled'))).toEqual(['true', 'true']);
    for (const b of cancels()) b.click();
    flush();
    expect(model.adding.value).toBeDefined();
    done({ ok: true, result: {} });
    await microtasks();
    flush();
    expect(model.adding.value).toBeUndefined();
  });

  function body(n: number) {
    const host = fakeHost(n);
    const model = new StateTreePageModel(host);
    const el = document.createElement('div');
    el.style.height = '600px';
    document.body.append(el);
    disposers.push(
      render(
        () => (
          <>
            <StateTreeTools model={model} />
            <StateTreeBody model={model} />
          </>
        ),
        el,
      ),
      () => model.dispose(),
      () => el.remove(),
    );
    flush();
    return { host, model, el };
  }

  it('a failed cell: marked on its row, counted in the toolbar, its error and Retry (state.update { force }) in its column', async () => {
    const { host, model, el } = body(12);
    expect(button(el, '1 failed')).toBeDefined();
    expect(rowOf(el, 'c11')!.querySelector('[data-state-tree-failed]')).not.toBeNull();
    model.pick('c11');
    flush();
    await microtasks();
    const column = el.querySelector<HTMLElement>('[data-state-tree-cell]')!;
    expect(column.querySelector('[data-state-tree-error]')).not.toBeNull();
    button(column, 'Retry')!.click();
    await microtasks();
    expect(host.runs).toEqual([{ id: 'state.update', args: { ref: 'c11', params: {}, force: true } }]);
  });

  it('the tree’s keys as a single pick: Escape and Mod+A go on untouched, the pick kept', () => {
    const { model, el } = body(12);
    model.pick('c3');
    flush();
    expect(el.querySelector('[role="tree"]')!.hasAttribute('aria-multiselectable')).toBe(false);
    const seen: KeyboardEvent[] = [];
    el.addEventListener('keydown', (e) => seen.push(e));
    const keys = [
      new KeyboardEvent('keydown', { key: 'a', ctrlKey: true, bubbles: true, cancelable: true }),
      new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }),
    ];
    for (const e of keys) rowOf(el, 'c3')!.dispatchEvent(e);
    flush();
    expect(keys.map((e) => e.defaultPrevented)).toEqual([false, false]);
    expect(seen).toEqual(keys);
    expect(model.picked.value).toBe('c3');
    expect(rowOf(el, 'c3')!.getAttribute('aria-selected')).toBe('true');
  });

  it('empty: the tree points to Home', async () => {
    const { el } = body(0);
    expect(el.textContent).toContain('Nothing is loaded yet. Open an entry from Home.');
    expect(button(el, 'Home')).toBeDefined();
  });

  it('10,000 cells: the rows are virtual (a screenful in the DOM)', () => {
    const { model, el } = body(10_000);
    expect(model.rows.value.length).toBe(10_000);
    const made = rowsIn(el).length;
    expect(made).toBeGreaterThan(0);
    expect(made).toBeLessThan(200);
  });
});
