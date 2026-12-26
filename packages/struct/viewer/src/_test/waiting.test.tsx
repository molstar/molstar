/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { flush, render } from '@molstar/ui/dom';
import { derive, State } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { loadAnimationPanel } from '../views/animation/animation-tab.js';
import { loadExportPanel } from '../views/export/export-view.js';
import { loadSnapshotsPanel } from '../views/snapshots/snapshots-tab.js';
import { NodeForm } from '../views/scene/scene-node-form.js';
import { DensityRows } from '../views/volume/density-rows.js';
import { DensityBody } from '../views/volume/volume-view.js';
import { until } from '@molstar/test-harness/wait';
import { defaultPlugin, load1cbs, microtasks, mountViewer } from './fixture.js';

// Work a press started shows on what was pressed and takes no second press (ui action §5): the panels whose work is
// slow (a file made, a layer over many atoms, a session), each with its command held until the test lets it go.

let plugin: StructPlugin;
let m: Awaited<ReturnType<typeof mountViewer>>;
/** The runs of the held command, and what ends them. */
let held: { id: string; count: number; free(): void } | undefined;
beforeAll(async () => {
  await Promise.all([loadAnimationPanel(), loadExportPanel(), loadSnapshotsPanel()]);
  plugin = await defaultPlugin();
  await load1cbs(plugin);
  const commands = plugin.commands as unknown as { run(id: string, ...rest: unknown[]): Promise<unknown> };
  const run = commands.run.bind(commands);
  commands.run = (id, ...rest) => {
    if (id !== held?.id) return run(id, ...rest);
    held.count++;
    const { free } = held;
    return new Promise((resolve) => {
      held!.free = () => {
        free();
        resolve({ ok: false, code: 'cancelled', message: 'held' });
      };
    });
  };
  m = await mountViewer(plugin);
});
afterAll(async () => {
  await m?.close();
  await plugin?.dispose();
});

const button = (root: ParentNode, name: string) =>
  [...root.querySelectorAll<HTMLButtonElement>('button')].find(
    (b) => b.textContent?.trim() === name || b.getAttribute('aria-label') === name,
  )!;

async function open(tab: string) {
  await m.viewer.run('view.open', { view: tab });
  await microtasks();
  await microtasks();
  return m.el.querySelector<HTMLElement>(`[data-msui-view="${tab}"]`)!;
}

/** Presses `find()` twice with `command` held: one run, the button at work until it ends, then ready again. */
async function pressedOnce(command: string, find: () => HTMLButtonElement) {
  held = { id: command, count: 0, free: () => {} };
  find().click();
  flush();
  expect(find().getAttribute('aria-busy'), command).toBe('true');
  expect(find().getAttribute('aria-disabled'), command).toBe('true');
  await microtasks();
  find().click();
  await microtasks();
  expect(held.count, command).toBe(1);
  const { free } = held;
  held = undefined;
  free();
  await microtasks();
  await microtasks();
  expect(find().getAttribute('aria-busy'), command).not.toBe('true');
}

describe('a slow press', () => {
  it('Export: each section’s file, at work until it is made, made once', async () => {
    const panel = await open('core.tab.export');
    for (const [id, command, name] of [
      ['session', 'session.save', 'Save session'],
      ['models', 'export.models', 'Export'],
    ] as const) {
      const section = panel.querySelector<HTMLElement>(`[data-section="${id}"]`)!;
      if (!button(section, name)) section.querySelector<HTMLButtonElement>('[role="heading"] button')!.click();
      await microtasks();
      // no picture of the view: the save itself is what is held
      await pressedOnce(command, () => button(section, name));
    }
  });

  it('Selection: a section’s Apply; the other sections’ stay free', async () => {
    await plugin.commands.run('selection.set', { target: { select: { address: 'A' } } } as never);
    const panel = await open('core.tab.selection');
    const section = panel.querySelector<HTMLElement>('[data-section="color"]')!;
    if (!button(section, 'Apply')) section.querySelector<HTMLButtonElement>('[role="heading"] button')!.click();
    await microtasks();
    await pressedOnce('representation.color', () => button(section, 'Apply'));
  });

  it('Animation, in Scene’s lower half: Play shows its work, Stop stays free', async () => {
    const panel = await open('core.tab.scene');
    await plugin.commands.run('view.open', { view: 'animation' });
    await microtasks();
    flush();
    const of = () => panel.querySelector('[data-scene-animation]')!;
    held = { id: 'settings.set', count: 0, free: () => {} };
    button(of(), 'Play').click();
    flush();
    expect(button(of(), 'Play').getAttribute('aria-busy')).toBe('true');
    expect(button(of(), 'Stop').getAttribute('aria-disabled')).not.toBe('true');
    await microtasks();
    held.free();
    held = undefined;
    await microtasks();
    await plugin.commands.run('camera.spin', { on: false });
    m.viewer.animation.hide();
  });

  it('Snapshots: Add, a row’s Retake, the session’s save on its menu’s button', async () => {
    const panel = await open('core.tab.snapshots');
    await pressedOnce('snapshot.add', () => button(panel, 'Add'));
    button(panel, 'Add').click();
    await plugin.settle();
    await microtasks();
    await microtasks();
    await pressedOnce('snapshot.retake', () => button(panel, 'Retake Snapshot 1'));
  });

  it('Snapshots: a session’s save, chosen in the menu, on the menu’s button; no menu while it runs', async () => {
    const panel = await open('core.tab.snapshots');
    const more = () => button(panel, 'Save or open a session');
    const items = () => [...document.querySelectorAll<HTMLElement>('[role="menuitem"]')];
    more().click();
    flush();
    held = { id: 'session.save', count: 0, free: () => {} };
    items()
      .find((i) => i.textContent?.trim() === 'Save session')!
      .click();
    flush();
    expect(more().getAttribute('aria-busy')).toBe('true');
    await microtasks();
    more().click();
    flush();
    expect(items()).toEqual([]);
    expect(held.count).toBe(1);
    const { free } = held;
    held = undefined;
    free();
    await microtasks();
    await microtasks();
    expect(more().getAttribute('aria-busy')).not.toBe('true');
  });

  it('Home: a well’s Load', async () => {
    const panel = await open('core.tab.home');
    const well = panel.querySelector<HTMLElement>('[data-well="data.load-entry"]')!;
    const input = () => well.querySelector<HTMLInputElement>('input:not([type="file"])')!;
    if (!input()) well.querySelector<HTMLButtonElement>('[role="heading"] button')!.click();
    await microtasks();
    input().value = '1tqn';
    input().dispatchEvent(new Event('change', { bubbles: true }));
    await microtasks();
    await pressedOnce('data.load-entry', () => button(well, 'Load'));
  });

  it('Scene: a row’s eye shows what was asked at once, the row at work until it is; refused, it goes back', async () => {
    const panel = await open('core.tab.scene');
    const eye = () => button(panel, 'Visibility of Polymer');
    const row = () => eye().closest<HTMLElement>('[role="treeitem"]')!;
    const was = eye().getAttribute('aria-pressed');
    held = { id: 'scene.set-visibility', count: 0, free: () => {} };
    eye().click();
    flush();
    expect(eye().getAttribute('aria-pressed')).not.toBe(was);
    await microtasks();
    // the row's and what is drawn under it, each sent once
    const { count } = held;
    expect(count).toBeGreaterThan(0);
    expect(row().getAttribute('aria-busy') ?? eye().getAttribute('aria-busy')).toBe('true');
    held.free();
    held = undefined;
    await plugin.commands.transactions.idle();
    await microtasks();
    expect(eye().getAttribute('aria-pressed')).toBe(was);
  });

  it('a Cancel ends the work it stands beside, and goes with it', async () => {
    let stopped = false;
    const work = plugin
      .runTask(
        'Slow work',
        ({ signal }) =>
          new Promise<void>((_, reject) =>
            signal.addEventListener('abort', () => {
              stopped = true;
              reject(signal.reason);
            }),
          ),
      )
      .catch((e: unknown) => e);
    const cancel = () => button(m.el, 'Cancel Slow work');
    // the pill comes after its wait
    await until(() => !!cancel());
    cancel().click();
    await work;
    expect(stopped).toBe(true);
    await until(() => !cancel());
  });

  it('Snapshots: a setting refused goes back; set, it shows at once', async () => {
    const panel = await open('core.tab.snapshots');
    const expanded = () => panel.querySelector<HTMLElement>('[aria-label="Expanded: the pictures"]')!;
    held = { id: 'settings.set', count: 0, free: () => {} };
    expanded().click();
    flush();
    expect(expanded().getAttribute('aria-checked') ?? expanded().getAttribute('aria-pressed')).toBe('true');
    await microtasks();
    await microtasks();
    held.free();
    held = undefined;
    await plugin.commands.transactions.idle();
    await microtasks();
    expect(expanded().getAttribute('aria-checked') ?? expanded().getAttribute('aria-pressed')).toBe('false');
  });
});

/** A command's answers while they are set, else its own run. */
let answers: { id: string; of: () => unknown } | undefined;
const runs = (id: string, args: object = {}) =>
  answers?.id === id
    ? Promise.resolve(answers.of())
    : (plugin.commands.run as (i: string, a: object) => unknown)(id, args);

/** Drawn alone in the page; `end` takes it away. */
function drawn(view: () => unknown) {
  const el = document.createElement('div');
  document.body.append(el);
  const off = render(view as never, el);
  flush();
  return {
    el,
    end() {
      off();
      el.remove();
    },
  };
}

describe('a read that does not answer', () => {
  const asked = () =>
    ({
      ...plugin,
      models: plugin.models,
      commands: { ...plugin.commands, run: runs, transactions: plugin.commands.transactions },
    }) as unknown as StructPlugin;

  it('the density: why, with a Retry at work while it reads; then what there is', async () => {
    const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
    // nothing read before
    const density = { state: new State(new Map()) };
    const host = { ...asked(), models: { behaviors: plugin.models.behaviors, density } } as unknown as StructPlugin;
    answers = { id: 'volume.get-streaming', of: () => ({ ok: false, code: 'failed', message: 'the server is away' }) };
    const rows = new DensityRows({ plugin: host, run: runs as never }, new State<'sigma' | 'absolute'>('sigma'));
    // as Scene draws it: why and Retry in the header, the rest in the body
    const why = rows.why(structure);
    const d = drawn(() => (
      <div>
        {derive(why, (w) => w ?? '')}
        <Button action={rows.rereading(structure)} labelled />
        <DensityBody structure={structure} rows={rows} />
      </div>
    ));
    try {
      expect(d.el.textContent).toContain('Loading…');
      await microtasks();
      expect(d.el.textContent).toContain('The density could not be read: the server is away');
      expect(rows.failed(structure)).toBe(false);
      let reads = 0;
      let answer = (_: unknown) => {};
      answers.of = () => {
        reads++;
        return new Promise((r) => (answer = r));
      };
      const retry = () => button(d.el, 'Retry');
      retry().click();
      flush();
      expect(retry().getAttribute('aria-busy')).toBe('true');
      await microtasks();
      retry().click();
      await microtasks();
      expect(reads).toBe(1);
      const off = { structure, offered: true, on: false, state: 'off', details: [], channels: [] };
      density.state.set(new Map([[structure, off]]));
      answer({ ok: true, value: off });
      await microtasks();
      expect(d.el.textContent).toContain('Streaming is off.');
      expect(why.value).toBeUndefined();
    } finally {
      answers = undefined;
      d.end();
      rows.dispose();
    }
  });

  it('a node’s settings: why, with a Retry at work while it reads; a node with none says so', async () => {
    const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
    await plugin.commands.run('structure.show-unit-cell', { structure, visible: true } as never);
    await plugin.settle();
    const cell = plugin.models.scene.roots.value.find((n) => n.kind === 'shape')!.id;
    const ctx = { plugin: asked(), viewer: m.viewer } as never;
    answers = { id: 'scene.read-node', of: () => ({ ok: false, code: 'failed', message: 'it was busy' }) };
    const d = drawn(() => <NodeForm ctx={ctx} id={cell} />);
    try {
      await microtasks();
      expect(d.el.textContent).toContain('it was busy');
      let reads = 0;
      let go = () => {};
      answers.of = () => {
        reads++;
        return new Promise((r) => (go = () => r((plugin.commands.run as any)('scene.read-node', { node: cell }))));
      };
      const retry = () => button(d.el, 'Retry');
      retry().click();
      flush();
      expect(retry().getAttribute('aria-busy')).toBe('true');
      await microtasks();
      retry().click();
      await microtasks();
      expect(reads).toBe(1);
      go();
      await until(() => !!d.el.textContent?.includes('Opacity'));
    } finally {
      answers = undefined;
      d.end();
    }
    // a structure is edited by commands of its own: no form of its params
    const none = drawn(() => <NodeForm ctx={ctx} id={structure} />);
    try {
      await microtasks();
      expect(none.el.textContent).toBe('It has no settings.');
    } finally {
      none.end();
    }
  });
});
