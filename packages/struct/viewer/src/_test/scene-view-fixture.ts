/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's view tests' setup (scene-view.test.tsx, scene-view-actions.test.tsx): a real plugin, the viewer mounted at
// Scene, the views' runs recorded, and the helpers that find rows, the inspector and popovers. `sceneView()` registers
// its hooks in the file that calls it (each file its own plugin), so call it at a file's top level.

import type { StructPlugin } from '@molstar/struct-plugin';
import { flush } from '@molstar/ui/dom';
import { afterAll, afterEach, beforeAll, expect } from 'vitest';
import { defaultPlugin, load1cbs, microtasks, mountViewer } from './fixture.js';

type Mounted = Awaited<ReturnType<typeof mountViewer>>;

export function sceneView() {
  let plugin!: StructPlugin;
  let m: Mounted | undefined;
  let ran: { id: string; args: unknown }[] = [];
  let stop: (() => void) | undefined;
  /** Hosts a test mounted beside the viewer: removed after it, whatever it did. */
  const hosts: HTMLElement[] = [];
  beforeAll(async () => {
    plugin = await defaultPlugin();
  });
  afterAll(async () => {
    await plugin?.dispose();
  });
  afterEach(async () => {
    stop?.();
    await m?.close();
    m = undefined;
    for (const h of hosts.splice(0)) h.remove();
    // popovers are portaled to `body`: none outlives its test's viewer (the file shares its document: `isolate: false`)
    expect(document.body.querySelectorAll('[role="dialog"]')).toHaveLength(0);
    ran = [];
    await plugin.commands.run('session.clear', { confirm: true });
    await plugin.settle();
  });

  // the viewer's settle: the plugin's, and the kept layout's pending write written now (viewer › Layout), never later
  // from its timer inside another test
  const settle = async () => {
    await (m ? m.viewer.settle() : plugin.settle());
    await microtasks(8);
  };
  const scene = () => m!.el.querySelector('[data-msui-view="core.tab.scene"]') as HTMLElement;
  const rows = () => [...scene().querySelectorAll<HTMLElement>('[role="treeitem"]')];
  const rowText = (r: HTMLElement) => r.textContent ?? '';
  const click = async (el: HTMLElement) => {
    el.click();
    flush();
    await settle();
  };
  /** The row of a node (by the key the view marks it with). */
  const rowOfNode = (id: string) =>
    scene().querySelector(`[data-scene-key="${id}"]`)?.closest<HTMLElement>('[role="treeitem"]') as HTMLElement;

  return {
    get plugin() {
      return plugin;
    },
    get m() {
      return m;
    },
    get ran() {
      return ran;
    },
    hostEl() {
      const h = document.createElement('div');
      document.body.append(h);
      hosts.push(h);
      return h;
    },
    async open(loaded = true) {
      if (loaded) await load1cbs(plugin);
      m = await mountViewer(plugin);
      // the views' runs; not the kept layout's write (`settings.set` a debounce after a layout change, landing inside a
      // later test when the machine is slow)
      const sub = plugin.events.command.subscribe((e) => {
        if (!(e.id === 'settings.set' && (e.args as { area?: string }).area === 'layout'))
          ran.push({ id: e.id, args: e.args });
      });
      stop = () => sub.unsubscribe();
      await m.viewer.run('view.open', { view: 'scene' });
      await settle();
      return m;
    },
    /** The newest popover (portaled to `body`), optionally by its label: this test's, as none outlives its own. */
    popover(label?: string) {
      const all = document.querySelectorAll<HTMLElement>(
        label ? `[role="dialog"][aria-label="${label}"]` : '[role="dialog"]',
      );
      return all.length ? all[all.length - 1] : null;
    },
    /** The newest element matching `selector` in the document (a field in a portaled popover). */
    newest<E extends Element = HTMLElement>(selector: string) {
      const all = document.querySelectorAll<E>(selector);
      return all.length ? all[all.length - 1] : null;
    },
    settle,
    scene,
    rows,
    rowText,
    row: (text: string | RegExp) =>
      rows().find((r) => (typeof text === 'string' ? rowText(r).startsWith(text) : text.test(rowText(r))))!,
    inspector: () => scene().querySelector('[data-scene-inspector]') as HTMLElement,
    button: (root: HTMLElement, title: string) =>
      [...root.querySelectorAll<HTMLButtonElement>('button')].find(
        (b) => b.title === title || b.getAttribute('aria-label') === title || b.textContent?.trim() === title,
      )!,
    click,
    rowOfNode,
    /** A node picked as the person picks it: a click on its row. */
    pick: async (id: string) => {
      await click(rowOfNode(id));
      await settle();
    },
    nodeOf: (kind: string) =>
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
      ].find((n) => n.kind === kind)!,
  };
}
