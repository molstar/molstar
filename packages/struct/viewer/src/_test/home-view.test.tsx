// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { standInCanvasHost } from '@molstar/struct-plugin/testing-canvas';
import { remapUpdate } from '@molstar/struct-plugin/features/keys/remap';
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { Task } from '@molstar/core/task';
import { Asset, DefaultAssetManager } from '@molstar/core/util/assets';
import type { DataType } from '@molstar/core/util/data-source';
import { flush } from '@molstar/ui/dom';
import { findView } from '@molstar/ui/shell/layout';
import { createStructPlugin, type StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { manualClock } from '@molstar/struct-plugin/testing';
import { until } from '@molstar/test-harness/wait';
import { DefaultStructViewerSpec } from '../index.js';
import { domView } from '@molstar/ui/dom';
import { styleText } from '@molstar/ui/styles/registry';
import { ligandsCif, microtasks, mountViewer, labelsOf, nowOf } from './fixture.js';

const cif = readFileSync(resolve(import.meta.dirname, '../../../../../data/examples/1cbs_updated.cif'));

let plugin: StructPlugin;

/**
 * An asset manager that serves 1CBS from the examples as data: the plugin's fixture manager reads files through Node's
 * `URL`, which jsdom replaces. Any other address fails at once, never fetched.
 */
class Examples extends DefaultAssetManager {
  override resolve<T extends DataType>(asset: Asset, type: T): Task<Asset.Wrapper<T>> {
    const known = Asset.isUrl(asset) && /(1cbs|1grm)_updated\.cif$/.test(asset.url);
    return Task.create(`Read ${Asset.isUrl(asset) ? asset.url : asset.name}`, async () => {
      if (!known) throw new Error('Not a fixture (tests never reach the network)');
      const data = type === 'string' ? cif.toString('utf8') : new Uint8Array(cif);
      return { data, dispose: () => {} } as Asset.Wrapper<T>;
    });
  }
}

beforeAll(async () => {
  plugin = await createStructPlugin(
    {
      features: DefaultStructPluginSpec().features,
      config: {
        data: {
          // PDBe's servers as configured, its default variant read from the fixtures
          entries: {
            pdb: {
              servers: {
                pdbe: {
                  choice: {
                    default: 'updated',
                    files: { updated: { url: 'fixture:{id_lower}_updated.cif', binary: false } },
                  },
                },
              },
            },
          },
        },
        security: { host: 'test' },
      },
    },
    { assets: () => ({ manager: new Examples() }), clock: manualClock() },
  );
});
afterAll(async () => {
  await plugin?.dispose();
});
let close: (() => Promise<void>) | undefined;
afterEach(async () => {
  await close?.();
  close = undefined;
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});

// Home's view (viewer › Home) over a real plugin and the real shell: a test per row, F-HOME-1…3, F-LOAD-1, F-LOAD-4,
// F-LOAD-9, EC-50, EC-51, EC-52. Failures go to the stage's status line; a check on what is typed stays at the field.

type Mounted = Awaited<ReturnType<typeof mountViewer>>;
let m: Mounted;
async function open(spec = DefaultStructViewerSpec()) {
  m = await mountViewer(plugin, spec);
  close = m.close;
  await microtasks();
  return m;
}
const home = () => m.el.querySelector('[data-msui-view="core.tab.home"]') as HTMLElement;
const well = (command: string) => home().querySelector(`[data-well="${command}"]`) as HTMLElement;
const button = (root: Element, text: string) =>
  [...root.querySelectorAll('button')].find((b) => b.textContent?.trim() === text) as HTMLButtonElement;
/** The footer's button: its words, then its key. */
const every = () =>
  [...home().querySelectorAll('button')].find((b) =>
    b.textContent?.trim().startsWith('Search every command'),
  ) as HTMLButtonElement;
const status = () => m.viewer.status.current.value;
async function type(input: HTMLInputElement, text: string) {
  input.value = text;
  input.dispatchEvent(new Event('change', { bubbles: true }));
  await microtasks();
}
const idsField = () => well('data.load-entry').querySelector('input') as HTMLInputElement;
async function download(ids: string) {
  await type(idsField(), ids);
  button(well('data.load-entry'), 'Load').click();
  await plugin.settle();
  await microtasks();
}
const structures = () => plugin.models.scene.roots.value.filter((n) => n.kind === 'structure').length;
const steps = () => plugin.models.history.steps.value.length;

/** A drag event as a browser makes one: the types, the files. */
function dragEvent(type: string, files: File[]) {
  const e = new Event(type, { bubbles: true, cancelable: true }) as DragEvent;
  Object.defineProperty(e, 'dataTransfer', { value: { types: ['Files'], files, dropEffect: 'none' } });
  return e;
}
const file = (name: string, content: BlobPart = cif) => new File([content], name);

describe('the session line (F-HOME-1)', () => {
  it('always there, so the form under it never moves; loaded, with Clear beside it (L3), which asks nothing and Undo brings it back', async () => {
    await open();
    const empty = home().querySelector('[data-home-session]')!;
    expect(empty.textContent).toContain('Nothing loaded');
    // the first step said
    expect(empty.textContent).toContain('Load an entry, or drop a file here');
    expect(button(home(), 'Clear')).toBeUndefined();
    await download('1cbs');
    await plugin.commands.run('view.open', { view: 'home' });
    await microtasks();
    const line = home().querySelector('[data-home-session]')!;
    expect(line.textContent).not.toContain('Nothing loaded');
    expect(line.textContent).toMatch(/1CBS · [\d,]+ atoms/);
    // L3: Clear shows whenever it exists (a row state, never hover-only)
    expect(button(home(), 'Clear').hasAttribute('data-row-state')).toBe(true);
    button(line, 'Clear').click();
    await plugin.settle();
    await microtasks();
    expect(structures()).toBe(0);
    expect(home().querySelector('[data-home-session]')!.textContent).toContain('Nothing loaded');
    // no confirm dialog: the status line says it, with Undo
    expect(m.el.querySelector('[role="dialog"], [role="alertdialog"]')).toBeNull();
    expect(labelsOf(plugin, status()?.actions)).toEqual(['Undo']);
    nowOf(plugin, status()!.actions![0]).run!();
    await plugin.settle();
    await microtasks();
    expect(structures()).toBe(1);
    expect(home().querySelector('[data-home-session]')!.textContent).toMatch(/1CBS · /);
  });
});

describe('the wells (F-LOAD-9, F-HOME-2)', () => {
  it("one per load action of the registry, titled, its description the header's tooltip and a line inside when open; the first open; the entry field focused", async () => {
    await open({ ...DefaultStructViewerSpec(), autofocus: true });
    // the entry field has the focus on an empty viewer: opening an entry is two steps
    await microtasks();
    expect(document.activeElement).toBe(idsField());
    const wells = [...home().querySelectorAll('[data-well]')];
    expect(wells.map((w) => w.getAttribute('data-well'))).toEqual(
      plugin.models.loadActions.value.map((a) => a.command),
    );
    for (const [i, w] of wells.entries()) {
      const head = w.querySelector('[role="heading"] button')!;
      const action = plugin.models.loadActions.value[i];
      expect(head.textContent).toContain(action.title);
      // the header has no room for it: the title's tooltip says it (Home's descriptions, cut before)
      expect(head.textContent).not.toContain(action.description);
      expect(head.querySelector('[data-tip]')?.getAttribute('data-tip')).toContain(action.description);
      expect(head.getAttribute('aria-expanded')).toBe(i === 0 ? 'true' : 'false');
      // opened, a short muted line over the form
      if (i === 0) expect(w.querySelector('[data-home-description]')?.textContent).toBe(action.description);
    }
    // Home is open at start on an empty viewer (F-HOME-2)
    expect(findView(m.viewer.shell.layout.value, 'core.tab.home')?.group.active).toBe('core.tab.home');
  });

  it('Load structure keeps its other params as the form’s own groups, its action in the well’s footer', async () => {
    await open();
    const w = well('data.load-entry');
    const groups = [...w.querySelectorAll('button[aria-expanded]')].map((b) => b.textContent?.trim());
    expect(groups).toEqual(expect.arrayContaining(['Provider', 'Options']));
    expect(w.querySelector('input')).not.toBeNull();
    expect(button(w, 'Load')).toBeDefined();
    // Open files: a picker (the form’s file field) and a drop target, no footer button
    well('data.load-files').querySelector<HTMLButtonElement>('[role="heading"] button')!.click();
    await microtasks();
    expect(well('data.load-files').querySelector('input[type="file"]')).not.toBeNull();
  });

  it('an extension’s import section is a well-like section of Home’s (the `home-import` slot)', async () => {
    await open();
    m.viewer.shell.registerSections([
      { id: 'ext.import.zenodo', slot: 'home-import', title: 'Zenodo', render: domView(() => <p>Records</p>) },
    ]);
    await microtasks();
    expect(home().querySelector('[data-section="ext.import.zenodo"]')?.textContent).toContain('Zenodo');
  });

  it('a built-in well and an extension’s section are one row: the same header, the chevron at its end (ui styles §5)', async () => {
    await open();
    m.viewer.shell.registerSections([
      { id: 'ext.import.zenodo', slot: 'home-import', title: 'Zenodo Import', render: domView(() => <p>Records</p>) },
    ]);
    await microtasks();
    const builtIn = well('data.load-entry');
    const extension = home().querySelector('[data-section="ext.import.zenodo"]') as HTMLElement;
    // the same section element, header and parts: one row, whoever renders it
    const shape = (el: HTMLElement) => {
      const header = el.querySelector('[role="heading"] button') as HTMLElement;
      return {
        section: [el.className, el.getAttribute('data-variant'), el.hasAttribute('data-title-fixed')],
        header: header.className,
        parts: [...header.children].map((c) => c.getAttribute('class')),
      };
    };
    expect(shape(extension)).toEqual(shape(builtIn));
    expect(shape(builtIn).parts.at(-1)).toMatch(/chevron/);
    // the chevron at the header's end whatever its title does: a fixed title (flex: none) leaves the room after it
    const css = styleText();
    const at = css.indexOf('.msui-expandable-chevron {');
    expect(css.slice(at, css.indexOf('}', at))).toContain('margin-inline-start: auto');
  });

  it('the footer opens the command menu (its rail item), and is not there without one', async () => {
    const spec = DefaultStructViewerSpec();
    await open({ ...spec, overrides: { 'core.rail.commands': null } });
    expect(every()).toBeUndefined();
    await m.close();
    await open();
    expect(every().getAttribute('aria-keyshortcuts')).toMatch(/^(Meta|Control)\+K$/);
    every().click();
    await microtasks();
    expect(m.viewer.menu.opened.value).toBeTruthy();
    expect(every().querySelector('[data-key-hint]')!.getAttribute('data-key-hint')).toMatch(/⌘K|Ctrl/);
    m.viewer.menu.close();
  });

  it('the footer’s key is the keymap’s: changed there it shows changed, taken away it shows none', async () => {
    await open();
    const remap = async (to: readonly string[] | null | undefined) => {
      await plugin.commands.run('behavior.update', remapUpdate({ 'view.open-commands': to }));
      await microtasks();
      const at = every();
      return [
        at.getAttribute('aria-keyshortcuts'),
        at.querySelector('[data-key-hint]')?.getAttribute('data-key-hint') ?? '',
      ];
    };
    try {
      expect(await remap(['mod+j'])).toEqual([
        expect.stringMatching(/^(Meta|Control)\+J$/),
        expect.stringMatching(/J$/),
      ]);
      expect(await remap(null)).toEqual([null, '']);
    } finally {
      await remap(undefined);
    }
  });

  it('narrow: the shell is a sheet and Home keeps its wells, the first open', async () => {
    const spec = DefaultStructViewerSpec();
    await open({ ...spec, layout: { ...spec.layout, mode: 'compact' } });
    expect(m.viewer.root.querySelector('[data-msui-shell]')?.getAttribute('data-mode') ?? 'compact').toContain(
      'compact',
    );
    const wells = [...m.viewer.root.querySelectorAll('[data-well]')];
    expect(wells.length).toBe(plugin.models.loadActions.value.length);
    expect(wells[0].querySelector('[role="heading"] button')?.getAttribute('aria-expanded')).toBe('true');
  });
});

describe('the wells' + ' look', () => {
  it('L1, L2: every well shows its action’s title, cut as every name is where the header is narrower; the glass wordmark; the Open files tooltip lists the readable formats', async () => {
    await open();
    const sections = [...home().querySelectorAll('[data-well]')];
    for (const [i, w] of sections.entries()) {
      const title = w.querySelector('[role="heading"] button [data-words]')!;
      expect(title.textContent).toBe(plugin.models.loadActions.value[i].title);
      expect(w.hasAttribute('data-title-fixed')).toBe(true);
    }
    // the heading is the glass wordmark
    expect(home().querySelector('header [data-glass], header canvas, header svg, header [role="img"]')).not.toBeNull();
    // the Open files tooltip lists the readable formats
    const tip = well('data.load-files').querySelector('[data-tip]')!;
    expect(tip.getAttribute('data-tip')).toMatch(/Readable: .*Structures: .*\.cif/);
  });
});

describe('a load from Home (F-LOAD-1, F-HOME-3, EC-50, EC-51)', () => {
  it('loads the entry, says so with Undo, and opens Scene while Home was open', async () => {
    await open();
    await download('1cbs');
    expect(structures()).toBe(1);
    expect(status()).toMatchObject({ kind: 'success' });
    expect(labelsOf(plugin, status()?.actions)).toEqual(['Undo']);
    expect(findView(m.viewer.shell.layout.value, 'core.tab.scene')?.group.active).toBe('core.tab.scene');
  });

  it('does not take the person away from where they went: a load while Home is not showing leaves the view', async () => {
    await open();
    await type(idsField(), '1cbs');
    await plugin.commands.run('view.open', { view: 'selection' });
    await microtasks();
    await plugin.api.data.loadEntry({ ids: '1cbs' }, { origin: 'person' });
    await plugin.settle();
    await microtasks();
    expect(findView(m.viewer.shell.layout.value, 'core.tab.selection')?.group.active).toBe('core.tab.selection');
  });

  it('an entry loaded already says so in the status line with Load a copy, which loads it again (EC-50)', async () => {
    await open();
    await download('1cbs');
    await plugin.commands.run('view.open', { view: 'home' });
    await microtasks();
    const before = steps();
    button(well('data.load-entry'), 'Load').click();
    await plugin.settle();
    await microtasks();
    expect(steps()).toBe(before);
    expect(status()?.text).toMatch(/loaded already/);
    expect(labelsOf(plugin, status()?.actions)).toEqual(['Load a copy']);
    nowOf(plugin, status()!.actions![0]).run!();
    await plugin.settle();
    await microtasks();
    expect(structures()).toBe(2);
  });

  it('a load left out of view says so, with Frame beside Undo', async () => {
    await open();
    const { host, canvas3d } = standInCanvasHost();
    await plugin.attachCanvas(host);
    await plugin.behaviors.setEnabled('camera.behavior.frame-on-load', false);
    await download('1cbs');
    await plugin.commands.run('camera.set', { camera: { position: [300, 0, 100], target: [300, 0, 0] } });
    Object.assign(canvas3d, { isCameraPlaced: true });
    await plugin.commands.run('view.open', { view: 'home' });
    await microtasks();
    await download('1grm');
    expect(status()?.text).toMatch(/out of view$/);
    expect(labelsOf(plugin, status()?.actions)).toEqual(['Undo', 'Frame']);
    // (the file's plugin is one)
    await plugin.behaviors.setEnabled('camera.behavior.frame-on-load', true);
    await plugin.detachCanvas();
  });

  it('with other ids committed, Load a copy is still offered for the skipped ones, beside Undo (EC-50)', async () => {
    await open();
    await download('1cbs');
    await plugin.commands.run('view.open', { view: 'home' });
    await microtasks();
    await download('1cbs 1grm');
    expect(structures()).toBe(2);
    expect(labelsOf(plugin, status()?.actions)).toEqual(['Undo', 'Load a copy']);
    nowOf(plugin, status()!.actions![1]).run!();
    await plugin.settle();
    await microtasks();
    expect(structures()).toBe(3);
  });

  it('a check on what is typed stays at the field, nothing runs, nothing is posted (B9)', async () => {
    await open();
    const before = steps();
    // the field holds v5's example id: emptied first
    await type(idsField(), '');
    button(well('data.load-entry'), 'Load').click();
    await microtasks();
    expect(idsField().getAttribute('aria-invalid')).toBe('true');
    expect(well('data.load-entry').textContent).toContain('Enter an entry id');
    expect(status()).toBeUndefined();
    expect(steps()).toBe(before);
    await type(idsField(), '1');
    expect(idsField().getAttribute('aria-invalid')).toBeNull();
  });

  it('a failed load goes to the status line with its hint and Retry; the well keeps its form and its parts (EC-51)', async () => {
    await open();
    const w = well('data.load-entry');
    const cls = w.className;
    await download('9xyz');
    expect(structures()).toBe(0);
    expect(status()).toMatchObject({ kind: 'error' });
    expect(labelsOf(plugin, status()?.actions)).toContain('Retry');
    expect(idsField().value).toBe('9xyz');
    // the well is the same element, its class unchanged (its height is the pane's look, not jsdom's)
    expect(well('data.load-entry')).toBe(w);
    expect(w.className).toBe(cls);
    // said at the ids field too, which outlasts the status line
    expect(idsField().getAttribute('aria-invalid')).toBe('true');
    expect(w.textContent).toContain('9xyz (updated cif): ');
    // Retry runs it again, with the same ids
    const retry = status()!.actions!.find((a) => a.label === 'Retry')!;
    retry.run();
    await plugin.settle();
    await microtasks();
    expect(status()).toMatchObject({ kind: 'error' });
    expect(idsField().value).toBe('9xyz');
  });
});

describe('Paste data', () => {
  /** The accessible name of a field: its `aria-labelledby` text, else its `aria-label`. */
  const nameOf = (el: Element) =>
    (el.getAttribute('aria-labelledby') ?? '')
      .split(' ')
      .map((id) => document.getElementById(id)?.textContent?.trim() ?? '')
      .join(' ')
      .trim() ||
    el.getAttribute('aria-label') ||
    '';

  it('the Data field is named by its label, and a bad paste says the data could not be read, not an engine error', async () => {
    await open();
    const w = well('data.load-data');
    w.querySelector<HTMLElement>('[role="heading"] button')!.click();
    await microtasks();
    const field = w.querySelector('textarea') as HTMLTextAreaElement;
    expect(nameOf(field)).toBe('Data');
    field.value = 'this is not a structure';
    field.dispatchEvent(new Event('change', { bubbles: true }));
    await microtasks();
    const go = [...w.querySelectorAll('button')].find((b) => b.textContent?.trim() === 'Load') as HTMLButtonElement;
    expect(go).toBeDefined();
    go.click();
    await plugin.settle();
    await microtasks();
    expect(structures()).toBe(0);
    expect(status()).toMatchObject({ kind: 'error' });
    expect(status()?.text).toMatch(/could not be read as mmCIF/);
    expect(status()?.text).not.toMatch(/Cannot read|undefined|TypeError/);
  });
});

describe('Open files: the picker and a drop target (F-LOAD-3, F-LOAD-4, EC-52)', () => {
  const dropOn = (target: Element, files: File[]) => {
    const e = dragEvent('drop', files);
    target.dispatchEvent(e);
    return e;
  };

  it('a drop on the well opens the files, once: the well took it, the shell’s whole-area drop leaves it alone', async () => {
    await open();
    const before = steps();
    const w = well('data.load-files');
    w.dispatchEvent(dragEvent('dragenter', [file('1cbs.cif')]));
    expect(w.hasAttribute('data-dragging')).toBe(true);
    const e = dropOn(w, [file('1cbs.cif')]);
    expect(e.defaultPrevented).toBe(true);
    expect(w.hasAttribute('data-dragging')).toBe(false);
    await until(() => structures() === 1);
    await plugin.settle();
    await microtasks();
    expect(steps()).toBe(before + 1);
  });

  it('choosing files in the picker opens them at once and leaves the field empty', async () => {
    await open();
    const before = steps();
    well('data.load-files').querySelector<HTMLButtonElement>('[role="heading"] button')!.click();
    await microtasks();
    const input = well('data.load-files').querySelector('input[type="file"]') as HTMLInputElement;
    Object.defineProperty(input, 'files', { value: [file('a.cif'), file('b.cif')], configurable: true });
    input.dispatchEvent(new Event('change', { bubbles: true }));
    // at work from the choice on, the reading of the files too
    flush();
    expect(well('data.load-files').textContent).toContain('Opening 2 files…');
    await until(() => structures() === 2);
    await plugin.settle();
    await microtasks();
    expect(steps()).toBe(before + 1);
    await plugin.commands.run('view.open', { view: 'home' });
    await microtasks();
    expect(well('data.load-files').textContent).toContain('Select files');
  });

  it('files dropped while others open queue: each shown at once, in the order they came; one unreadable, one stopped, the next goes on', async () => {
    await open();
    const w = well('data.load-files');
    // the first is slow to read: what comes after it, read already, still opens after it
    const slow = file('a.cif');
    let read = () => {};
    const bytes = slow.arrayBuffer.bind(slow);
    Object.defineProperty(slow, 'arrayBuffer', {
      value: () => new Promise<void>((r) => (read = r)).then(bytes),
    });
    const gone = file('gone.cif');
    Object.defineProperty(gone, 'arrayBuffer', { value: () => Promise.reject(new Error('NotReadableError')) });
    const lines = () =>
      [...w.querySelectorAll('[data-content="loading"]')].map((e) => e.querySelector('span[aria-hidden]')?.textContent);
    const opened: string[] = [];
    const run = plugin.commands.run.bind(plugin.commands) as (id: string, a: any, ...rest: unknown[]) => unknown;
    const spy = vi.spyOn(plugin.commands, 'run').mockImplementation(((id: string, a: any, ...rest: unknown[]) => {
      if (id === 'data.load-files') opened.push(a.files.map((f: { name: string }) => f.name).join());
      return run(id, a, ...rest);
    }) as never);
    try {
      dropOn(w, [slow]);
      dropOn(w, [gone]);
      dropOn(w, [file('c.cif')]);
      dropOn(w, [file('d.cif'), file('e.cif')]);
      flush();
      // (the well opened to say it)
      expect(lines()).toEqual(['Opening a.cif…', 'Waiting: gone.cif', 'Waiting: c.cif', 'Waiting: 2 files']);
      await until(() => lines().length === 3);
      expect(status()?.text).toBe('gone.cif could not be read');
      expect(opened).toEqual([]);
      // c's own Cancel: c alone goes
      [...w.querySelectorAll('[data-content="loading"]')][1].querySelector('button')!.click();
      await until(() => lines().length === 2);
      read();
      await until(() => structures() === 3);
      await plugin.settle();
      await microtasks();
      expect(opened).toEqual(['a.cif', 'd.cif,e.cif']);
    } finally {
      read();
      spy.mockRestore();
    }
  });

  it('a file that cannot be read says so in the status line; nothing loads', async () => {
    await open();
    const gone = file('gone.cif');
    Object.defineProperty(gone, 'arrayBuffer', { value: () => Promise.reject(new Error('NotReadableError')) });
    dropOn(well('data.load-files'), [gone]);
    await until(() => status()?.text === 'gone.cif could not be read');
    await microtasks();
    expect(structures()).toBe(0);
    expect(well('data.load-files').querySelector('[aria-busy="true"]')).toBeNull();
  });

  it('a drop on the field inside the open well loads once: one step, one structure', async () => {
    await open();
    const before = steps();
    well('data.load-files').querySelector<HTMLButtonElement>('[role="heading"] button')!.click();
    await microtasks();
    const field = well('data.load-files').querySelector('input[type="file"]')!.parentElement!;
    dropOn(field, [file('one.cif')]);
    await plugin.settle();
    await microtasks();
    expect(steps()).toBe(before + 1);
    expect(structures()).toBe(1);
  });

  it('ten files dropped load as one step (F-LOAD-4)', async () => {
    await open();
    const before = steps();
    // a small structure each: the step and the count are the point, not 1CBS's parse ten times
    const files = Array.from({ length: 10 }, (_, i) => file(`copy${i}.cif`, ligandsCif(1)));
    dropOn(well('data.load-files'), files);
    await plugin.settle();
    await microtasks();
    expect(steps()).toBe(before + 1);
    expect(structures()).toBe(10);
  });

  it('a file it cannot read goes to the status line with the known formats, wherever Home is (EC-52)', async () => {
    await open();
    dropOn(well('data.load-files'), [file('notes.txt', 'hello')]);
    await plugin.settle();
    await microtasks();
    expect(structures()).toBe(0);
    expect(status()).toMatchObject({ kind: 'error' });
    expect(status()?.text).toMatch(/notes\.txt|format/i);
    expect(status()?.detail ?? status()?.text).toMatch(/cif|Known formats/i);
  });
});
