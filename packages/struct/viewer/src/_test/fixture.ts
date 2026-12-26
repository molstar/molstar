/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the viewer's tests share: a default plugin (made once per file), a host element, 1CBS loaded from the
// repository's examples as data (jsdom's `File` is not one the engine reads), a key as a browser sends it.

import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { type Action, type ActionNow, actionNow } from '@molstar/ui/components/action/action';
import { flush } from '@molstar/ui/dom';
import { adoptStyles, releaseStyles } from '@molstar/ui/styles/registry';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { loadPaneChrome } from '../panes.js';
import { needFramesViews } from '../views/trajectory/frames-bar.js';
import { loadSelectionPanel } from '../views/selection/selection-tab.js';
import { loadSceneOther } from '../views/scene/scene-other.js';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import { loadFocusView } from '../views/scene/scene-inspector-view.js';
import { setImmediate } from 'node:timers/promises';
import { afterAll, beforeAll } from 'vitest';
import { loadGroupInspectors, loadSequenceBand } from '../views/sequence/sequence-band.js';
import { createStructViewer, type StructViewer, type StructViewerOptions, type StructViewerSpec } from '../index.js';

export const defaultPlugin = () => testStructPlugin({ features: DefaultStructPluginSpec().features, replace: true });

let cif: string | undefined;

/** 1CBS into the plugin, as the host's load. */
export async function load1cbs(plugin: StructPlugin): Promise<void> {
  cif ??= readFileSync(resolve(import.meta.dirname, '../../../../../data/examples/1cbs_updated.cif'), 'utf8');
  const r = await plugin.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
}

/**
 * The viewer's chunks a test reaches through a view (the Selection panel, the stage panes' chrome, the frames' views,
 * Scene's other rows, the Focus inspector, the sequence band over a loaded structure), loaded once a worker: a view that
 * mounts after its chunk loads draws in the test's own settle, however busy the machine (a dynamic import is real time;
 * a test's settle counts microtasks), and no import is left pending when a short file ends.
 */
let chunks: Promise<unknown> | undefined;
export const viewerChunks = () =>
  (chunks ??= Promise.all([
    loadSelectionPanel(),
    loadPaneChrome(),
    needFramesViews(),
    loadSceneOther(),
    loadFocusView(),
    loadSequenceBand(),
    loadGroupInspectors(),
  ]));

/** A menu row's submenu as it is when it opens. */
export const submenu = (i: MenuItem | undefined) =>
  (typeof i?.items === 'function' ? i.items() : i?.items) as readonly MenuItem[];

/**
 * Keeps the UI's styles in the document for the whole file, called at its top: they go with their last user, so jsdom
 * parses every sheet again at each viewer a test mounts (about 15 ms). For a file that mounts many and gains by it (the
 * first four: 11 to 20 % of their tests' time), not one that checks that the styles go.
 */
export function holdStyles() {
  beforeAll(() => adoptStyles(document));
  afterAll(() => releaseStyles(document));
}

/** A viewer in a fresh host element, its chunks loaded; `close` disposes it and removes the element. */
export async function mountViewer(
  plugin: StructPlugin,
  spec?: StructViewerSpec,
  options?: StructViewerOptions,
): Promise<{ viewer: StructViewer; el: HTMLElement; close(): Promise<void> }> {
  await viewerChunks();
  // jsdom paints nothing: a press's work starts at once (ui's `pagePainted`), within the test's own settle
  Object.defineProperty(document, 'hidden', { configurable: true, value: true });
  const el = document.createElement('div');
  document.body.append(el);
  const viewer = await createStructViewer(plugin, el, spec, options);
  flush();
  return {
    viewer,
    el,
    async close() {
      await viewer.dispose();
      el.remove();
    },
  };
}

export function key(target: EventTarget, k: string, init: KeyboardEventInit = {}): KeyboardEvent {
  const e = new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true, composed: true, ...init });
  target.dispatchEvent(e);
  flush();
  return e;
}

/** Every microtask queued so far has run (a macrotask turn: no count to outgrow on a busy machine), then the DOM flush. */
export const microtasks = async () => {
  await setImmediate(); // node's, never faked
  flush();
};

/** An mmCIF of one entity in `n` chains, an atom each (the crowded case's shape, small). */
export function crowdedCif(n: number) {
  const lines = [
    'data_CROWD',
    '_entry.id CROWD',
    'loop_',
    '_entity.id',
    '_entity.type',
    '_entity.pdbx_description',
    "1 polymer 'capsid protein'",
    'loop_',
    '_atom_site.group_PDB',
    '_atom_site.id',
    '_atom_site.type_symbol',
    '_atom_site.label_atom_id',
    '_atom_site.label_comp_id',
    '_atom_site.label_asym_id',
    '_atom_site.label_entity_id',
    '_atom_site.label_seq_id',
    '_atom_site.Cartn_x',
    '_atom_site.Cartn_y',
    '_atom_site.Cartn_z',
    '_atom_site.auth_asym_id',
    '_atom_site.auth_seq_id',
    '_atom_site.pdbx_PDB_model_num',
  ];
  for (let i = 0; i < n; i++) {
    const chain = `C${i}`;
    lines.push(`ATOM ${i + 1} C CA ALA ${chain} 1 1 ${i % 50}.0 ${Math.floor(i / 50)}.0 0.0 ${chain} 1 1`);
  }
  return `${lines.join('\n')}\n`;
}

/** An mmCIF of a one-residue polymer and `n` copies of one ligand, each in its own chain (a crowded binding site). */
export function ligandsCif(n: number) {
  const lines = [
    'data_LIGANDS',
    '_entry.id LIGANDS',
    'loop_',
    '_entity.id',
    '_entity.type',
    '_entity.pdbx_description',
    "1 polymer 'protein'",
    "2 non-polymer 'HEME'",
    'loop_',
    ...['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_comp_id', 'label_asym_id', 'label_entity_id']
      .concat(['label_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'auth_asym_id', 'auth_seq_id', 'pdbx_PDB_model_num'])
      .map((c) => `_atom_site.${c}`),
    'ATOM 1 C CA ALA A 1 1 0.0 0.0 0.0 A 1 1',
  ];
  for (let i = 0; i < n; i++) {
    const chain = `L${i}`;
    lines.push(`HETATM ${i + 2} FE FE HEM ${chain} 2 . ${i % 50}.0 ${Math.floor(i / 50)}.0 5.0 ${chain} ${i + 1} 1`);
  }
  return `${lines.join('\n')}\n`;
}

/**
 * A font that draws nothing: a measurement's label is made in Node, not looked at (the plugin's tests do the same).
 * Returns the restore (the canvas module unset, the atlas cleared).
 */
export function fakeFont(): () => void {
  const context = {
    measureText: (text: string) => ({ width: 10 * text.length, actualBoundingBoxLeft: 0, actualBoundingBoxRight: 10 }),
    clearRect() {},
    fillText() {},
    getImageData: (_x: number, _y: number, w: number, h: number) => ({ data: new Uint8ClampedArray(w * h * 4) }),
  };
  setCanvasModule({ createCanvas: () => ({ getContext: () => context }) } as never);
  return () => {
    setCanvasModule(undefined);
    clearFontAtlasCache();
  };
}

/** What an action says now (its command's, read from the plugin's: ui's action §2); throws where it draws nothing. */
export function nowOf(plugin: StructPlugin, action: Action | undefined): ActionNow {
  const now = action && actionNow(action, plugin.commands);
  if (!now) throw new Error('no action');
  return now;
}

/** The labels of a list of actions, as `nowOf` reads them. */
export const labelsOf = (plugin: StructPlugin, actions: readonly Action[] | undefined) =>
  actions?.map((a) => nowOf(plugin, a).label);

/** Timers a test steps: the status's fade, the tasks' wait, the layout's write. */
export function manualTimers() {
  let seq = 0;
  const due = new Map<number, () => void>();
  return {
    setTimeout: (fn: () => void) => {
      due.set(++seq, fn);
      return seq;
    },
    clearTimeout: (id: unknown) => void due.delete(id as number),
    runAll() {
      const fns = [...due.values()];
      due.clear();
      for (const f of fns) f();
    },
  };
}
