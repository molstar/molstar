// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { hemeCif, recordingAssets, testStructPlugin } from '@molstar/struct-plugin/testing';
import { createStructViewer, DefaultStructViewerSpec, type StructViewer } from '@molstar/struct-viewer';
import { loadSceneOther } from '@molstar/struct-viewer/views/scene/scene-other';
import { flush } from '@molstar/ui/dom';
import { afterEach, describe, expect, it } from 'vitest';
import { AssemblySymmetry, AxesKind } from '../struct-plugin.js';
import { AssemblySymmetryViews, SymmetryRowId } from '../struct-viewer.js';
import {
  AsymmetricSymmetry,
  gatedAssets,
  HemoglobinSymmetry,
  heterodimerCif,
  hemoglobinCif,
  RcsbGraphQl,
  rcsbAnswer,
} from './struct-fixtures.js';

// Assembly symmetry's Scene other row (the package's `_spec`, Viewer part) in jsdom: a real plugin and the real shell,
// both parts lazy as the app composes them; RCSB PDB a recording port answering in the service's shape (or failing).

let plugin: StructPlugin | undefined;
let viewer: StructViewer | undefined;
let el: HTMLElement | undefined;
afterEach(async () => {
  await viewer?.dispose();
  await plugin?.dispose();
  el?.remove();
  plugin = viewer = el = undefined;
});

const microtasks = async (n: number) => {
  for (let i = 0; i < n; i++) await Promise.resolve();
};
const settle = async () => {
  await viewer!.settle();
  await microtasks(8);
  flush();
};

/** The plugin and viewer over `cif`, its RCSB PDB answering `answer` (none: failing); the Other group opened. */
async function open(cif: string, answer?: readonly object[], given?: Parameters<typeof testStructPlugin>[0]['assets']) {
  await loadSceneOther();
  const assets = given ?? recordingAssets((url) => (url === RcsbGraphQl && answer ? rcsbAnswer(answer) : undefined));
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [AssemblySymmetry],
    assets,
    config: { security: { host: 'app' } },
  });
  el = document.createElement('div');
  document.body.append(el);
  viewer = await createStructViewer(plugin, el, { ...DefaultStructViewerSpec(), extensions: [AssemblySymmetryViews] });
  const r = await plugin.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await viewer.run('view.open', { view: 'scene' });
  await settle();
  return { assets };
}

/** 4HHB, its RCSB PDB answering only once released (`assets.release()`). */
async function gatedOpen() {
  const assets = gatedAssets(HemoglobinSymmetry);
  await open(hemoglobinCif(), HemoglobinSymmetry, assets);
  return { assets };
}

const structure = () => plugin!.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
const scene = () => el!.querySelector('[data-msui-view="core.tab.scene"]') as HTMLElement;
const rowOf = (key: string) =>
  scene().querySelector(`[data-scene-key="${key}"]`)?.closest<HTMLElement>('[role="treeitem"]') ?? undefined;
const symmetryRow = () => rowOf(`${structure()}/place:${SymmetryRowId}`);
const compact = () => scene().querySelector<HTMLElement>(`[data-struct-other-compact="${SymmetryRowId}"]`);
const inspector = () => scene().querySelector('[data-scene-inspector]') as HTMLElement;
const body = () => inspector().querySelector<HTMLElement>(`[data-struct-other-body="${SymmetryRowId}"]`);
const button = (root: HTMLElement, name: string) =>
  [...root.querySelectorAll<HTMLButtonElement>('button')].find(
    (b) => b.getAttribute('aria-label') === name || b.textContent?.trim() === name,
  );
const click = async (b: HTMLElement | undefined) => {
  b!.click();
  flush();
  await settle();
};
/** Picks the row: the stub's pick loads both parts (its first use), then the loaded row is picked. */
/** Picks the row: the stub's pick loads both parts (its first use); the stub stays picked, the loaded row over it. */
async function pick() {
  await click(symmetryRow());
  expect(await plugin!.extensions.load('assembly-symmetry')).toEqual({ ok: true });
  await settle();
}

describe("assembly symmetry's Scene other row", () => {
  it('4HHB: the stub row, then the hint and Fetch, "2 symmetries", the select (C1 left out), the eye, Color by cluster', async () => {
    const { assets } = await open(hemoglobinCif(), HemoglobinSymmetry);
    // the stub's row before anything loads: its label and the placeholder's line
    expect(symmetryRow()!.textContent).toContain('Assembly symmetry');
    expect(symmetryRow()!.textContent).toContain('Loads when opened');
    expect(plugin!.extensions.list.value.find((e) => e.id === 'assembly-symmetry')?.state).toBe('stub');
    await pick();
    expect(symmetryRow()!.textContent).toContain('From RCSB PDB');
    // the hint before the fetch: nothing fetched for the row itself
    expect(body()!.textContent).toContain('The symmetries come from RCSB PDB');
    expect(assets.reads).not.toContain(RcsbGraphQl);
    // busy while fetching: the line and the body say so until the answer is in
    button(body()!, 'Fetch')!.click();
    await microtasks(4);
    flush();
    expect(symmetryRow()!.textContent).toContain('Fetching from RCSB PDB…');
    expect(body()!.textContent).toContain('Fetching the symmetries from RCSB PDB…');
    await settle();
    expect(symmetryRow()!.textContent).toContain('2 symmetries');
    const select = body()!.querySelector<HTMLButtonElement>('[aria-label="Symmetry"]')!;
    expect(select.textContent).toContain('C2 · global · A2B2');
    await click(select);
    expect([...document.querySelectorAll('[role="option"]')].map((o) => o.textContent?.trim())).toEqual([
      'C2 · global · A2B2',
      'D2 · pseudo · A4',
    ]);
    await click(
      [...document.querySelectorAll<HTMLElement>('[role="option"]')].find((o) => o.textContent?.includes('D2')),
    );
    expect(body()!.querySelector('[aria-label="Symmetry"]')!.textContent).toContain('D2 · pseudo · A4');

    // the eye: the chosen symmetry's axes, one step
    await click(button(symmetryRow()!, 'Show or hide Assembly symmetry'));
    expect(symmetryRow()!.textContent).toContain('D2 axes');
    await click(button(symmetryRow()!, 'Show or hide Assembly symmetry'));
    expect(symmetryRow()!.textContent).toContain('2 symmetries');

    const color = body()!.querySelector<HTMLButtonElement>('[role="switch"][aria-label="Color by cluster"]')!;
    expect(color.getAttribute('aria-checked')).toBe('false');
    await click(color);
    expect(body()!.querySelector('[aria-label="Color by cluster"]')!.getAttribute('aria-checked')).toBe('true');
  });

  it('the compact body under the row (viewer › Scene › Other rows): Fetch, fetching, the select; its presses pick nothing', async () => {
    const { assets } = await gatedOpen();
    // the stub's row: none under it (a placeholder has no compact body)
    expect(compact()).toBeNull();
    expect(await plugin!.extensions.load('assembly-symmetry')).toEqual({ ok: true });
    await settle();
    // the row keeps its icon: it does not open
    expect(symmetryRow()!.getAttribute('aria-expanded')).toBeNull();
    expect(compact()!.textContent).toContain('Fetch');
    // a control's press is its own: the row stays unpicked
    button(compact()!, 'Fetch')!.click();
    await microtasks(8);
    flush();
    expect(symmetryRow()!.getAttribute('aria-selected')).toBe('false');
    // fetching: said in words (never an empty row)
    expect(compact()!.textContent).toContain('Fetching from RCSB PDB…');
    assets.release();
    await settle();
    expect(symmetryRow()!.textContent).toContain('2 symmetries');
    // then the select (C1 left out): its trigger and its option pick nothing either
    const select = compact()!.querySelector<HTMLButtonElement>('[aria-label="Symmetry"]')!;
    expect(select.textContent).toContain('C2 · global · A2B2');
    await click(select);
    await click(
      [...document.querySelectorAll<HTMLElement>('[role="option"]')].find((o) => o.textContent?.includes('D2')),
    );
    expect(compact()!.querySelector('[aria-label="Symmetry"]')!.textContent).toContain('D2 · pseudo · A4');
    expect(symmetryRow()!.getAttribute('aria-selected')).toBe('false');
    // the same choice in the inspector's body, once picked
    await click(symmetryRow());
    expect(body()!.querySelector('[aria-label="Symmetry"]')!.textContent).toContain('D2 · pseudo · A4');
  });

  it('C1 only (a runtime answer): the row stays, muted, its reason its description; its compact body gone; the status says it once (ui tree §4)', async () => {
    await open(heterodimerCif(), AsymmetricSymmetry);
    expect(await plugin!.extensions.load('assembly-symmetry')).toEqual({ ok: true });
    await settle();
    await click(button(compact()!, 'Fetch'));
    const row = symmetryRow()!;
    expect(row).toBeTruthy();
    expect(row.textContent).toContain('Not available: RCSB PDB lists no symmetry for this assembly but C1');
    expect(compact()).toBeNull();
    expect(button(row, 'Show or hide Assembly symmetry')!.hasAttribute('disabled')).toBe(true);
    const said = viewer!.status.log.entries.value.filter((e) => e.text.includes('lists no symmetry'));
    expect(said).toHaveLength(1);
    // ⋯ › Hide dismisses it
    await click(button(row, 'More for Assembly symmetry'));
    await click(
      [...document.querySelectorAll<HTMLElement>('[role="menuitem"]')].find((i) => i.textContent?.includes('Hide')),
    );
    expect(symmetryRow()).toBeUndefined();
    // a later load asks again: the row is back (a new structure, the dismissal forgotten with the old one)
    await plugin!.commands.run('session.clear', { confirm: true });
    await settle();
    const loaded = await plugin!.api.data.loadData({ data: heterodimerCif(), format: 'mmcif' }, { origin: 'host' });
    expect(loaded.ok).toBe(true);
    await settle();
    await settle();
    expect(symmetryRow()).toBeTruthy();
  });

  it('a PDB entry loaded as its model (the file lists no assemblies) is never offered the row either', async () => {
    const asModel = heterodimerCif()
      .split('\n')
      .filter((l) => !l.startsWith('_pdbx_struct_'))
      .join('\n');
    await open(asModel, AsymmetricSymmetry);
    for (let i = 0; i < 3; i++) await settle();
    expect(symmetryRow()).toBeUndefined();
  });

  it('a Model Archive entry is never offered the row (cheaply known: no PDB id), and no click makes a row vanish', async () => {
    await open(heterodimerCif().replaceAll('1HET', 'ma-bak-cepc-0003'), AsymmetricSymmetry);
    for (let i = 0; i < 3; i++) await settle();
    expect(symmetryRow()).toBeUndefined();
    // a PDB entry's: offered, and still there after its part loaded and found nothing but C1
    await viewer!.dispose();
    await plugin!.dispose();
    el!.remove();
    await open(heterodimerCif(), AsymmetricSymmetry);
    expect(symmetryRow()).toBeTruthy();
    await click(symmetryRow());
    expect(await plugin!.extensions.load('assembly-symmetry')).toEqual({ ok: true });
    await settle();
    expect(symmetryRow()).toBeTruthy();
  });

  it("the axes' node under the structure's Other group (not a root Shapes row); picked, its params as a form", async () => {
    await open(hemoglobinCif(), HemoglobinSymmetry);
    await pick();
    await click(button(symmetryRow()!, 'Show or hide Assembly symmetry'));
    await plugin!.settle();
    await settle();
    const axes = plugin!.models.scene.children(structure(), 'other').value.find((n) => n.kind === AxesKind)!;
    const row = rowOf(axes.id)!;
    const other = rowOf(`${structure()}/other`)!;
    expect(row.getAttribute('aria-level')).toBe(String(Number(other.getAttribute('aria-level')) + 1));
    expect(rowOf('section:shapes')).toBeUndefined();
    await click(row);
    await plugin!.settle();
    await settle();
    // the full form over its params (v5's: the mesh's, then visuals, scale, the axes' and cage's colors under Advanced)
    const form = () => inspector().querySelector<HTMLElement>('.msui-params-params-form-form')!;
    expect(form().textContent).toContain('Opacity');
    await click([...form().querySelectorAll<HTMLElement>('button')].find((b) => b.textContent?.trim() === 'Advanced'));
    expect(form().textContent).toContain('Scale');
    for (const label of ['Axes color', 'Cage color', 'Visuals']) expect(form().textContent).toContain(label);
  });

  it('a failure names RCSB PDB with Retry (EC-223); an entry with only C1 says so', async () => {
    await open(hemoglobinCif());
    await pick();
    await click(button(body()!, 'Fetch'));
    expect(body()!.querySelector('[role="alert"]')!.textContent).toContain('from RCSB PDB');
    expect(symmetryRow()!.textContent).toContain('RCSB PDB failed');
    expect(button(body()!, 'Retry')).toBeTruthy();
    await viewer!.dispose();
    await plugin!.dispose();
    el!.remove();

    await open(heterodimerCif(), AsymmetricSymmetry);
    await pick();
    await click(button(body()!, 'Fetch'));
    // an answer found by running: the row stays, its reason in place of the body
    expect(inspector().textContent).toContain('RCSB PDB lists no symmetry for this assembly but C1');
    expect(symmetryRow()!.textContent).toContain('Not available: RCSB PDB lists no symmetry');
  });

  it("the stub's `when` follows one state a structure: asked again, the tree settles (no re-derivation loop)", async () => {
    await open(hemoglobinCif(), HemoglobinSymmetry);
    const on = { plugin: plugin!, structure: structure() };
    const when = AssemblySymmetryViews.stub.places[0].when!;
    expect(when(on)).toBe(when(on));
    // the tree asked it a bounded number of times: after a settle, no more asks without a change
    let asked = 0;
    const counted = { ...AssemblySymmetryViews.stub.places[0], when: (o: typeof on) => (asked++, when(o)) };
    await viewer!.dispose();
    el!.remove();
    el = document.createElement('div');
    document.body.append(el);
    viewer = await createStructViewer(plugin!, el, {
      ...DefaultStructViewerSpec(),
      extensions: [{ ...AssemblySymmetryViews, stub: { places: [counted] } }],
    });
    await viewer.run('view.open', { view: 'scene' });
    await settle();
    const after = asked;
    for (let i = 0; i < 5; i++) await settle();
    expect(symmetryRow()).toBeTruthy();
    expect(asked).toBe(after);
  });

  it('EC-222: no row for a structure of one polymer chain (1TQN-like)', async () => {
    await open(hemeCif());
    expect(rowOf(`${structure()}/other`)).toBeUndefined();
    expect(symmetryRow()).toBeUndefined();
  });
});
