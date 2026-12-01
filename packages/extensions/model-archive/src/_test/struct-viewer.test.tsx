// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import type { AssetManagerProvider } from '@molstar/struct-plugin/engine/ports';
import { embeddedSecurityDefaults } from '@molstar/struct-plugin/security/policy';
import { recordingAssets, testStructPlugin } from '@molstar/struct-plugin/testing';
import { createStructViewer, DefaultStructViewerSpec, type StructViewer } from '@molstar/struct-viewer';
import { loadPaneChrome } from '@molstar/struct-viewer/panes';
import { menuRows } from '@molstar/struct-viewer/places';
import { loadSceneOther } from '@molstar/struct-viewer/views/scene/scene-other';
import { flush } from '@molstar/ui/dom';
import { afterEach, beforeAll, describe, expect, it } from 'vitest';
import { ModelArchive, type PaeModel, paeModelOf } from '../struct-plugin.js';
import { ModelArchiveViews, PaePlaceIds } from '../struct-viewer.js';
import {
  type Chains,
  afdbAnswers,
  afdbCif,
  gatedAssets,
  ownPaeCif,
  residuesOf,
  twoModels,
  withoutScore,
} from './struct-fixtures.js';

// Model Archive's viewer part (the package's `_spec`, Viewer part) in jsdom: a real plugin and the real shell, both
// parts lazy as the app composes them (the default plugin and viewer specs); AlphaFold DB a recording port answering in
// the service's shape (or failing). The places: the stub row, the toolbar button, the atom menu row, the pane and
// its plot's gestures (keys, the pointer over a measured plot), the row's inspector.

let plugin: StructPlugin | undefined;
let viewer: StructViewer | undefined;
let el: HTMLElement | undefined;
afterEach(async () => {
  await viewer?.dispose();
  await plugin?.dispose();
  el?.remove();
  plugin = viewer = el = undefined;
});
beforeAll(async () => {
  await Promise.all([loadSceneOther(), loadPaneChrome(), import('../struct/pane.js'), import('../struct/viewer.js')]);
});

const microtasks = async (n = 8) => {
  for (let i = 0; i < n; i++) await Promise.resolve();
};
const settle = async () => {
  await viewer!.settle();
  await microtasks();
  flush();
  await microtasks();
  flush();
};

type Run = { id: string; args: Record<string, unknown> };

/** The plugin and the viewer over `cifs` (each loaded), the command runs recorded. */
async function open(cifs: string[], assets: AssetManagerProvider, security: object = { host: 'app' }) {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [ModelArchive],
    assets,
    config: { security: security as never },
  });
  el = document.createElement('div');
  document.body.append(el);
  viewer = await createStructViewer(plugin, el, { ...DefaultStructViewerSpec(), extensions: [ModelArchiveViews] });
  viewer.shell.setArea(1200, 800);
  const runs: Run[] = [];
  plugin.events.command.subscribe((e) => runs.push({ id: e.id, args: (e as { args?: object }).args as never }));
  for (const cif of cifs) {
    const r = await plugin.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' });
    if (!r.ok) throw new Error(r.message);
  }
  await settle();
  return { runs };
}

const structures = () => plugin!.models.scene.roots.value.filter((n) => n.kind === 'structure').map((n) => n.id);
const model = (): PaeModel => paeModelOf(plugin!.models)!;
const state = () => plugin!.extensions.list.value.find((e) => e.id === 'model-archive')?.state;
const pane = () => el!.querySelector<HTMLElement>('[data-model-archive-pane]');
const plot = () => el!.querySelector<HTMLElement>('[data-pae-plot]')!;
const pairLine = () => el!.querySelector('[data-pae-pair-line]')!.textContent;
const summary = () => el!.querySelector<HTMLElement>('[data-pae-summary]');
const marks = () => plugin!.models.highlight.marks.value.get(PaePlaceIds.pane) ?? [];
const buttons = (root: ParentNode) => [...root.querySelectorAll<HTMLButtonElement>('button')];
const button = (root: ParentNode, name: string) =>
  buttons(root).find(
    (b) =>
      b.getAttribute('aria-label') === name || b.getAttribute('data-tip') === name || b.textContent?.trim() === name,
  );
/** The toolbar's button, while shown (a hidden one is kept in the pill, `hidden`). */
const toolbarButton = () => {
  const b = button(el!, 'Predicted aligned error');
  return b && !b.hidden ? b : undefined;
};
const click = async (b: HTMLElement | null | undefined) => {
  expect(b).toBeTruthy();
  b!.click();
  flush();
  await settle();
};
const key = async (k: string, shiftKey = false) => {
  plot().dispatchEvent(new KeyboardEvent('keydown', { key: k, shiftKey, bubbles: true }));
  flush();
  await settle();
};
const openPane = async () => {
  expect((await viewer!.run('view.open', { view: PaePlaceIds.pane })).ok).toBe(true);
  await settle();
  // the chunk and the model load
  await plugin!.extensions.load('model-archive');
  await settle();
};
const twoChains: Chains = [
  ['A', 4],
  ['B', 3],
];

describe("model archive's places: before it loads", () => {
  it('an AlphaFold model: the toolbar button and the atom menu row from the stub; nothing of the part loaded', async () => {
    // without a confidence score (with one, its theme loads the part at load)
    await open([withoutScore(afdbCif())], recordingAssets(afdbAnswers(residuesOf())));
    expect(state()).toBe('stub');
    expect(toolbarButton()).toBeTruthy();
    expect(toolbarButton()!.getAttribute('aria-pressed')).not.toBe('true');
    const rows = menuRows(viewer!, 'atom-menu', {
      target: { structures: [structures()[0]], select: { address: 'A:2' } },
    });
    expect(rows.map((r) => r.label)).toContain('Show in PAE');
    expect(state()).toBe('stub');
  });

  it('1TQN (no PAE): no toolbar button, no atom menu row, no pane', async () => {
    const cif = afdbCif().replace(/AF-P69905-F1/g, '1TQN');
    await open(
      [cif],
      recordingAssets(() => undefined),
    );
    expect(toolbarButton()).toBeUndefined();
    const rows = menuRows(viewer!, 'atom-menu', {
      target: { structures: [structures()[0]], select: { address: 'A:2' } },
    });
    expect(rows.map((r) => r.label)).not.toContain('Show in PAE');
    expect((await viewer!.run('view.open', { view: PaePlaceIds.pane })).ok).toBe(false);
  });
});

describe('the PAE pane', () => {
  it('opened alone: the offer "Fetch PAE (AlphaFold DB)", then busy, then the plot; one structure: no picker', async () => {
    const assets = gatedAssets(afdbAnswers(residuesOf()));
    await open([afdbCif()], assets);
    await openPane();
    expect(pane()).toBeTruthy();
    expect(pane()!.querySelector('[aria-label="Structure"]')).toBeNull();
    const fetch = button(pane()!, 'Fetch PAE (AlphaFold DB)');
    expect(fetch).toBeTruthy();
    fetch!.click();
    await microtasks();
    flush();
    expect(pane()!.querySelector('[data-pae-busy]')?.textContent).toContain('Fetching the PAE from AlphaFold DB…');
    assets.release();
    await settle();
    await settle();
    expect(plot()).toBeTruthy();
    expect(pairLine()).toBe('Point at a cell; drag a box to compare two ranges.');
    // the axes by chain letter, the diagonal, the scale's ticks
    expect(el!.querySelector('[data-pae-axis="aligned"]')!.textContent).toContain('A');
    expect(el!.querySelector('[data-pae-diagonal]')).toBeTruthy();
    expect(el!.querySelector('[data-pae-scale]')!.textContent).toContain('5');
  });

  it('a fetch AlphaFold DB does not answer: the failure with Retry; the offer stays', async () => {
    await open(
      [afdbCif()],
      recordingAssets(() => undefined),
    );
    await openPane();
    await click(button(pane()!, 'Fetch PAE (AlphaFold DB)'));
    expect(pane()!.textContent).toContain('Could not fetch the PAE of AF-P69905-F1: AlphaFold DB did not answer.');
    expect(button(pane()!, 'Retry')).toBeTruthy();
  });

  it('a policy refusing the read: Fetch disabled with the reason, nothing read', async () => {
    const listed = embeddedSecurityDefaults({ hosts: ['example.org'] });
    const assets = recordingAssets(afdbAnswers(residuesOf()));
    await open([afdbCif()], assets, {
      host: 'embedded',
      embedded: { ...embeddedSecurityDefaults(), person: listed.file },
    });
    await openPane();
    const fetch = button(pane()!, 'Fetch PAE (AlphaFold DB)')!;
    expect(fetch.disabled || fetch.getAttribute('aria-disabled') === 'true').toBe(true);
    expect(pane()!.textContent).toContain('alphafold.ebi.ac.uk');
    expect(assets.reads).toEqual([]);
  });

  it('the toolbar button: fetches and opens the pane, pressed while open; pressed again closes it', async () => {
    await open([afdbCif()], recordingAssets(afdbAnswers(residuesOf())));
    await click(toolbarButton());
    await plugin!.settle();
    await settle();
    expect(viewer!.panes.value).toContain(PaePlaceIds.pane);
    expect(toolbarButton()!.getAttribute('aria-pressed')).toBe('true');
    expect(plot()).toBeTruthy();
    await click(toolbarButton());
    expect(viewer!.panes.value).not.toContain(PaePlaceIds.pane);
    expect(toolbarButton()!.getAttribute('aria-pressed')).not.toBe('true');
  });

  it('two structures: the picker lists both; a pick shows the other (pae.show)', async () => {
    const { runs } = await open(
      [afdbCif(), afdbCif('Q8W3K0')],
      recordingAssets((u) => afdbAnswers(residuesOf())(u) ?? afdbAnswers(residuesOf(), 'Q8W3K0')(u)),
    );
    expect((await viewer!.run('pae.show', {})).ok).toBe(true);
    await settle();
    expect(pane()!.querySelector('[aria-label="Structure"]')).toBeTruthy();
    expect(model().shown.value.structure).toBe(structures()[0]);
    expect((await viewer!.run('pae.show', { structure: structures()[1] })).ok).toBe(true);
    await settle();
    expect(runs.filter((r) => r.id === 'pae.show')).toHaveLength(2);
    expect(model().row(structures()[1]).value.has).toBe(true);
  });

  it('floating: the pane pops out and keeps its plot', async () => {
    await open([afdbCif()], recordingAssets(afdbAnswers(residuesOf())));
    expect((await viewer!.run('pae.show', {})).ok).toBe(true);
    expect((await viewer!.run('view.pop-out', { pane: PaePlaceIds.pane })).ok).toBe(true);
    await settle();
    expect(viewer!.shell.layout.value.windows.some((w) => w.group.views.includes(PaePlaceIds.pane))).toBe(true);
    expect(plot()).toBeTruthy();
  });
});

describe("the plot's gestures", () => {
  async function ready(chains: Chains = [['A', 6]]) {
    const r = await open([afdbCif('P69905', chains)], recordingAssets(afdbAnswers(residuesOf(chains))));
    expect((await viewer!.run('pae.show', {})).ok).toBe(true);
    await settle();
    return r;
  }

  it('keys: arrows move the cursor (hover.set, the pair line), Enter selects the pair, Shift+arrows grow a box', async () => {
    const { runs } = await ready();
    await key('ArrowRight');
    expect(pairLine()).toBe('A 1 · A 1 · 1.0 Å');
    await key('ArrowRight');
    expect(pairLine()).toBe('A 1 · A 2 · 2.0 Å');
    expect(runs.filter((r) => r.id === 'hover.set').at(-1)?.args).toMatchObject({
      surface: 'pae',
      target: { select: { address: 'A:1, A:2' } },
    });
    await key('Enter');
    expect(runs.filter((r) => r.id === 'selection.set').at(-1)?.args).toMatchObject({
      target: { structures: [structures()[0]], select: { address: 'A:1, A:2' } },
    });
    await key('ArrowDown', true);
    await key('ArrowDown', true);
    expect(summary()!.querySelector('[data-pae-aligned]')!.textContent).toBe('Aligned A 1–3');
    expect(summary()!.querySelector('[data-pae-scored]')!.textContent).toBe('Scored A 2');
    expect(summary()!.textContent).toContain('Mean error');
    expect(
      marks()
        .map((x) => x.tone)
        .sort(),
    ).toEqual(['primary', 'secondary']);
  });

  it("the box's Select selects both ranges; its ✕ clears the box and its marks; a click selects nothing while a box shows", async () => {
    const { runs } = await ready();
    await key('ArrowRight');
    await key('ArrowRight', true);
    await click(button(summary()!, 'Select'));
    expect(runs.filter((r) => r.id === 'selection.set').at(-1)?.args).toMatchObject({
      target: { select: { address: 'A:1, A:1-2' } },
    });
    const selects = runs.filter((r) => r.id === 'selection.set').length;
    await key('Enter');
    expect(runs.filter((r) => r.id === 'selection.set')).toHaveLength(selects);
    await click(button(summary()!, 'Clear the box'));
    expect(summary()).toBeNull();
    expect(marks()).toEqual([]);
  });

  it('the pointer over the measured plot: the crosshair, a click selects the pair, a drag draws a box, an edge resizes it', async () => {
    const { runs } = await ready();
    const p = plot();
    p.getBoundingClientRect = () => ({
      left: 0,
      top: 0,
      width: 60,
      height: 60,
      right: 60,
      bottom: 60,
      x: 0,
      y: 0,
      toJSON: () => ({}),
    });
    const fire = (type: string, x: number, y: number, buttons = 0) => {
      const e = new MouseEvent(type, { clientX: x, clientY: y, button: 0, buttons, bubbles: true });
      Object.defineProperty(e, 'pointerId', { value: 1 });
      p.dispatchEvent(e);
    };
    const frame = async () => {
      await new Promise((r) => setTimeout(r, 40));
      flush();
      await settle();
    };
    fire('pointermove', 25, 15);
    await frame();
    expect(pairLine()).toBe('A 2 · A 3 · 2.0 Å');
    expect(runs.filter((r) => r.id === 'hover.set').at(-1)?.args).toMatchObject({
      target: { select: { address: 'A:2, A:3' } },
    });
    fire('pointerdown', 25, 15, 1);
    fire('pointerup', 25, 15);
    await frame();
    expect(runs.filter((r) => r.id === 'selection.set').at(-1)?.args).toMatchObject({
      target: { select: { address: 'A:2, A:3' } },
    });
    // a drag from cell (1, 1) to (3, 4): the box
    fire('pointerdown', 15, 15, 1);
    fire('pointermove', 45, 35, 1);
    fire('pointerup', 45, 35);
    await frame();
    expect(summary()!.querySelector('[data-pae-aligned]')!.textContent).toBe('Aligned A 2–4');
    expect(summary()!.querySelector('[data-pae-scored]')!.textContent).toBe('Scored A 2–5');
    // the handles show; the right edge (x = 50) dragged to the last column
    expect(el!.querySelectorAll<HTMLElement>('[data-pae-handle]')[3].style.display).toBe('block');
    fire('pointermove', 50, 25);
    await frame();
    expect(p.style.cursor).toBe('ew-resize');
    fire('pointerdown', 50, 25, 1);
    fire('pointermove', 58, 25, 1);
    fire('pointerup', 58, 25);
    await frame();
    expect(summary()!.querySelector('[data-pae-scored]')!.textContent).toBe('Scored A 2–6');
  });

  it('a complex: chain bands and chain letters on the axes; the strips toggle (pae.set-strips)', async () => {
    const { runs } = await ready(twoChains);
    expect([...el!.querySelectorAll('[data-pae-chain]')].map((c) => c.getAttribute('data-pae-chain'))).toEqual([
      'A',
      'B',
      'A',
      'B',
    ]);
    const strips = () =>
      [...el!.querySelectorAll<HTMLElement>('[data-pae-strip]')].filter((s) => s.style.display !== 'none');
    expect(strips().length).toBeGreaterThan(0);
    await click(button(el!, 'pLDDT'));
    expect(runs.at(-1)).toMatchObject({ id: 'pae.set-strips', args: { on: false } });
    expect(model().strips.value).toBe(false);
    expect(strips()).toEqual([]);
  });

  it('the atom menu row: pae.show with its target puts the cursor on that residue', async () => {
    await ready();
    const rows = menuRows(viewer!, 'atom-menu', {
      target: { structures: [structures()[0]], select: { address: 'A:4' } },
    });
    rows.find((r) => r.label === 'Show in PAE')!.run!();
    await plugin!.settle();
    await settle();
    expect(model().shown.value.residue).toBe(3);
    expect(pairLine()).toBe('A 4 · A 4 · 1.0 Å');
  });

  it("the box's ranges: aligned on the left axis, scored on the top axis, both on the diagonal", async () => {
    await ready();
    await key('ArrowRight');
    await key('ArrowDown', true);
    await key('ArrowRight', true);
    const aligned = el!.querySelector<HTMLElement>('[data-pae-range="aligned"]')!;
    const scored = el!.querySelector<HTMLElement>('[data-pae-range="scored"]')!;
    expect(aligned.style.display).toBe('block');
    expect(aligned.style.top).toBe('0%');
    expect(scored.style.display).toBe('block');
    // the diagonal's two segments in the tones
    const seg = (r: string) => el!.querySelector(`[data-pae-plot] [data-pae-diagonal-range="${r}"]`)!;
    expect(seg('aligned').getAttribute('visibility')).toBe('visible');
    expect(seg('scored').getAttribute('visibility')).toBe('visible');
    expect(seg('aligned').getAttribute('stroke')).toBe('#c026d3');
    expect(seg('scored').getAttribute('stroke')).toBe('#8d6e63');
  });

  it('marks outlive no plot: another structure picked clears the box and its marks', async () => {
    const chains: Chains = [['A', 6]];
    await open(
      [afdbCif('P69905', chains), afdbCif('Q8W3K0', chains)],
      recordingAssets((u) => afdbAnswers(6)(u) ?? afdbAnswers(6, 'Q8W3K0')(u)),
    );
    expect((await viewer!.run('pae.show', { structure: structures()[0] })).ok).toBe(true);
    await settle();
    await key('ArrowRight');
    await key('ArrowRight', true);
    expect(marks().length).toBe(2);
    // the ranges named for the band's legend
    expect(marks().map((m) => [m.tone, m.name])).toEqual([
      ['primary', 'Aligned range'],
      ['secondary', 'Scored range'],
    ]);
    expect((await viewer!.run('pae.show', { structure: structures()[1] })).ok).toBe(true);
    await settle();
    expect(marks()).toEqual([]);
  });

  it("a file's several PAE metrics: the pane's Metric picker shows another (pae.show { metric })", async () => {
    const { runs } = await open(
      [ownPaeCif()],
      recordingAssets(() => undefined),
    );
    expect((await viewer!.run('pae.show', {})).ok).toBe(true);
    await settle();
    expect(pane()!.querySelector('[aria-label="Metric"]')).toBeTruthy();
    await key('ArrowRight');
    await key('ArrowRight');
    expect(pairLine()).toBe('A 1 · A 2 · 2.0 Å');
    expect((await viewer!.run('pae.show', { metric: 4 })).ok).toBe(true);
    await settle();
    expect(runs.some((r) => r.id === 'pae.show' && r.args?.metric === 4)).toBe(true);
    await key('ArrowRight');
    await key('ArrowRight');
    expect(pairLine()).toBe('A 1 · A 2 · 4.0 Å');
  });

  it('a new matrix of the same size (another frame, fetched again) redraws the plot', async () => {
    let answers = 0;
    const serve = afdbAnswers(residuesOf());
    await open(
      [twoModels(afdbCif())],
      recordingAssets((u) => {
        const body = serve(u);
        if (!body || !u.endsWith('.json') || ++answers === 1) return body;
        const json = JSON.parse(body);
        json[0].predicted_aligned_error = json[0].predicted_aligned_error.map((r: number[]) => r.map((v) => v * 2));
        return JSON.stringify(json);
      }),
    );
    expect((await viewer!.run('pae.show', {})).ok).toBe(true);
    await settle();
    await key('ArrowRight');
    await key('ArrowRight');
    expect(pairLine()).toBe('A 1 · A 2 · 2.0 Å');
    expect((await viewer!.run('trajectory.set-frame', { frame: 1 })).ok).toBe(true);
    await plugin!.settle();
    expect((await viewer!.run('pae.show', {})).ok).toBe(true);
    await settle();
    await key('ArrowRight');
    await key('ArrowRight');
    expect(pairLine()).toBe('A 1 · A 2 · 4.0 Å');
  });

  it('closing the pane clears its marks (EC-226)', async () => {
    await ready();
    await key('ArrowRight');
    await key('ArrowRight', true);
    expect(marks().length).toBe(2);
    expect((await viewer!.run('view.close', { pane: PaePlaceIds.pane })).ok).toBe(true);
    await settle();
    expect(marks()).toEqual([]);
  });
});

describe('Scene\'s other row "PAE"', () => {
  const scene = () => el!.querySelector('[data-msui-view="core.tab.scene"]') as HTMLElement;
  const rowOf = (key: string) =>
    scene().querySelector(`[data-scene-key="${key}"]`)?.closest<HTMLElement>('[role="treeitem"]') ?? undefined;
  const paeRow = () => rowOf(`${structures()[0]}/place:${PaePlaceIds.row}`);
  const inspector = () => scene().querySelector('[data-scene-inspector]') as HTMLElement;
  const primary = () =>
    buttons(inspector()).find((b) => /Fetch PAE|Open the PAE plot/.test(b.textContent ?? '')) as HTMLButtonElement;

  async function sceneOf(cif: string, assets: AssetManagerProvider, security?: object) {
    await open([cif], assets, security);
    await viewer!.run('view.open', { view: 'scene' });
    await settle();
    await settle();
  }
  const compactOf = () => scene().querySelector<HTMLElement>(`[data-struct-other-compact="${PaePlaceIds.row}"]`);
  /** The PAE pane opened in the panel's place (viewer › Layout): Scene shown again. */
  async function showScene() {
    await viewer!.run('view.open', { view: 'scene' });
    await settle();
  }
  /** Picks the row: the stub's pick loads both parts (its first use); the stub stays picked, the loaded row over it. */
  async function pick() {
    await click(paeRow());
    expect(await plugin!.extensions.load('model-archive')).toEqual({ ok: true });
    await settle();
  }

  it('the stub row, then "Not loaded · AlphaFold DB", Fetch PAE (AlphaFold DB) fetches and opens; then "Open the PAE plot"', async () => {
    await sceneOf(withoutScore(afdbCif()), recordingAssets(afdbAnswers(residuesOf())));
    expect(paeRow()!.textContent).toContain('PAE');
    expect(paeRow()!.textContent).toContain('Loads when opened');
    expect(state()).toBe('stub');
    await pick();
    expect(paeRow()!.textContent).toContain('Not loaded · AlphaFold DB');
    expect(button(paeRow()!, 'Open the PAE plot')).toBeTruthy();
    expect(primary().textContent).toContain('Fetch PAE (AlphaFold DB)');
    await click(primary());
    await plugin!.settle();
    await settle();
    await showScene();
    expect(paeRow()!.textContent).toContain('6 residues · 1 chain');
    expect(viewer!.panes.value).toContain(PaePlaceIds.pane);
    expect(primary().textContent).toContain('Open the PAE plot');
  });

  it('the compact body under the row (viewer › Scene › Other rows): the action alone, the source once on the row; refused, disabled with the reason', async () => {
    await sceneOf(withoutScore(afdbCif()), recordingAssets(afdbAnswers(residuesOf())));
    await pick();
    const compact = () => scene().querySelector<HTMLElement>(`[data-struct-other-compact="${PaePlaceIds.row}"]`)!;
    // the row keeps its icon (it does not open); its compact body is under it
    expect(paeRow()!.getAttribute('aria-expanded')).toBeNull();
    expect(paeRow()!.textContent).toContain('Not loaded · AlphaFold DB');
    expect(compact().textContent?.trim()).toBe('Fetch PAE');
    // another row picked (the structure's), so the press below shows whether it picks
    await click(scene().querySelector<HTMLElement>(`[data-scene-key="${structures()[0]}"]`));
    // its Open's press is its own: the row is not picked by it
    await click(button(compact(), 'Fetch PAE'));
    await plugin!.settle();
    await settle();
    await showScene();
    expect(paeRow()!.getAttribute('aria-selected')).toBe('false');
    expect(paeRow()!.textContent).toContain('6 residues · 1 chain');
    expect(compact().textContent?.trim()).toBe('Open the PAE plot');
    expect(viewer!.panes.value).toContain(PaePlaceIds.pane);
    expect(button(compact(), 'Open the PAE plot')).toBeTruthy();
  });

  it("the compact body's Open, refused: disabled with the reason as its tip", async () => {
    const listed = embeddedSecurityDefaults({ hosts: ['example.org'] });
    await sceneOf(afdbCif(), recordingAssets(afdbAnswers(residuesOf())), {
      host: 'embedded',
      embedded: { ...embeddedSecurityDefaults(), person: listed.file },
    });
    await pick();
    const compact = scene().querySelector<HTMLElement>(`[data-struct-other-compact="${PaePlaceIds.row}"]`)!;
    const open = buttons(compact).find((b) => /Fetch PAE/.test(b.textContent ?? ''))!;
    expect(compact.textContent?.trim()).toBe('Fetch PAE');
    expect(open.disabled).toBe(true);
    expect(open.getAttribute('data-tip')).toContain('alphafold.ebi.ac.uk');
  });

  it('1TQN: no PAE row', async () => {
    await sceneOf(
      afdbCif().replace(/AF-P69905-F1/g, '1TQN'),
      recordingAssets(() => undefined),
    );
    expect(paeRow()).toBeUndefined();
  });

  it('a model the stub may offer but the loaded part finds without a PAE: the row stays, muted, its reason its description (ui tree §4)', async () => {
    // an id the coarse test takes for AlphaFold DB's (AF-…-F1) and the exact one does not
    await sceneOf(
      afdbCif().replace(/AF-P69905-F1/g, 'AF-AB-CD-F1'),
      recordingAssets(() => undefined),
    );
    expect(paeRow()).toBeTruthy();
    await pick();
    const row = paeRow()!;
    expect(row).toBeTruthy();
    expect(row.textContent).toContain('Not available: This model has no PAE');
    expect(compactOf()).toBeNull();
    expect(buttons(row).find((b) => b.getAttribute('aria-label') === 'Open the PAE plot')!.disabled).toBe(true);
    expect(viewer!.status.log.entries.value.filter((e) => e.text.includes('has no PAE'))).toHaveLength(1);
  });

  it('a refused read: Open and the primary action disabled, the reason their tip', async () => {
    const listed = embeddedSecurityDefaults({ hosts: ['example.org'] });
    await sceneOf(afdbCif(), recordingAssets(afdbAnswers(residuesOf())), {
      host: 'embedded',
      embedded: { ...embeddedSecurityDefaults(), person: listed.file },
    });
    await pick();
    const openButton = buttons(paeRow()!).find((b) => b.getAttribute('aria-label') === 'Open the PAE plot')!;
    expect(openButton.disabled).toBe(true);
    expect(openButton.getAttribute('data-tip')).toContain('alphafold.ebi.ac.uk');
    expect(primary().getAttribute('aria-disabled') === 'true' || primary().disabled).toBe(true);
    expect(inspector().textContent).toContain('alphafold.ebi.ac.uk');
  });

  it('the inspector has one action: the body explains (the host; the failure; then the highest error), the primary acts', async () => {
    await sceneOf(
      afdbCif(),
      recordingAssets(() => undefined),
    );
    await pick();
    const body = () => inspector().querySelector<HTMLElement>('[data-model-archive-pae]')!;
    // before: no button in the body, the host named; the primary is the one fetch
    expect(buttons(body())).toEqual([]);
    expect(body().textContent).toContain('AlphaFold DB (alphafold.ebi.ac.uk)');
    expect(buttons(inspector()).filter((b) => /Fetch/.test(b.textContent ?? ''))).toHaveLength(1);
    await click(primary());
    await plugin!.settle();
    await settle();
    expect(body().textContent).toContain('Could not fetch the PAE of AF-P69905-F1: AlphaFold DB did not answer.');
    expect(buttons(body())).toEqual([]);
    expect(paeRow()!.textContent).toContain('AlphaFold DB failed');
  });

  it("after the fetch the body says what the row's line does not: the highest error", async () => {
    await sceneOf(afdbCif(), recordingAssets(afdbAnswers(residuesOf())));
    await pick();
    await click(primary());
    await plugin!.settle();
    await settle();
    await showScene();
    const text = inspector().querySelector<HTMLElement>('[data-model-archive-pae]')!.textContent ?? '';
    expect(text).toContain('Expected position errors up to 6.0 Å.');
    expect(text).not.toContain('6 residues · 1 chain');
  });
});
