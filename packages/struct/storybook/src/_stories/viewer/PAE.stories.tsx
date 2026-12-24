/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Model Archive's places (the extension's `_spec`, Viewer part), over the real plugin with both parts lazy as the app
// composes them: an AlphaFold DB model made in code (two chains, its pLDDT in four bands) and AlphaFold DB a stand-in
// in the asset manager answering in the service's shape (the API's listing and the PAE JSON; a failure; never): no
// network. The stage pane "Predicted aligned error" docked and floating (420 × 420), beside a second pane, at phone
// width; its states (the offer, busy, failed, a box); the Scene other row; the band's confidence track.

import { State } from '@molstar/core/reactive';
import { Task } from '@molstar/core/task';
import { Asset, type AssetManager } from '@molstar/core/util/assets';
import type { DataType } from '@molstar/core/util/data-source';
import { ConfidenceTrackId } from '@molstar/model-archive-extension/struct-plugin';
import { PaePlaceIds } from '@molstar/model-archive-extension/struct-viewer';
import type { StructPlugin } from '@molstar/struct-plugin';
import {
  createStructViewer,
  DefaultStructViewerSpec,
  domCanvasHost,
  type StagePanePart,
  type StructViewer,
} from '@molstar/struct-viewer';
import { domView, onCleanup, Show } from '@molstar/ui/dom';
import { ViewEmpty } from '@molstar/ui/components/view/blocks';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { ExtensionEntries } from '../support/extension-entries.js';
import { DesignNotes, mock } from '../support/mock-frame.js';
import { createRealPlugin, type RealPlugin, ServedFixtureAssets } from '../support/real-plugin.js';
import { RealRanStrip } from '../support/real-stage.js';
import { viewerHostStyle } from '../support/viewer-host.js';

const meta: Meta = { title: 'Viewer/Extensions/PAE', parameters: { layout: 'fullscreen' } };
export default meta;

const Accession = 'P69905';
const Id = `AF-${Accession}-F1`;
const Chains: readonly [string, number][] = [
  ['A', 48],
  ['B', 36],
];
const plddtAt = (k: number) => [95, 82, 64, 42][Math.floor(k / 9) % 4];

/** An AlphaFold DB model in a few atoms: a CA a residue along a helix, its pLDDT as ModelCIF's local metric. */
function afdbCif(): string {
  const atoms: string[] = [];
  const local: string[] = [];
  let n = 0;
  for (const [chain, count] of Chains) {
    for (let r = 1; r <= count; r++) {
      n++;
      const t = n * 1.7;
      const [x, y, z] = [Math.cos(t) * 2.3, Math.sin(t) * 2.3, n * 1.5 - 60].map((v) => v.toFixed(3));
      atoms.push(`ATOM ${n} C CA . ALA ${chain} 1 ${r} ? ${x} ${y} ${z} 1 ${plddtAt(n - 1)} ${r} ${chain} 1`);
      local.push(`${n} 1 ${chain} ${r} ALA 2 ${plddtAt(n - 1)}`);
    }
  }
  return [
    `data_${Id}`,
    `_entry.id ${Id}`,
    'loop_',
    '_entity.id',
    '_entity.type',
    '1 polymer',
    'loop_',
    ...['id', 'name', 'type', 'mode', 'software_group_id'].map((f) => `_ma_qa_metric.${f}`),
    '1 pLDDT pLDDT global .',
    '2 pLDDT pLDDT local .',
    'loop_',
    ...['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_alt_id', 'label_comp_id', 'label_asym_id']
      .concat(['label_entity_id', 'label_seq_id', 'pdbx_PDB_ins_code', 'Cartn_x', 'Cartn_y', 'Cartn_z'])
      .concat(['occupancy', 'B_iso_or_equiv', 'auth_seq_id', 'auth_asym_id', 'pdbx_PDB_model_num'])
      .map((f) => `_atom_site.${f}`),
    ...atoms,
    'loop_',
    ...['ordinal_id', 'model_id', 'label_asym_id', 'label_seq_id', 'label_comp_id', 'metric_id', 'metric_value'].map(
      (f) => `_ma_qa_metric_local.${f}`,
    ),
    ...local,
    '',
  ].join('\n');
}

const size = Chains.reduce((s, [, c]) => s + c, 0);
const ApiUrl = `https://alphafold.ebi.ac.uk/api/prediction/${Accession}`;
const PaeUrl = `https://alphafold.ebi.ac.uk/files/${Id}-predicted_aligned_error_v6.json`;
/** A PAE with structure: low within a chain's confident part, high across the chains and in the floppy tails. */
function paeJson(): string {
  const chainOf = (k: number) => (k < Chains[0][1] ? 0 : 1);
  const rows = Array.from({ length: size }, (_, i) =>
    Array.from({ length: size }, (_, j) => {
      const same = chainOf(i) === chainOf(j);
      const floppy = plddtAt(i) < 50 || plddtAt(j) < 50;
      return Math.min(31.75, (same ? 1 + Math.abs(i - j) * 0.12 : 18) + (floppy ? 12 : 0));
    }),
  );
  return JSON.stringify([{ predicted_aligned_error: rows, max_predicted_aligned_error: 31.75 }]);
}

/** How the stand-in AlphaFold DB answers: the listing and the PAE, a failure, or never (busy). */
type Service = 'answers' | 'fails' | 'never';

function afdbAssets(service: Service) {
  class AfdbAssets extends ServedFixtureAssets {
    override resolve<T extends DataType>(
      asset: Asset,
      type: T,
      options?: boolean | AssetManager.ResolveOptions,
    ): Task<Asset.Wrapper<T>> {
      if (!Asset.isUrl(asset) || !asset.url.startsWith('https://alphafold.ebi.ac.uk/'))
        return super.resolve(asset, type, options);
      const url = asset.url;
      return Task.create(`Read ${url}`, async (rt) => {
        if (service === 'never') await new Promise(() => {});
        if (service === 'fails') throw new Error('503 Service Unavailable');
        const body =
          url === ApiUrl
            ? JSON.stringify([{ entryId: Id, paeDocUrl: PaeUrl, latestVersion: 6 }])
            : url === PaeUrl
              ? paeJson()
              : undefined;
        if (body === undefined) throw new Error(`Not served: ${url}`);
        return super.resolve(Asset.File(new File([body], 'answer.json')), type, options).runInContext(rt);
      });
    }
  }
  return () => ({ manager: new AfdbAssets() });
}

/** A second stage pane beside the PAE's (the tab strip from two). */
const OtherPane: StagePanePart = {
  place: 'stage-pane',
  id: 'story.pane.other',
  label: 'Another plot',
  icon: 'layout-grid',
  view: domView(() => <ViewEmpty>Another plot</ViewEmpty>),
};

interface Options {
  readonly service?: Service;
  /**
   * What the person did: `row` (Scene's Other group, the row picked), `offer` (the pane opened alone, before a fetch),
   * `plot` (the pane through `pae.show`), `box` (then a box grown by the keys), `band` (the band's confidence track).
   */
  readonly step: 'row' | 'offer' | 'plot' | 'box' | 'band' | 'band-auto';
  readonly floating?: boolean;
  readonly twoPanes?: boolean;
  readonly width?: string;
  readonly height?: string;
}

const frame = () => new Promise<void>((done) => requestAnimationFrame(() => done()));

async function walk(plugin: StructPlugin, viewer: StructViewer, host: HTMLElement, options: Options) {
  // frames, never timers: each step drawn before the next
  const tick = async () => {
    await plugin.settle();
    await frame();
    await frame();
  };
  await tick();
  const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')?.id;
  if (options.step === 'band') {
    await viewer.run('sequence.set-tracks', { tracks: ['ruler', 'letters', ConfidenceTrackId] });
    return tick();
  }
  // the band as the model loaded it: the confidence track shown by default (its `auto`), the part loaded lazily
  if (options.step === 'band-auto') return tick();
  if (options.step === 'row') {
    await viewer.run('view.open', { view: 'scene' });
    const rowOf = (key: string) =>
      host.querySelector(`[data-scene-key="${key}"]`)?.closest<HTMLElement>('[role="treeitem"]') ?? undefined;
    for (let i = 0; i < 60 && !rowOf(`${structure}/other`); i++) await frame();
    const group = rowOf(`${structure}/other`);
    if (group?.getAttribute('aria-expanded') === 'false')
      group.querySelector<HTMLElement>('[data-tree-toggle]')?.click();
    const row = () => rowOf(`${structure}/place:${PaePlaceIds.row}`);
    for (let i = 0; i < 60 && !row(); i++) await frame();
    row()?.click();
    return tick();
  }
  if (options.twoPanes) await viewer.run('view.open', { view: OtherPane.id });
  if (options.step === 'offer') await viewer.run('view.open', { view: PaePlaceIds.pane });
  else void viewer.run('pae.show', {});
  await tick();
  if (options.floating) await viewer.run('view.pop-out', { pane: PaePlaceIds.pane });
  await tick();
  if (options.service === 'fails') {
    // the offer's Fetch pressed: the failure in the pane, the offer kept
    const fetch = () =>
      [...host.querySelectorAll<HTMLButtonElement>('[data-model-archive-pane] button')].find((b) =>
        b.textContent?.includes('Fetch PAE'),
      );
    for (let i = 0; i < 60 && !fetch(); i++) await frame();
    fetch()?.click();
    await tick();
  }
  if (options.step !== 'box') return;
  const plot = () => host.querySelector<HTMLElement>('[data-pae-plot]');
  for (let i = 0; i < 60 && !plot(); i++) await frame();
  const key = (k: string, shiftKey = false) =>
    plot()?.dispatchEvent(new KeyboardEvent('keydown', { key: k, shiftKey, bubbles: true }));
  for (let k = 0; k < 10; k++) key('ArrowRight');
  for (let k = 0; k < 24; k++) key('ArrowDown', true);
  for (let k = 0; k < 30; k++) key('ArrowRight', true);
  await tick();
}

function story(options: Options, notes: readonly string[]): StoryObj {
  return {
    render: () =>
      mock(() => {
        const real = new State<RealPlugin | undefined>(undefined);
        let viewer: StructViewer | undefined;
        let made: RealPlugin | undefined;
        let gone = false;
        onCleanup(() => {
          gone = true;
          void viewer?.dispose().then(() => made?.dispose());
          if (!viewer) void made?.dispose();
        });
        const host = (<div data-real="model-archive" style={viewerHostStyle(options)} />) as HTMLElement;
        queueMicrotask(async () => {
          const r = await createRealPlugin({
            assets: afdbAssets(options.service ?? 'answers'),
            spec: (base) => ({
              ...base,
              extensions: [...(base.extensions ?? []), ExtensionEntries.modelArchive.plugin],
            }),
          });
          if (gone) return void r.dispose();
          made = r;
          const base = DefaultStructViewerSpec();
          const spec = {
            ...base,
            places: [...base.places, ...(options.twoPanes ? [OtherPane] : [])],
            extensions: [ExtensionEntries.modelArchive.viewer],
            stagePane: { ...base.stagePane, floating: { width: 420, height: 420, inset: 12 } },
          };
          viewer = await createStructViewer(r.plugin, host, spec, { canvasHost: domCanvasHost });
          if (gone) return void viewer.dispose().then(() => r.dispose());
          real.set(r);
          await r.plugin.api.data.loadData({ data: afdbCif(), format: 'mmcif' }, { origin: 'host' });
          await r.plugin.settle();
          if (!options.step.startsWith('band')) await viewer.run('sequence.show', { structure: null });
          await walk(r.plugin, viewer, host, options);
        });
        return (
          <div style="display: grid; align-content: start;">
            {host}
            <Show when={real}>{(r) => <RealRanStrip real={r} />}</Show>
            <DesignNotes notes={notes} />
          </div>
        );
      }),
  };
}

const pane = [
  'check: the pane "Predicted aligned error" in the panel\'s place; no structure picker (one structure); the toolbar button (the PAE glyph) pressed.',
];

/** Docked: the plot with its axes by chain letter, chain bands, the pLDDT strips, the ticked scale. */
export const Docked = story({ step: 'plot' }, [
  ...pane,
  'check: the heat map with its diagonal, A and B bands on both axes, numbers every 20 with a longer tick at each chain start; the strips in four bands; the scale 0–30 Å with its ticks and the pLDDT toggle pressed; the pair line under the scale.',
]);

/** Floating at 420 × 420: the plot about 170 px, the rest scrolls. */
export const Floating = story({ step: 'plot', floating: true }, [
  'check: the pane floats over the canvas at 420 × 420, inside the stage; the plot about 170 px wide, the scale and the line below it reached by scrolling.',
]);

/** Beside a second pane: the tab strip. */
export const TwoPanes = story({ step: 'plot', twoPanes: true }, [
  'check: the panel\'s place shows the tab strip "Another plot" | "Predicted aligned error", the PAE showing.',
]);

/** A box grown by the keys: its two tones, its handles, its summary under the scale with ✕ and Select. */
export const Box = story({ step: 'box' }, [
  ...pane,
  'check: the box outlined yellow with eight handles, its aligned range yellow and scored range orange on the diagonal; under the scale "Aligned A 1–25", "Scored A 10–40", the mean error, Select and ✕; nothing above the plot moved.',
]);

/** Opened alone, before a fetch: the offer. */
export const Offer = story({ step: 'offer' }, [
  'check: the pane says the PAE is in AlphaFold DB, with "Fetch PAE (AlphaFold DB)".',
]);

/** Fetching: the service never answers here. */
export const Fetching = story({ step: 'plot', service: 'never' }, [
  'check: "Fetching the PAE from AlphaFold DB…" with a spinner.',
]);

/** The service failing: the failure naming it, with Retry (EC-223). */
export const Failed = story({ step: 'offer', service: 'fails' }, [
  'check: after Fetch the danger line "Could not fetch the PAE of AF-P69905-F1: AlphaFold DB did not answer." with Retry.',
]);

/** Scene's Other group: the row "PAE" picked. */
export const Row = story({ step: 'row' }, [
  'check: Other, opened: "PAE" with its line "Not loaded · AlphaFold DB" and Open (panel-right); the inspector\'s primary action "Fetch PAE (AlphaFold DB)".',
  'check: nothing under the row (a tree row is data): the row keeps its icon (no chevron), the next row at its level or above; Open on the row, a double-click and the inspector open the plot.',
]);

/** The band's confidence track under the letters. */
export const BandTrack = story({ step: 'band' }, [
  'check: the band shows the ruler, the letters and "Confidence" under them, each residue in its pLDDT band\'s color (dark blue, light blue, yellow, orange).',
]);

/** The band as an AlphaFold model loads: the confidence track shown by default, drawn once its part loads. */
export const BandTrackDefault = story({ step: 'band-auto' }, [
  'check: with no track asked, the band shows the ruler, the letters, the secondary structure and "Confidence" with each residue drawn in its pLDDT band\'s color: the row is never empty.',
]);

/** Narrow: the sheet. */
export const Narrow = story({ step: 'box', width: '380px', height: '720px' }, [
  'check: at 380 px the pane is the sheet over the canvas, the plot fits its width, the summary and its buttons fit, nothing overflows.',
]);
