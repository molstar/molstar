/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Assembly symmetry's Scene other row (the extension's `_spec`, Viewer part), over the real plugin with both parts
// lazy as the app composes them: 4HHB's assembly in a few atoms (hemoglobin's four chains) in each state of the row.
// RCSB PDB is a stand-in in the asset manager answering in the service's shape (C2 and D2 with a C1, only C1, a
// failure, never): no network.

import { State } from '@molstar/core/reactive';
import { Task } from '@molstar/core/task';
import { Asset, type AssetManager } from '@molstar/core/util/assets';
import type { DataType } from '@molstar/core/util/data-source';
import { AssemblySymmetry } from '@molstar/assembly-symmetry-extension/struct-plugin';
import { AssemblySymmetryViews } from '@molstar/assembly-symmetry-extension/struct-viewer';
import type { StructPlugin } from '@molstar/struct-plugin';
import { createStructViewer, DefaultStructViewerSpec, domCanvasHost, type StructViewer } from '@molstar/struct-viewer';
import { onCleanup, Show } from '@molstar/ui/dom';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { DesignNotes, mock } from '../support/mock-frame.js';
import { createRealPlugin, type RealPlugin, ServedFixtureAssets } from '../support/real-plugin.js';
import { RealRanStrip } from '../support/real-stage.js';
import { hostFrame, viewerHostStyle } from './Viewer.stories.js';

const meta: Meta = { title: 'Viewer/Extensions/Assembly symmetry', parameters: { layout: 'fullscreen' } };
export default meta;

const RcsbGraphQl = 'https://data.rcsb.org/graphql';
const member = (asym: string) => ({ asym_id: asym, pdbx_struct_oper_list_ids: ['1'] });
/** 4HHB's assembly 1 in a few atoms: alpha A, C and beta B, D along a C2 axis (z). */
function hemoglobinCif(): string {
  const chains: [string, number, number, number][] = [
    ['A', 1, 10, 0],
    ['B', 2, 0, 10],
    ['C', 1, -10, 0],
    ['D', 2, 0, -10],
  ];
  const atoms = chains.flatMap(([asym, entity, x, y], c) =>
    [0, 1, 2].map(
      (r) =>
        `ATOM ${c * 3 + r + 1} C CA ALA ${asym} ${entity} ${r + 1} ${x + Math.cos(r) * 2} ${y + Math.sin(r) * 2} ${r * 1.5 - 4} ${asym} ${r + 1} 1`,
    ),
  );
  return [
    'data_4HHB',
    '_entry.id 4HHB',
    'loop_',
    '_entity.id',
    '_entity.type',
    '_entity.pdbx_description',
    "1 polymer 'Hemoglobin (deoxy) (alpha chain)'",
    "2 polymer 'Hemoglobin (deoxy) (beta chain)'",
    '_pdbx_struct_assembly.id 1',
    '_pdbx_struct_assembly.details author_and_software_defined_assembly',
    '_pdbx_struct_assembly_gen.assembly_id 1',
    '_pdbx_struct_assembly_gen.oper_expression 1',
    '_pdbx_struct_assembly_gen.asym_id_list A,B,C,D',
    '_pdbx_struct_oper_list.id 1',
    "_pdbx_struct_oper_list.type 'identity operation'",
    ...['1_1 1', '1_2 0', '1_3 0', '2_1 0', '2_2 1', '2_3 0', '3_1 0', '3_2 0', '3_3 1'].map(
      (m) => `_pdbx_struct_oper_list.matrix[${m[0]}][${m[2]}] ${m.slice(4)}`,
    ),
    ...[1, 2, 3].map((k) => `_pdbx_struct_oper_list.vector[${k}] 0`),
    'loop_',
    ...['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_comp_id', 'label_asym_id', 'label_entity_id']
      .concat(['label_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'auth_asym_id', 'auth_seq_id', 'pdbx_PDB_model_num'])
      .map((c) => `_atom_site.${c}`),
    ...atoms,
    '',
  ].join('\n');
}

/** What data.rcsb.org answers for 4HHB's assembly 1 (its shape): a global C2, a pseudo D2, a local C1. */
const Hemoglobin = [
  {
    kind: 'Global Symmetry',
    oligomeric_state: 'Hetero 4-mer',
    stoichiometry: ['A2', 'B2'],
    symbol: 'C2',
    type: 'Cyclic',
    clusters: [
      { avg_rmsd: 0.3, members: [member('A'), member('C')] },
      { avg_rmsd: 0.3, members: [member('B'), member('D')] },
    ],
    rotation_axes: [{ order: 2, start: [0, 0, -12], end: [0, 0, 12] }],
  },
  {
    kind: 'Pseudo Symmetry',
    oligomeric_state: 'Homo 4-mer',
    stoichiometry: ['A4'],
    symbol: 'D2',
    type: 'Dihedral',
    clusters: [{ avg_rmsd: 1.2, members: [member('A'), member('B'), member('C'), member('D')] }],
    rotation_axes: [
      { order: 2, start: [0, 0, -12], end: [0, 0, 12] },
      { order: 2, start: [-12, 0, 0], end: [12, 0, 0] },
      { order: 2, start: [0, -12, 0], end: [0, 12, 0] },
    ],
  },
  {
    kind: 'Local Symmetry',
    oligomeric_state: 'Monomer',
    stoichiometry: ['A'],
    symbol: 'C1',
    type: 'Asymmetric',
    clusters: [{ members: [member('A')] }],
  },
];
const OnlyC1 = [Hemoglobin[2]];

/** How the stand-in RCSB PDB answers: the symmetries, only C1, a failure, or never (busy). */
type Service = 'answers' | 'c1' | 'fails' | 'never';

/** The stories' served fixtures, and RCSB PDB's GraphQL answered as `service` says. */
function symmetryAssets(service: Service) {
  class SymmetryAssets extends ServedFixtureAssets {
    override resolve<T extends DataType>(
      asset: Asset,
      type: T,
      options?: boolean | AssetManager.ResolveOptions,
    ): Task<Asset.Wrapper<T>> {
      if (!Asset.isUrl(asset) || asset.url !== RcsbGraphQl) return super.resolve(asset, type, options);
      return Task.create(`Read ${asset.url}`, async (rt) => {
        if (service === 'never') await new Promise(() => {});
        if (service === 'fails') throw new Error('503 Service Unavailable');
        const body = JSON.stringify({
          data: { assembly: { rcsb_struct_symmetry: service === 'c1' ? OnlyC1 : Hemoglobin } },
        });
        return super.resolve(Asset.File(new File([body], 'graphql')), type, options).runInContext(rt);
      });
    }
  }
  return () => ({ manager: new SymmetryAssets() });
}

interface Options {
  readonly service?: Service;
  /**
   * How far the person went: `row` (the stub's row, nothing loaded), `picked` (its body: the hint), `fetched` (Fetch
   * pressed), `shown` (then the eye and Color by cluster).
   */
  readonly step: 'row' | 'picked' | 'fetched' | 'shown';
  readonly width?: string;
  readonly height?: string;
}

const frame = () => new Promise<void>((done) => requestAnimationFrame(() => done()));

/** The structure's Other group opened, the row picked, then Fetch, the eye, Color by cluster. */
async function walk(plugin: StructPlugin, host: HTMLElement, step: Options['step']) {
  // frames, never timers: the layout check's settle sees each step's command before it measures
  const tick = async () => {
    await plugin.settle();
    await frame();
    await frame();
  };
  await tick();
  const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')?.id;
  const rowOf = (key: string) =>
    host.querySelector(`[data-scene-key="${key}"]`)?.closest<HTMLElement>('[role="treeitem"]') ?? undefined;
  const row = () => rowOf(`${structure}/place:assembly-symmetry.row.symmetry`);
  // the tree draws in a frame of its own: the group's row waited for
  for (let i = 0; i < 60 && !rowOf(`${structure}/other`); i++) await frame();
  const group = rowOf(`${structure}/other`);
  if (group?.getAttribute('aria-expanded') === 'false') group.querySelector<HTMLElement>('[data-tree-toggle]')?.click();
  for (let i = 0; i < 60 && !row(); i++) await frame();
  if (step === 'row') return;
  row()?.click();
  await tick();
  if (step === 'picked') return;
  const body = () => host.querySelector('[data-assembly-symmetry]');
  const fetch = () =>
    [...(body()?.querySelectorAll<HTMLButtonElement>('button') ?? [])].find((b) => b.textContent?.trim() === 'Fetch');
  for (let i = 0; i < 60 && !fetch(); i++) await frame();
  fetch()?.click();
  await tick();
  if (step === 'fetched') return;
  await plugin.settle();
  row()?.querySelector<HTMLButtonElement>('button[aria-label="Show or hide Assembly symmetry"]')?.click();
  await plugin.settle();
  const color = () => body()?.querySelector<HTMLButtonElement>('[role="switch"][aria-label="Color by cluster"]');
  for (let i = 0; i < 60 && !color(); i++) await frame();
  color()?.click();
  await plugin.settle();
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
        const host = (
          <div data-real="assembly-symmetry" data-layout-frame={hostFrame(options)} style={viewerHostStyle(options)} />
        ) as HTMLElement;
        queueMicrotask(async () => {
          const r = await createRealPlugin({
            assets: symmetryAssets(options.service ?? 'answers'),
            spec: (base) => ({ ...base, extensions: [...(base.extensions ?? []), AssemblySymmetry] }),
          });
          if (gone) return void r.dispose();
          made = r;
          const spec = { ...DefaultStructViewerSpec(), extensions: [AssemblySymmetryViews] };
          viewer = await createStructViewer(r.plugin, host, spec, { canvasHost: domCanvasHost });
          if (gone) return void viewer.dispose().then(() => r.dispose());
          real.set(r);
          // past the stub's row, the extension loaded first (as a first use would), so the story's steps are quick
          if (options.step !== 'row') await r.plugin.extensions.load('assembly-symmetry');
          await r.plugin.api.data.loadData({ data: hemoglobinCif(), format: 'mmcif' }, { origin: 'host' });
          await r.plugin.settle();
          // the band hidden: a band of four chains, in Select mode (the layout check's toolbar popup), squeezes Scene's
          // panel past its toolbar: a shell finding of its own, not this row's
          await viewer.run('sequence.show', { structure: null });
          await viewer.run('view.open', { view: 'scene' });
          await walk(r.plugin, host, options.step);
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

const row = [
  'check: Other, opened: "Assembly symmetry" with the axes\' icon, its line muted on the same line, the eye at the end once loaded.',
];

/** The stub's row before anything loads: its label and "Loads when opened". */
export const Row = story({ step: 'row' }, [...row, 'check: the line reads "Loads when opened"; no eye yet.']);

/** Picked: both parts loaded, the hint before the fetch (nothing fetched for the row itself). */
export const Hint = story({ step: 'picked' }, [
  ...row,
  'check: the line "From RCSB PDB"; the inspector\'s fold: "The symmetries come from RCSB PDB: show the axes, or fetch them now." with Fetch.',
]);

/** Fetching: the service never answers here. */
export const Fetching = story({ step: 'fetched', service: 'never' }, [
  ...row,
  'check: the line "Fetching from RCSB PDB…" and the body "Fetching the symmetries from RCSB PDB…".',
]);

/** Fetched: the select (C1 left out) and Color by cluster. */
export const Fetched = story({ step: 'fetched' }, [
  ...row,
  'check: the line "2 symmetries"; the body: Symmetry "C2 · global · A2B2" (its options C2 and D2: the local C1 not listed), Color by cluster off.',
]);

/** The axes shown and the chains colored by cluster. */
export const Shown = story({ step: 'shown' }, [
  ...row,
  'check: the line "C2 axes", the eye on; the C2 axis drawn through the tetramer; Color by cluster on, the alpha chains one color, the beta chains another.',
]);

/** Only C1: the empty answer. */
export const OnlyC1Answer = story({ step: 'fetched', service: 'c1' }, [
  ...row,
  'check: the line "C1 only"; the body "RCSB PDB lists no symmetry but C1".',
]);

/** The service failing: the error naming it, with Retry (EC-223). */
export const Failed = story({ step: 'fetched', service: 'fails' }, [
  ...row,
  'check: the line "RCSB PDB failed"; the body in the danger color: "Could not get the symmetry of "4HHB" from RCSB PDB: …" with Retry.',
]);

/** Narrow: the sheet. */
export const Narrow = story({ step: 'shown', width: '380px', height: '720px' }, [
  ...row,
  "check: at 380 px the row and the inspector fit, the select and the switch on the form's columns, nothing overflows.",
]);
