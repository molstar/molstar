// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { lineText, type StructPlugin } from '@molstar/struct-plugin';
import { hemeCif, recordingAssets, testStructPlugin } from '@molstar/struct-plugin/testing';
import { createStructViewer, type StructViewer } from '@molstar/struct-viewer';
import { loadSequenceBand } from '@molstar/struct-viewer/testing';
import { flush } from '@molstar/ui/dom';
import { until } from '@molstar/test-harness/wait';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { appPluginSpec, appViewerParts } from '../compose.js';

// The extensions' sequence tracks in the app's composition (plugin › Sequence › Tracks), each at one residue: the band's
// lens, a pin of it, the hover label while the band is pointed at and the label of the same residue hovered in 3D say
// one thing. Small files with the extension's own data, the services' answers recorded.

const example = (name: string) => readFileSync(resolve(process.cwd(), 'data/examples', name), 'utf8');
/** The heme fixture as a PDB entry: its methionine (author 23) is the band's first residue. */
const Entry = hemeCif().replace(/HEME/g, '1TQN');

const Quality = {
  '1tqn': {
    molecules: [
      {
        entity_id: 1,
        chains: [
          {
            struct_asym_id: 'A',
            models: [
              {
                model_id: 1,
                residues: [
                  { author_residue_number: 23, author_insertion_code: '', outlier_types: ['clashes', 'rama'] },
                ],
              },
            ],
          },
        ],
      },
    ],
  },
};
const Validation = `<?xml version="1.0" encoding="UTF-8"?>
<wwPDB-validation-information>
  <Entry pdbid="1tqn"/>
  <ModelledSubgroup model="1" chain="A" resname="MET" resnum="23" icode=" " altcode=" " seq="M" rota="OUTLIER"/>
</wwPDB-validation-information>`;
const Charges = `loop_
_sb_ncbr_partial_atomic_charges_meta.id
_sb_ncbr_partial_atomic_charges_meta.type
_sb_ncbr_partial_atomic_charges_meta.method
1 'empirical' 'EEM'
loop_
_sb_ncbr_partial_atomic_charges.type_id
_sb_ncbr_partial_atomic_charges.atom_id
_sb_ncbr_partial_atomic_charges.charge
1 1 -0.4
1 2 0.1
1 3 0.55
`;
const Confidence = `loop_
_ma_qa_metric.id
_ma_qa_metric.name
_ma_qa_metric.type
_ma_qa_metric.mode
_ma_qa_metric.software_group_id
2 pLDDT pLDDT local .
loop_
_ma_qa_metric_local.ordinal_id
_ma_qa_metric_local.model_id
_ma_qa_metric_local.label_asym_id
_ma_qa_metric_local.label_seq_id
_ma_qa_metric_local.label_comp_id
_ma_qa_metric_local.metric_id
_ma_qa_metric_local.metric_value
1 1 A 1 MET 2 92.3
`;

interface Case {
  readonly track: string;
  readonly cif: () => string;
  /** The residue read (0-based). */
  readonly at?: number;
  /** Run first (a membrane placed). */
  readonly first?: string;
  /** Its address, and how the lens names it. */
  readonly address: string;
  readonly residue: readonly [string, string];
  /** What the lens says, its muted note after it. */
  readonly cell: string;
  /** The label's line; undefined: the extension has none (its `_spec`), so nothing in the label may speak of it. */
  readonly line: string | undefined;
}
const Cases: Record<string, Case> = {
  PDBe: {
    track: 'pdbe.issues',
    cif: () => Entry,
    address: 'A:23',
    residue: ['23 · author · 1 sequence', 'MET · hydrophobic'],
    cell: 'clashes, rama',
    line: 'Validation: clashes, rama',
  },
  RCSB: {
    track: 'rcsb.geometry',
    cif: () => Entry,
    address: 'A:23',
    residue: ['23 · author · 1 sequence', 'MET · hydrophobic'],
    cell: 'rotamer-outlier',
    line: 'Geometry Quality (1 Residue): rotamer-outlier',
  },
  'SB NCBR': {
    track: 'sb-ncbr.charge',
    cif: () => `${Entry}${Charges}`,
    address: 'A:23',
    residue: ['23 · author · 1 sequence', 'MET · hydrophobic'],
    cell: '0.2500',
    line: 'Residue charge: 0.2500',
  },
  DNATCO: {
    track: 'dnatco.ntc',
    cif: () => example('1bna_confal_pyramids.cif'),
    at: 1,
    address: 'A:2',
    residue: ['2', 'DG · purine'],
    cell: 'BA05 · confal 80',
    line: 'NtC: BA05 (confal 80)',
  },
  'Model Archive': {
    track: 'model-archive.confidence',
    cif: () => `${Entry}${Confidence}`,
    address: 'A:23',
    residue: ['23 · author · 1 sequence', 'MET · hydrophobic'],
    cell: '92.3 · very high',
    line: 'pLDDT: 92.3 (Very high)',
  },
  ANVIL: {
    track: 'anvil.membrane',
    cif: () => example('1crn.cif'),
    first: 'anvil.show',
    at: 9,
    address: 'A:10',
    residue: ['10', 'ARG · positive'],
    cell: 'In the membrane',
    line: undefined,
  },
};

let plugin: StructPlugin | undefined;
let viewer: StructViewer | undefined;
let el: HTMLElement | undefined;

beforeEach(() => {
  // a width for the band and its lens: jsdom lays nothing out
  vi.spyOn(Element.prototype, 'clientWidth', 'get').mockReturnValue(600);
  // a context that draws nothing, for the band's canvases and its lenses' (jsdom has none)
  const ctx: object = new Proxy(
    {},
    {
      get: (_t, k) =>
        k === 'measureText' ? () => ({ width: 6, actualBoundingBoxAscent: 8, actualBoundingBoxDescent: 2 }) : () => ctx,
      set: () => true,
    },
  );
  vi.spyOn(HTMLCanvasElement.prototype, 'getContext').mockImplementation(function (this: HTMLCanvasElement) {
    return (this.closest('[data-struct-sequence-band], .seq-lens-view') ? ctx : null) as never;
  });
});
afterEach(async () => {
  await viewer?.dispose();
  await plugin?.dispose();
  el?.remove();
  plugin = viewer = el = undefined;
});

const settle = async () => {
  await viewer!.settle();
  await new Promise((r) => setTimeout(r, 0));
  flush();
};
const run = async (id: string, args: object) => {
  const r = await plugin!.commands.run(id as never, args as never);
  expect(r.ok, r.message).toBe(true);
  await settle();
};
const hoverLabel = () => el!.querySelector('[class*="hover-label-label"]')?.textContent;
/** What each track says in a lens: its words, its muted note after them. */
const says = (lens: Element) =>
  [...lens.querySelectorAll('.seq-lens-value')].map((v) =>
    [...v.querySelectorAll('span')]
      .map((e) => e.textContent)
      .filter(Boolean)
      .join(' · '),
  );
const lines = () => (plugin!.models.hover.current.value?.lines ?? []).map((l) => lineText(l));

describe('a track says one thing in the lens, a pin, the band’s hover label and the 3D label', () => {
  for (const [name, c] of Object.entries(Cases))
    it(name, async () => {
      const spec = appPluginSpec();
      plugin = await testStructPlugin({
        features: spec.features,
        extensions: spec.extensions,
        replace: true,
        assets: recordingAssets((url) =>
          url.includes('/residuewise_outlier_summary/')
            ? JSON.stringify(Quality)
            : url.endsWith('1tqn_validation.xml')
              ? Validation
              : undefined,
        ),
        config: { security: { host: 'app' } as never },
      });
      await loadSequenceBand();
      el = document.body.appendChild(document.createElement('div'));
      viewer = await createStructViewer(plugin, el, appViewerParts());
      await run('data.load-data', { data: c.cif(), format: 'mmcif' });
      const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
      if (c.first) await run(c.first, { structure });
      await run('sequence.set-tracks', { structure, tracks: ['letters', c.track] });
      // always there, not only over letters too small to read (these chains are short)
      await run('sequence.set-lens', { place: 'under' });
      const seq = await plugin.models.sequence.viewer();
      await settle();
      const position = c.at ?? 0;
      const hits = <T>(what: () => T | Promise<T>, expected: T) =>
        until(
          async () => {
            await settle();
            expect(await what()).toEqual(expected);
          },
          { timeout: 2000 },
        );
      const residue = [c.residue[0], c.residue[1], c.cell];
      const line = (all: string[]) => all.slice(3);
      const says3d = c.line === undefined ? [] : [c.line];

      // the band pointed at: its lens, and the hover label, which is the band's card (no card of Seq*'s is mounted)
      const { owner } = seq.behaviors.get('hover') as unknown as { owner: object };
      seq.hover.set({ section: '/views/main/structure', system: '/data/structure/u0', position }, owner);
      const lenses = () => [...document.querySelectorAll('.seq-lens')].map(says);
      await hits(lenses, [residue]);
      const inBand = lines();
      expect(line(inBand)).toEqual(says3d);
      expect(hoverLabel()).toBe(inBand.join(''));

      // a pin keeps it, the band left
      const follower = document.querySelector('.seq-lens')!;
      expect(seq.runCommand('lens.pin')).toBe('');
      seq.hover.clear(owner);
      await hits(() => [...document.querySelectorAll('.seq-lens')].filter((e) => e !== follower).map(says), [residue]);
      expect(lines()).toEqual([]);

      // the same residue pointed at in 3D: the same label
      await run('hover.set', {
        target: { structures: [structure], select: { address: c.address } },
        surface: 'canvas',
      });
      expect(lines()).toEqual(inBand);
    });
});
