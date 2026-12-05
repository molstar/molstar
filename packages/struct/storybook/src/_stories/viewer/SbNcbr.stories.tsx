/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// SB NCBR's Struct* entries (the extension's `_spec`, Viewer part), over the real plugin with both parts lazy as the app
// composes them: Home's "Tunnels" section (ChannelsDB a stand-in in the asset manager answering in the service's shape:
// two reviewed tunnels and a pore, a failure, never; no network) and the inspector's "Charges" for a structure whose
// file carries partial charges (a few residues made in code, two charge sets), with the charges' color theme.

import type { Meta } from '@storybook/web-components-vite';
import { ExtensionEntries } from '../support/extension-entries.js';
import {
  buttonNamed,
  type ExtensionContext,
  extensionStory,
  type ServiceMode,
  standInService,
  waitFor,
} from '../support/extension-story.js';

const meta: Meta = { title: 'Viewer/Extensions/SB NCBR', parameters: { layout: 'fullscreen' } };
export default meta;

const entry = ExtensionEntries.sbNcbr;
const ChannelsDb = 'https://channelsdb2.biodata.ceitec.cz/api';

/** Ten residues along x with two charge sets (the SB NCBR pipeline's categories, 7QPD's shape). */
function chargesCif(): string {
  const atoms: string[] = [];
  const charges: string[] = [];
  let n = 0;
  for (let r = 1; r <= 10; r++) {
    for (const [name, el, dx, dy] of [
      ['N', 'N', 0, 0],
      ['CA', 'C', 1.3, 0.6],
      ['C', 'C', 2.5, -0.2],
      ['O', 'O', 2.7, -1.4],
    ] as const) {
      n++;
      atoms.push(
        `ATOM ${n} ${el} ${name} ALA A 1 ${r} ${(r * 3.8 + dx).toFixed(2)} ${(Math.sin(r * 0.9) * 3 + dy).toFixed(2)} ${(Math.cos(r * 0.9) * 3).toFixed(2)} A ${r} 1`,
      );
      const q = { N: -0.4, CA: 0.1, C: 0.5, O: -0.5 }[name];
      charges.push(
        `1 ${n} ${(q + Math.sin(r) * 0.15).toFixed(3)}`,
        `2 ${n} ${(q * 0.7 + Math.cos(r) * 0.1).toFixed(3)}`,
      );
    }
  }
  return [
    'data_CHRG',
    '_entry.id CHRG',
    'loop_',
    '_entity.id',
    '_entity.type',
    '1 polymer',
    'loop_',
    ...['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_comp_id', 'label_asym_id', 'label_entity_id']
      .concat(['label_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'auth_asym_id', 'auth_seq_id', 'pdbx_PDB_model_num'])
      .map((c) => `_atom_site.${c}`),
    ...atoms,
    'loop_',
    '_sb_ncbr_partial_atomic_charges_meta.id',
    '_sb_ncbr_partial_atomic_charges_meta.type',
    '_sb_ncbr_partial_atomic_charges_meta.method',
    "1 'empirical' 'SQE+qp/Schindler 2021 (CCD_gen)'",
    "2 'empirical' 'EEM/Racek 2016 (ccd2016_npa)'",
    'loop_',
    '_sb_ncbr_partial_atomic_charges.type_id',
    '_sb_ncbr_partial_atomic_charges.atom_id',
    '_sb_ncbr_partial_atomic_charges.charge',
    ...charges,
    '',
  ].join('\n');
}

/** A tunnel's profile: spheres along x from `x0`, radius 1.5 (ChannelsDB's `Profile` rows). */
const profile = (x0: number, n = 8) =>
  Array.from({ length: n }, (_, i) => ({
    Radius: 1.5 + Math.sin(i) * 0.4,
    FreeRadius: 1.3,
    T: i / (n - 1),
    Distance: i * 4,
    X: x0 + i * 4,
    Y: 0,
    Z: 0,
    Charge: 0,
  }));

/** What ChannelsDB answers for an entry (`/channels/pdb/<id>`, its shape). */
function channelsDbAnswer(): string {
  const tunnel = (id: string, type: string, x0: number, y: number) => ({
    Type: type,
    Id: id,
    Cavity: '1',
    Auto: true,
    Properties: {},
    Profile: profile(x0).map((p) => ({ ...p, Y: y })),
    Layers: {},
  });
  return JSON.stringify({
    Channels: {
      ReviewedChannels_MOLE: [tunnel('1', 'Tunnel', 0, 5), tunnel('2', 'Tunnel', 4, -5)],
      TransmembranePores_MOLE: [tunnel('3', 'Pore', 8, 0)],
      CSATunnels_MOLE: [],
    },
  });
}

const service = (mode: ServiceMode) =>
  standInService(mode, (url) => (url.startsWith(`${ChannelsDb}/channels/pdb/`) ? channelsDbAnswer() : undefined), [
    ChannelsDb,
  ]);

type TunnelStep = 'section' | 'loaded';

async function tunnels(c: ExtensionContext, step: TunnelStep) {
  await c.viewer.run('view.open', { view: 'core.tab.home' });
  await c.tick();
  const header = await waitFor(() =>
    [...c.host.querySelectorAll<HTMLElement>('button')].find((b) => b.textContent?.trim() === 'Tunnels'),
  );
  if (header?.getAttribute('aria-expanded') === 'false') header.click();
  await c.tick();
  header?.scrollIntoView({ block: 'nearest' });
  if (step === 'section') return;
  const body = await waitFor(() => c.host.querySelector('[data-sb-ncbr-tunnels]'));
  buttonNamed(body, 'Load Tunnels')?.click();
  await c.tick();
}

const tunnelStory = (step: TunnelStep, mode: ServiceMode, notes: readonly string[], size?: [string, string]) =>
  extensionStory(
    {
      entry,
      assets: service(mode),
      load: { data: chargesCif(), format: 'mmcif' },
      ...(size ? { width: size[0], height: size[1] } : {}),
      steps: (c) => tunnels(c, step),
    },
    notes,
  );

const home = [
  'check: Home, after the downloads: "Tunnels" (v5\'s form: Source PDB, PDB Id(s) "1tqn") and Load Tunnels.',
];

/** Home's Tunnels section: v5's form. */
export const TunnelsSection = tunnelStory('section', 'answers', home);

/** The tunnels read from ChannelsDB and drawn. */
export const TunnelsLoaded = tunnelStory('loaded', 'answers', [
  ...home,
  'check: two tunnels and a pore drawn as tubes of varying width beside the chain; the structure line reads "CHRG · 40 atoms · 3 more"; the ran strip lists sb-ncbr.load-tunnels.',
]);

/** Reading: ChannelsDB never answers here. */
export const TunnelsFetching = tunnelStory('loaded', 'never', [
  ...home,
  'check: the stage\'s status pill "Load tunnels" with a spinner while ChannelsDB is awaited; no tunnel drawn.',
]);

/** ChannelsDB failing: the status pill names it. */
export const TunnelsFailed = tunnelStory('loaded', 'fails', [
  ...home,
  'check: the stage\'s status pill in the danger color: "ChannelsDB has no tunnels for 1tqn: 503 Service Unavailable", with Retry and Show; no tunnel drawn.',
]);

/** The inspector's Charges for a structure with partial charges: the charge set. */
export const Charges = extensionStory(
  {
    entry,
    load: { data: chargesCif(), format: 'mmcif' },
    steps: async (c) => {
      await c.viewer.run('view.open', { view: 'scene' });
      await c.tick();
      const root = await waitFor(() =>
        c.host.querySelector(`[data-scene-key="${c.structure()}"]`)?.closest<HTMLElement>('[role="treeitem"]'),
      );
      root?.click();
      await c.tick();
      await c.plugin.extensions.load('sb-ncbr');
      await c.tick();
      const header = await waitFor(() =>
        [...c.host.querySelectorAll<HTMLElement>('button')].find((b) => b.textContent?.trim() === 'Charges'),
      );
      if (header?.getAttribute('aria-expanded') === 'false') header.click();
      await c.tick();
      header?.scrollIntoView({ block: 'nearest' });
    },
  },
  [
    'check: the structure picked in Scene: the last section of its inspector, "Charges", opened: "Charge set" with its two methods ("SQE+qp/Schindler 2021 (CCD_gen)", "EEM/Racek 2016 (ccd2016_npa)"); a structure whose file carries no charges has no such section.',
  ],
);

/** The charges' look: the automatic look colored by the partial charges (v5's preset). */
export const ChargesColored = extensionStory(
  {
    entry,
    load: { data: chargesCif(), format: 'mmcif' },
    steps: async (c) => {
      await c.plugin.extensions.load('sb-ncbr');
      await c.viewer.run('structure.apply-preset', {
        preset: 'ext:sb-ncbr-partial-charges',
        mode: 'replace',
        target: { structures: [c.structure()], select: { all: true } },
      });
      await c.tick();
    },
  },
  ['check: atoms and residues colored by their partial charge (the negative ones red, the positive ones blue).'],
);

/** Narrow: the sheet. */
export const Narrow = tunnelStory(
  'section',
  'answers',
  ['check: at 380 px the form and its button fit; nothing overflows.'],
  ['380px', '720px'],
);
