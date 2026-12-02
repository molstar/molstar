/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// RCSB's Struct* entries, the wwPDB validation report (the extension's `_spec`), over the real plugin with the part lazy
// as the app composes it: 1TQN's few atoms (the methionine and the heme) colored by the geometry quality, and the
// clashes shown. The report is wwPDB's XML (a stand-in in the asset manager answering in the service's shape, one
// rotamer outlier and a clash; a failure; never): no network.

import { ValidationThemes } from '@molstar/rcsb-extension/struct-plugin';
import { hemeCif } from '@molstar/struct-plugin/testing-cifs';
import type { Meta } from '@storybook/web-components-vite';
import { ExtensionEntries } from '../support/extension-entries.js';
import { type ExtensionContext, extensionStory, type ServiceMode, standInService } from '../support/extension-story.js';

const meta: Meta = { title: 'Viewer/Extensions/RCSB', parameters: { layout: 'fullscreen' } };
export default meta;

const entry = ExtensionEntries.rcsb;

/** wwPDB's validation XML for 1TQN's methionine (author A 23): a rotamer outlier and a clash of its SD with the heme's iron. */
const ReportXml = `<?xml version="1.0" encoding="UTF-8"?>
<wwPDB-validation-information>
  <Entry pdbid="1tqn"/>
  <ModelledSubgroup model="1" chain="A" resname="MET" resnum="23" icode=" " altcode=" " seq="M" rsrz="1.5" rota="OUTLIER">
    <clash atom="SD" cid="1" clashmag="0.5" dist="2.1"/>
  </ModelledSubgroup>
  <ModelledSubgroup model="1" chain="A" resname="HEM" resnum="508" icode=" " altcode=" " seq="." rscc="0.9">
    <clash atom="FE" cid="1" clashmag="0.5" dist="2.1"/>
  </ModelledSubgroup>
</wwPDB-validation-information>`;

const service = (mode: ServiceMode) =>
  standInService(mode, (url) => (url.endsWith('/validation/view/1tqn_validation.xml') ? ReportXml : undefined), [
    'https://www.ebi.ac.uk/',
    'https://files.rcsb.org/',
    'https://www.rcsb.org/',
    'https://files.wwpdb.org/',
  ]);

const story = (
  mode: ServiceMode,
  steps: (c: ExtensionContext) => Promise<void>,
  notes: readonly string[],
  size?: [string, string],
) =>
  extensionStory(
    {
      entry,
      assets: service(mode),
      load: { data: hemeCif().replace(/HEME/g, '1TQN'), format: 'mmcif' },
      ...(size ? { width: size[0], height: size[1] } : {}),
      steps,
    },
    notes,
  );

const color = async (c: ExtensionContext) => {
  await c.viewer.run('representation.color-by', { target: 'all', theme: ValidationThemes.geometryQuality });
  await c.tick();
};

/** Colored by the geometry quality: the outlier marked. */
export const GeometryQuality = story('answers', color, [
  'check: the pill "Colored by Geometry Quality"; the atoms drawn in a validation scale (orange, yellow, blue, grey) against the element colors before; the ran strip lists representation.color-by.',
]);

/** The clashes shown: the residues in them as ball and stick, the clashes as dashed lines. */
export const Clashes = story(
  'answers',
  async (c) => {
    await c.plugin.extensions.load('rcsb');
    await c.viewer.run('rcsb.show-clashes', { structure: c.structure() });
    await c.tick();
  },
  [
    'check: the residues in the clashes shown as ball and stick colored by the report (a clash line between SD and the iron, small at this scale); the ran strip lists rcsb.show-clashes.',
  ],
);

/** Reading: the service never answers here. */
export const Fetching = story('never', color, [
  'check: the stage\'s status pill "Color by" with a spinner and a cancel while the report is awaited; the structure keeps its element colors.',
]);

/** The service failing: the pill names it. */
export const Failed = story('fails', color, [
  "check: the report answered 503: the pill says it in the danger color (the service's error, with Retry), the Log has the entry, and the structure keeps its previous colors.",
]);

/** Narrow: the sheet. */
export const Narrow = story(
  'answers',
  color,
  ['check: at 380 px the canvas and the panel fit; nothing overflows.'],
  ['380px', '720px'],
);
