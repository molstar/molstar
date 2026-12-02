/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Zenodo's Home section "Zenodo Import" (the extension's `_spec`, Viewer part), over the real plugin with both parts lazy
// as the app composes them. Zenodo's records API is a stand-in in the asset manager answering in the service's shape
// (a record of three files, an unknown record, a failure, never): no network. The record's file is the repository's
// 1CRN, loaded through the plugin's own load.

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

const meta: Meta = { title: 'Viewer/Extensions/Zenodo', parameters: { layout: 'fullscreen' } };
export default meta;

const entry = ExtensionEntries.zenodo;
const Api = 'https://zenodo.org/api/records';
const Record = '7654321';

/** What zenodo.org answers for a record (its shape): a structure, a map and a note. */
const record = JSON.stringify({
  id: Number(Record),
  metadata: { title: 'Crambin at ultra-high resolution' },
  files: [
    { key: '1crn.cif', size: 142_000, type: 'cif', links: { self: 'fixture:1crn.cif' } },
    { key: 'density.ccp4', size: 9_400, type: 'ccp4', links: { self: 'fixture:volume-blob.ccp4' } },
    { key: 'notes.txt', size: 1_200, type: 'txt', links: { self: 'fixture:notes.txt' } },
  ],
});

const service = (mode: ServiceMode, known = true) =>
  standInService(mode, (url) => (url === `${Api}/${Record}` && known ? record : undefined), [Api]);

interface Options {
  readonly mode?: ServiceMode;
  /** The record asked for. */
  readonly record?: string;
  /** How far the person went: the section opened, Load Record pressed, Import File pressed. */
  readonly step: 'section' | 'listed' | 'imported';
  readonly width?: string;
  readonly height?: string;
}

async function walk(c: ExtensionContext, o: Options) {
  await c.viewer.run('view.open', { view: 'core.tab.home' });
  await c.tick();
  const header = await waitFor(() =>
    [...c.host.querySelectorAll<HTMLElement>('button')].find((b) => b.textContent?.trim() === 'Zenodo Import'),
  );
  if (header?.getAttribute('aria-expanded') === 'false') header.click();
  await c.tick();
  header?.scrollIntoView({ block: 'nearest' });
  if (o.step === 'section') return;
  const input = await waitFor(() => c.host.querySelector<HTMLInputElement>('[data-zenodo-record] input'));
  if (input) {
    input.value = o.record ?? Record;
    input.dispatchEvent(new Event('input', { bubbles: true }));
    input.dispatchEvent(new Event('change', { bubbles: true }));
  }
  buttonNamed(c.host.querySelector('[data-zenodo-record]'), 'Load Record')?.click();
  await c.tick();
  if (o.step === 'listed') return;
  await waitFor(() => c.host.querySelector('[data-zenodo-import]'));
  buttonNamed(c.host.querySelector('[data-zenodo-import]'), 'Import File')?.click();
  await c.tick();
}

const story = (o: Options, notes: readonly string[]) =>
  extensionStory(
    {
      entry,
      assets: service(o.mode ?? 'answers', o.record === undefined),
      ...(o.width ? { width: o.width } : {}),
      ...(o.height ? { height: o.height } : {}),
      steps: (c) => walk(c, o),
    },
    notes,
  );

const section = [
  'check: Home, after the downloads: "Zenodo Import" with the record form (v5\'s "Zenodo ID.") and Load Record.',
];

/** The section opened: the record's form. */
export const Section = story({ step: 'section' }, [...section]);

/** A record listed: its line with Clear, v5's import form over its files. */
export const Listed = story({ step: 'listed' }, [
  ...section,
  'check: "Record 7654321: “Crambin at ultra-high resolution”" with Clear (the title is text, never markup); Type "Structure" with its file "1crn.cif (138.67 KB)", and Import File; the map and the note are no structure.',
]);

/** Imported: the file loaded through the plugin's own load. */
export const Imported = story({ step: 'imported' }, [
  ...section,
  'check: crambin (1CRN, 327 atoms) loaded as a structure and the Scene tab shown; the ran strip lists zenodo.list and zenodo.load.',
]);

/** Fetching: the service never answers here. */
export const Fetching = story({ step: 'listed', mode: 'never' }, [
  ...section,
  'check: Load Record busy (a spinner) and the stage\'s status pill "List a Zenodo record\'s files" with a spinner and a cancel.',
]);

/** The service failing: the status line names it. */
export const Failed = story({ step: 'listed', mode: 'fails' }, [
  ...section,
  'check: the stage\'s status pill in the danger color, "Could not read Zenodo record 7654321: …", with Retry and Show; the form kept with the record id.',
]);

/** A record that does not exist. */
export const Unknown = story({ step: 'listed', record: '1' }, [
  ...section,
  'check: the stage\'s status pill in the danger color: "Zenodo has no record 1", with Retry and Show; the form kept with the id.',
]);

/** Narrow: the sheet. */
export const Narrow = story({ step: 'listed', width: '380px', height: '720px' }, [
  ...section,
  'check: at 380 px the form, the record line and the import form fit; nothing overflows.',
]);
