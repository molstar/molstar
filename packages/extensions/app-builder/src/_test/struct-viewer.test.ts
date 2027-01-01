// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import * as buffer from 'node:buffer';
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { recordingAssets, testStructPlugin } from '@molstar/struct-plugin/testing';
import { createStructViewer, DefaultStructViewerSpec } from '@molstar/struct-viewer';
import { flush } from '@molstar/ui/dom';
import { expect, it, vi } from 'vitest';
import { AppExport } from '../struct-plugin.js';
import { AppExportViews } from '../struct-viewer.js';

// Export › Web page in the shell (the package's `_spec`, From the viewer): made, read, then saved.

it('is a section of Export: what is in the page is read before Save, a file of the person\u2019s own named', async () => {
  // (jsdom's have no streams)
  vi.stubGlobal('Blob', buffer.Blob);
  const plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [AppExport.with({ runtime: 'https://viewer.example.org/page' })],
    config: { security: { host: 'app' } },
    assets: recordingAssets((url) => (url.endsWith('molstar-view.light.global.js') ? 'var molstar' : undefined)),
  });
  const el = document.createElement('div');
  document.body.append(el);
  const viewer = await createStructViewer(plugin, el, { ...DefaultStructViewerSpec(), extensions: [AppExportViews] });
  const button = (name: string) =>
    [...el.querySelectorAll('button')].find((b) => b.textContent?.trim() === name) as HTMLButtonElement;
  try {
    const data = readFileSync(resolve(process.cwd(), 'data/examples/1crn.cif'), 'utf8');
    const loaded = await plugin.api.data.loadData({ data, format: 'mmcif' }, { origin: 'host' });
    expect(loaded.ok).toBe(true);
    await viewer.run('view.open', { view: 'export', section: 'app-builder.export' });
    await vi.waitFor(() => (flush(), expect(button('Make the page')).toBeTruthy()), 10_000);
    expect(button('Save')).toBeUndefined();
    button('Make the page').click();
    await vi.waitFor(() => (flush(), expect(button('Save')).toBeTruthy()), 10_000);
    const section = button('Save').closest('[data-section], section') ?? el;
    expect(section.textContent).toContain('your own file');
    expect(section.textContent).toContain('take out all that is in it');
    expect(section.textContent).not.toContain('Not in the page');
  } finally {
    await viewer.dispose();
    await plugin.dispose();
    el.remove();
  }
}, 30_000);
