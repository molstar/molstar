// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { until } from '@molstar/test-harness/wait';
import { describe, expect, it } from 'vitest';
import { State } from '@molstar/core/reactive';
import { createStructPlugin } from '@molstar/struct-plugin';
import { fixtureAssets, manualClock, recordingAssets } from '@molstar/struct-plugin/testing';
import { standInCanvasHost } from '@molstar/struct-plugin/testing-canvas';
import { createStructViewer, type SceneOtherRowPart } from '@molstar/struct-viewer';
import { appPluginSpec, appPorts, appViewerSpec, composeApp } from '../compose.js';
import { hostLoadCommand, runHostLoads } from '@molstar/struct-viewer/host';
import { readUrlOptions, runUrlLoads } from '../url.js';

// The app's composition (viewer › The app; F-URL-1): the default plugin and viewer specs, the page's ports with
// the app's persistence key, `?pdb=` loaded after ready as origin `url`; created headless (jsdom), the tests' ports.

describe('the app', () => {
  it("reads v5's parameters into the hosts' options and loads, in F-URL-1's order, each load's command", () => {
    const q = (o: Record<string, string>) => `?${new URLSearchParams(o)}`;
    const url = readUrlOptions(
      q({
        url: 'https://x.test/a.cif',
        'url-format': 'mmCIF',
        afdb: 'Q8W3K0',
        emdb: 'EMD-8004',
        pdb: '1cbs,4HHB',
        'pdb-dev': 'PDBDEV_00000001',
        'mvs-url': 'https://x.test/s.mvsj',
        'structure-url': 'https://x.test/b.bcif',
        'structure-url-is-binary': '1',
        'snapshot-url': 'https://state.test/get/abc',
        'snapshot-url-type': 'molj',
        'snapshot-id': 'abc',
        'model-archive': 'ma-bak-cepc-0003',
      }),
    );
    expect(url.loads.map((l) => hostLoadCommand(l, { emdbProvider: 'rcsb' }))).toEqual([
      { command: 'session.open', args: { url: 'https://webchem.ncbr.muni.cz/molstar-state/get/abc' } },
      { command: 'session.open', args: { url: 'https://state.test/get/abc' } },
      { command: 'data.load-url', args: { url: 'https://x.test/b.bcif', format: 'mmcif', binary: true } },
      { command: 'data.load-mvs', args: { url: 'https://x.test/s.mvsj' } },
      { command: 'data.load-entry', args: { source: 'pdb', ids: ['1cbs', '4HHB'] } },
      { command: 'data.load-entry', args: { source: 'pdb-ihm', ids: ['PDBDEV_00000001'] } },
      { command: 'data.load-volume', args: { source: 'pdb-emd-ds', id: 'EMD-8004', provider: 'rcsb' } },
      { command: 'data.load-entry', args: { source: 'afdb', ids: ['Q8W3K0'] } },
      { command: 'data.load-entry', args: { source: 'model-archive', ids: ['ma-bak-cepc-0003'] } },
      { command: 'data.load-url', args: { url: 'https://x.test/a.cif', format: 'mmcif' } },
    ]);
    expect(url.unknown).toEqual([]);
    expect(url.problems).toEqual([]);

    const ui = readUrlOptions(
      q({
        'hide-controls': '1',
        'collapse-left-panel': '1',
        'pdb-provider': 'RCSB',
        'emdb-provider': 'rcsb',
        'map-provider': 'rcsb',
        'pixel-scale': '1.5',
        'pick-scale': '0.5',
        'pick-padding': '2',
        transparency: 'blended',
        'graphics-backend': 'webgl2',
        'allow-major-performance-caveat': '0',
        'power-preference': 'low-power',
        illumination: '1',
        'resolution-mode': 'native',
        'debug-mode': '1',
        'timing-mode': '1',
        'show-toggle-fullscreen': '1',
        embedded: '1',
        theme: 'dark',
      }),
    );
    expect(ui.embedded).toBe(true);
    expect(ui.loads).toEqual([]);
    expect(ui.options).toEqual({
      embedded: true,
      panel: 'hidden',
      theme: 'dark',
      pdbProvider: 'rcsb',
      emdbProvider: 'rcsb',
      volumeStreamingServer: 'https://maps.rcsb.org',
      pixelScale: 1.5,
      pickScale: 0.5,
      pickPadding: 2,
      transparency: 'blended',
      graphicsBackend: 'webgl2',
      allowMajorPerformanceCaveat: false,
      powerPreference: 'low-power',
      illumination: true,
      resolutionMode: 'native',
      debug: true,
      timing: true,
    });
    expect(readUrlOptions('?collapse-left-panel=1').options.panel).toBe('collapsed');
    // the canvas's color, one for both themes or each its own
    expect(readUrlOptions('?background=%23102030').options.background).toBe('#102030');
    expect(readUrlOptions('?background-dark=%23102030').options.background).toEqual({
      light: '#ffffff',
      dark: '#102030',
    });
    expect(readUrlOptions('?background=nonsense').problems).toHaveLength(1);
    // v5's flags: only a value turns one on (`?illumination=` is off); 5.x's `prefer-webgl1` is the WebGL1 backend
    expect(readUrlOptions('?illumination=&hide-controls=').options).toEqual({});
    expect(readUrlOptions('?prefer-webgl1=1').options).toEqual({ graphicsBackend: 'webgl1' });
  });

  it('EC-244: the first of a name wins; both MolViewSpec forms, bad values, modifiers alone and unknown names are said', () => {
    expect(readUrlOptions('?pdb=1cbs&pdb=4hhb').loads).toEqual([{ kind: 'entry', source: 'pdb', ids: ['1cbs'] }]);
    const both = readUrlOptions('?mvs-url=a&mvs-data=b');
    expect(both.loads).toEqual([]);
    expect(both.problems).toEqual(['mvs-url and mvs-data: give one; neither is loaded']);
    const bad = readUrlOptions('?pixel-scale=x&transparency=glass&pick-padding=20&nope=1&nope=2&assembly=1');
    expect(bad.options).toEqual({});
    expect(bad.unknown).toEqual(['nope']);
    expect(bad.problems).toEqual([
      "pixel-scale: 'x' is not a number from 0.1 to 2",
      "pick-padding: '20' is not a number from 0 to 10",
      "transparency: 'glass' is not one of blended, wboit, dpoit",
      'assembly and all-models modify a load; none given',
    ]);
    // `assembly` and `all-models` modify the structure loads
    expect(readUrlOptions('?pdb=1cbs&assembly=2&all-models=1').loads).toEqual([
      { kind: 'entry', source: 'pdb', ids: ['1cbs'], assembly: '2', hierarchy: 'all-models' },
    ]);
    // `.mvsx` data as base64 text: bytes for the command
    const mvsx = hostLoadCommand({ kind: 'mvs-data', data: 'base64,UEsDBA==', format: 'mvsx' });
    expect(mvsx.args).toEqual({ data: new Uint8Array([0x50, 0x4b, 3, 4]) });
  });

  it("reads a value as v5's page did: a + stays a +, %2B and %20 decode, a name in any case", () => {
    const url = readUrlOptions('?URL=https://x.test/a+b.cif&url-format=mmcif&pdb=1cbs%201tqn&mvs-data=base64,ab+c%2Bd');
    expect(url.loads).toEqual([
      { kind: 'mvs-data', data: 'base64,ab+c+d' },
      { kind: 'entry', source: 'pdb', ids: ['1cbs', '1tqn'] },
      { kind: 'url', url: 'https://x.test/a+b.cif', format: 'mmcif' },
    ]);
  });

  it('runs the loads in order as origin url; a failed one, or one that cannot be made, does not stop the next', async () => {
    const calls: unknown[][] = [];
    const logged: unknown[] = [];
    const plugin = {
      commands: {
        run: async (...a: unknown[]) => {
          calls.push(a);
          return { ok: a[0] !== 'session.open' };
        },
      },
      models: { log: { write: (e: unknown) => logged.push(e) } },
    };
    // bad base64 is that load's error, said once; the next load runs and nothing rejects
    const bad = await runHostLoads(
      plugin as never,
      [
        { kind: 'mvs-data', data: 'base64,%%%', format: 'mvsx' },
        { kind: 'entry', source: 'pdb', ids: ['1cbs'] },
      ],
      { origin: 'url' },
    );
    expect(bad.map((r) => r.ok)).toEqual([false, true]);
    expect(logged).toEqual([expect.objectContaining({ kind: 'error', text: expect.stringMatching(/not base64/) })]);
    calls.length = 0;
    const url = readUrlOptions(`?snapshot-url=${encodeURIComponent('https://state.test/get/abc')}&pdb=1cbs`);
    expect(await runUrlLoads(plugin as never, url)).toBe(true);
    expect(calls).toEqual([
      ['session.open', { url: 'https://state.test/get/abc' }, { origin: 'url' }],
      ['data.load-entry', { source: 'pdb', ids: ['1cbs'] }, { origin: 'url' }],
    ]);
    expect(await runUrlLoads(plugin as never, readUrlOptions(''))).toBe(false);
  });

  it('composes the default plugin, the page ports and the default viewer; embedded by the URL only', () => {
    expect(appPluginSpec().features.map((f) => f.id)).toContain('snapshots');
    // the app's read policy: any public host for every origin (plugin › Security › Defaults)
    expect(appPluginSpec().config).toMatchObject({ security: { host: 'app' } });
    // the canvas's background follows the UI theme: the viewer spec's default (viewer › Themes)
    expect(appViewerSpec(readUrlOptions('')).backgroundFollowsTheme).toBe(true);
    expect(appPorts()).toMatchObject({ persistKey: 'struct-viewer', storage: expect.anything() });
    // an embedded viewer keeps nothing, so several sit on one page
    expect(Object.keys(appPorts({ embedded: true })).sort()).toEqual(['clock', 'media', 'painted']);
    expect(appViewerSpec(readUrlOptions('')).layout?.mode).toBe('auto');
    expect(appViewerSpec(readUrlOptions('?embedded=1')).layout?.mode).toBe('embedded');
  });

  it("a mark's two tones reach the view's renderer: the look's (plugin › Interaction › Channels)", async () => {
    const el = document.createElement('div');
    document.body.append(el);
    const standIn = standInCanvasHost();
    const { plugin, viewer } = await composeApp(el, '', {
      ports: { assets: fixtureAssets(), clock: manualClock(), persistKey: 'struct-viewer-test' },
      canvasHost: () => standIn.host,
    });
    try {
      await plugin.settle();
      expect(standIn.props.renderer.markPrimaryColor).toBe(0xc026d3);
      expect(standIn.props.renderer.markSecondaryColor).toBe(0xe5001a);
    } finally {
      await viewer.dispose();
      await plugin.dispose();
      el.remove();
    }
  });

  it('creates the plugin and the viewer, then runs the URL loads as origin url (F-URL-1)', async () => {
    const el = document.createElement('div');
    document.body.append(el);
    const { plugin, viewer, loaded } = await composeApp(
      el,
      '?pdb=1cbs&hide-controls=1&pixel-scale=1.5&pdb-provider=rcsb&nope=1',
      {
        ports: { assets: fixtureAssets(), clock: manualClock(), persistKey: 'struct-viewer-test' },
        canvasHost: null,
      },
    );
    const runs: { id: string; origin: string }[] = [];
    const sub = plugin.events.command.subscribe((e) => runs.push({ id: e.id, origin: e.origin }));
    try {
      expect(el.querySelector('[data-struct-viewer]')).toBeTruthy();
      expect(plugin.config.security.host).toBe('app');
      // the URL's options: the panel hidden, the device's pixel scale (a default, not the person's), the provider
      expect(viewer.shell.railShown.value).toBe(false);
      expect(plugin.models.settings.get('device').pixelScale).toBe(1.5);
      expect(plugin.config.data.providers.pdb).toBe('rcsb');
      // a name the app does not read is said once, in the log
      expect(plugin.models.log.entries.value.filter((e) => e.source === 'url').map((e) => e.text)).toEqual([
        'Unknown URL parameters: nope',
      ]);
      expect(await loaded).toBe(true);
      expect(runs).toContainEqual({ id: 'data.load-entry', origin: 'url' });
    } finally {
      sub.unsubscribe();
      await viewer.dispose();
      await plugin.dispose();
      el.remove();
    }
  });

  it('composes the geometry export: `export.geometry` and the Export tab’s Geometry section with its formats', async () => {
    expect(appPluginSpec().extensions?.map((e) => e.id)).toContain('geo-export');
    const el = document.createElement('div');
    document.body.append(el);
    const { plugin, viewer } = await composeApp(el, '', {
      ports: { assets: fixtureAssets(), clock: manualClock(), persistKey: 'struct-viewer-test' },
      canvasHost: null,
    });
    try {
      expect(plugin.commands.get('export.geometry')).toBeDefined();
      // the page is the app's: Home's first field has the focus at start
      expect(document.activeElement?.matches('[data-well] input')).toBe(true);
      expect((await plugin.commands.run('view.export', {})).ok).toBe(true);
      const { loadExportPanel } = await import('@molstar/struct-viewer/testing');
      await loadExportPanel();
      await new Promise((r) => setTimeout(r, 0));
      const { flush } = await import('@molstar/ui/dom');
      flush();
      const geometry = el.querySelector<HTMLElement>('[data-section="geometry"]')!;
      geometry.querySelector<HTMLButtonElement>('button')!.click();
      flush();
      // the formats are a select: a format is picked once (ui styles §5, when a strip fits)
      const field = geometry.querySelector<HTMLButtonElement>('[aria-haspopup="listbox"]')!;
      field.click();
      flush();
      expect([...document.querySelectorAll('[role="option"]')].map((o) => o.textContent?.trim())).toEqual([
        'glTF',
        'STL',
        'OBJ',
        'USDZ',
      ]);
      field.click();
      flush();
      // nothing loaded and no view: Export greyed with the command's reason
      const action = [...geometry.querySelectorAll('button')].find((b) => b.textContent?.trim() === 'Export')!;
      expect(action.getAttribute('aria-disabled')).toBe('true');
    } finally {
      await viewer.dispose();
      await plugin.dispose();
      el.remove();
    }
  });

  it("an extension's Scene other row through the app's specs: in the structure's Other group, its line, Open", async () => {
    // a host's extension over the app's composition: its plugin part and its viewer part, each spec's own list
    const opened: object[] = [];
    const plugin = await createStructPlugin(
      {
        ...appPluginSpec(),
        extensions: [
          ...(appPluginSpec().extensions ?? []),
          {
            id: 'probe',
            title: 'Probe',
            commands: () => [
              {
                id: 'probe.open',
                title: 'Open the probe',
                category: 'Probe',
                effect: 'view',
                safe: true,
                async run(args: object) {
                  opened.push(args);
                  return {};
                },
              } as never,
            ],
          },
        ],
      },
      { assets: fixtureAssets(), clock: manualClock(), persistKey: 'struct-viewer-test' },
    );
    const row: SceneOtherRowPart = {
      place: 'scene-other-row',
      id: 'probe.row.main',
      label: 'Probe',
      line: () => new State('probed'),
      opens: { command: 'probe.open', title: 'Open the probe' },
    };
    const el = document.createElement('div');
    document.body.append(el);
    const spec = appViewerSpec(readUrlOptions(''));
    const viewer = await createStructViewer(plugin, el, { ...spec, extensions: [{ id: 'probe', places: [row] }] });
    try {
      const { flush } = await import('@molstar/ui/dom');
      const { loadSceneOther } = await import('@molstar/struct-viewer/testing');
      await loadSceneOther();
      const cif = readFileSync(resolve(import.meta.dirname, '../../../../data/examples/1cbs_updated.cif'), 'utf8');
      expect(await plugin.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' })).toMatchObject({
        ok: true,
      });
      await viewer.run('view.open', { view: 'scene' });
      await viewer.settle();
      await new Promise((r) => setTimeout(r, 0));
      flush();
      const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
      const rowOf = (key: string) =>
        el.querySelector(`[data-scene-key="${key}"]`)?.closest<HTMLElement>('[role="treeitem"]');
      await viewer.settle();
      flush();
      const probe = rowOf(`${structure}/place:probe.row.main`)!;
      expect(probe.textContent).toContain('Probe');
      expect(probe.textContent).toContain('probed');
      probe.querySelector<HTMLButtonElement>('button[aria-label="Open the probe"]')!.click();
      await viewer.settle();
      expect(opened).toEqual([{ structure }]);
    } finally {
      await viewer.dispose();
      await plugin.dispose();
      el.remove();
    }
  });
});

describe("the app's assembly symmetry (lazy)", () => {
  // RCSB PDB answering 1GRM's assembly 1 in the service's shape (a recording port: never the network)
  const answer = JSON.stringify({
    data: {
      assembly: {
        rcsb_struct_symmetry: [
          {
            kind: 'Global Symmetry',
            oligomeric_state: 'Homo 2-mer',
            stoichiometry: ['A2'],
            symbol: 'C2',
            type: 'Cyclic',
            clusters: [{ members: [{ asym_id: 'A', pdbx_struct_oper_list_ids: ['1'] }, { asym_id: 'B' }] }],
            rotation_axes: [{ order: 2, start: [0, 0, -16], end: [0, 0, 16] }],
          },
        ],
      },
    },
  });
  const example = (name: string) =>
    readFileSync(resolve(import.meta.dirname, `../../../../data/examples/${name}`), 'utf8');

  /** 4HHB in a few atoms (hemoglobin's assembly 1: alpha A, C and beta B, D; a heme each): what PDBe serves, in short. */
  const hemoglobin = () => {
    const chains: [string, number][] = [
      ['A', 1],
      ['B', 2],
      ['C', 1],
      ['D', 2],
    ];
    const atoms = chains.flatMap(([asym, entity], c) =>
      [1, 2, 3].map((r) => `ATOM ? C CA ALA ${asym} ${entity} ${r} ${r * 3.8} ${c * 10} 0 ${asym} ${r} 1`),
    );
    const hems = chains.map(([asym], c) => `HETATM ? FE FE HEM ${'EFGH'[c]} 3 . ${c * 10} 5 0 ${asym} 142 1`);
    return [
      'data_4HHB',
      '_entry.id 4HHB',
      'loop_',
      '_entity.id',
      '_entity.type',
      '_entity.pdbx_description',
      "1 polymer 'Hemoglobin (deoxy) (alpha chain)'",
      "2 polymer 'Hemoglobin (deoxy) (beta chain)'",
      "3 non-polymer 'PROTOPORPHYRIN IX CONTAINING FE'",
      '_pdbx_struct_assembly.id 1',
      '_pdbx_struct_assembly.details author_and_software_defined_assembly',
      '_pdbx_struct_assembly_gen.assembly_id 1',
      '_pdbx_struct_assembly_gen.oper_expression 1',
      '_pdbx_struct_assembly_gen.asym_id_list A,B,C,D,E,F,G,H',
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
      ...[...atoms, ...hems].map((l, i) => l.replace('?', String(i + 1))),
      '',
    ].join('\n');
  };

  it("4HHB by the default path (`?pdb=4hhb`, PDBe's file): the row in its Other group, the C2 axes by its eye", async () => {
    const el = document.createElement('div');
    document.body.append(el);
    const c2 = answer.replace('Homo 2-mer', 'Hetero 4-mer').replace('"A2"', '"A2","B2"');
    const assets = recordingAssets((url) =>
      url.endsWith('/4hhb.bcif') ? hemoglobin() : url === 'https://data.rcsb.org/graphql' ? c2 : undefined,
    );
    const { plugin, viewer, loaded } = await composeApp(el, '?pdb=4hhb', {
      ports: { assets, clock: manualClock(), persistKey: 'struct-viewer-test' },
      canvasHost: null,
    });
    try {
      expect(await loaded).toBe(true);
      const { flush } = await import('@molstar/ui/dom');
      // the DOM follows the viewer once its frame is flushed: each step waits on the row or text it needs
      const shown = async (ready: () => unknown) => {
        await viewer.settle();
        await until(() => {
          flush();
          return !!ready();
        });
      };
      const rowOf = (key: string) =>
        el.querySelector(`[data-scene-key="${key}"]`)?.closest<HTMLElement>('[role="treeitem"]') ?? undefined;
      await viewer.run('view.open', { view: 'scene' });
      await viewer.settle();
      const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
      const row = () => rowOf(`${structure}/place:assembly-symmetry.row.symmetry`);
      await shown(() => row()?.textContent?.includes('Assembly symmetry'));
      row()!.click();
      await viewer.settle();
      expect(await plugin.extensions.load('assembly-symmetry')).toEqual({ ok: true });
      const eye = () => row()?.querySelector<HTMLButtonElement>('button[aria-pressed]');
      await shown(eye);
      eye()!.click();
      await shown(() => row()?.textContent?.includes('C2 axes'));
    } finally {
      await viewer.dispose();
      await plugin.dispose();
      el.remove();
    }
  });

  it("composes both parts as stubs; 1GRM's assembly gets the row, its eye the C2 axes; 1CBS none", async () => {
    expect(appPluginSpec().extensions?.map((e) => e.id)).toContain('assembly-symmetry');
    expect(appViewerSpec(readUrlOptions('')).extensions?.map((e) => e.id)).toContain('assembly-symmetry');
    const el = document.createElement('div');
    document.body.append(el);
    const assets = recordingAssets((url) => (url === 'https://data.rcsb.org/graphql' ? answer : undefined));
    const { plugin, viewer } = await composeApp(el, '', {
      ports: { assets, clock: manualClock(), persistKey: 'struct-viewer-test' },
      canvasHost: null,
    });
    try {
      const { flush } = await import('@molstar/ui/dom');
      const { loadSceneOther } = await import('@molstar/struct-viewer/testing');
      await loadSceneOther();
      const state = () => plugin.extensions.list.value.find((e) => e.id === 'assembly-symmetry')?.state;
      // lazy: nothing of it loaded at the start
      expect(state()).toBe('stub');
      const settle = async () => {
        await viewer.settle();
        await new Promise((r) => setTimeout(r, 0));
        flush();
      };
      const rowOf = (key: string) =>
        el.querySelector(`[data-scene-key="${key}"]`)?.closest<HTMLElement>('[role="treeitem"]') ?? undefined;
      const open = async (name: string) => {
        await plugin.commands.run('session.clear', { confirm: true });
        expect((await plugin.api.data.loadData({ data: example(name), format: 'mmcif' }, { origin: 'host' })).ok).toBe(
          true,
        );
        await viewer.run('view.open', { view: 'scene' });
        await settle();
        const structure = plugin.models.scene.roots.value.find((n) => n.kind === 'structure')!.id;
        await settle();
        return () => rowOf(`${structure}/place:assembly-symmetry.row.symmetry`);
      };
      const row = await open('1grm_updated.cif');
      expect(row()!.textContent).toContain('Fetched when shown');
      // a pick loads nothing; one press of the eye loads the code, fetches and shows
      row()!.click();
      await settle();
      expect(plugin.extensions.list.value.find((e) => e.id === 'assembly-symmetry')?.state).toBe('stub');
      row()!.querySelector<HTMLButtonElement>('button[aria-pressed]')!.click();
      await plugin.commands.transactions.idle();
      await settle();
      expect(row()!.textContent).toContain('C2 axes');
      expect(assets.reads).toEqual(['https://data.rcsb.org/graphql']);
      // a monomer: no row (EC-222)
      const none = await open('1cbs_updated.cif');
      expect(none()).toBeUndefined();
    } finally {
      await viewer.dispose();
      await plugin.dispose();
      el.remove();
    }
  });
});

describe('the app: the command language', () => {
  it('composes it lazy: its stub only (script.run, the script formats), the Console tab; opening it loads the part', async () => {
    expect(appPluginSpec().extensions?.map((e) => e.id)).toContain('command-language');
    expect(appViewerSpec(readUrlOptions('')).extensions?.map((e) => e.id)).toContain('command-language');
    const el = document.createElement('div');
    document.body.append(el);
    const { plugin, viewer } = await composeApp(el, '', {
      ports: { assets: fixtureAssets(), clock: manualClock(), persistKey: 'struct-viewer-test' },
      canvasHost: null,
    });
    try {
      const info = () => plugin.extensions.list.value.find((e) => e.id === 'command-language');
      expect(info()).toMatchObject({ lazy: true, state: 'stub' });
      expect(plugin.commands.get('script.run')).toBeDefined();
      expect(plugin.models.formats.value.find((f) => f.id === 'pymol-script')?.state).toBe('lazy');
      const { flush } = await import('@molstar/ui/dom');
      const { loadConsole } = await import('@molstar/command-language-extension/struct-viewer');
      await loadConsole();
      expect((await viewer.run('view.open', { view: 'command-language.tab.console' })).ok).toBe(true);
      await plugin.extensions.load('command-language');
      await new Promise((r) => setTimeout(r, 0));
      flush();
      expect(info()?.state).toBe('loaded');
      expect(el.querySelector('[data-console-input]')).toBeTruthy();
    } finally {
      await viewer.dispose();
      await plugin.dispose();
      el.remove();
    }
  });
});

describe("the app's Model Archive (lazy)", () => {
  /** An AlphaFold DB model in a few atoms (`AF-P69905-F1`, 4 residues), its pLDDT in ModelCIF's local metric. */
  const afdbCif = (id = 'AF-P69905-F1') =>
    [
      `data_${id}`,
      `_entry.id ${id}`,
      'loop_',
      '_entity.id',
      '_entity.type',
      '1 polymer',
      'loop_',
      ...['id', 'name', 'type', 'mode'].map((f) => `_ma_qa_metric.${f}`),
      '2 pLDDT pLDDT local',
      'loop_',
      ...['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_comp_id', 'label_asym_id', 'label_entity_id']
        .concat(['label_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'B_iso_or_equiv', 'auth_seq_id', 'auth_asym_id'])
        .concat(['pdbx_PDB_model_num'])
        .map((f) => `_atom_site.${f}`),
      ...[1, 2, 3, 4].map((r) => `ATOM ${r} C CA ALA A 1 ${r} ${r * 3.8} 0 0 ${100 - r * 15} ${r} A 1`),
      'loop_',
      ...['ordinal_id', 'model_id', 'label_asym_id', 'label_seq_id', 'label_comp_id', 'metric_id', 'metric_value'].map(
        (f) => `_ma_qa_metric_local.${f}`,
      ),
      ...[1, 2, 3, 4].map((r) => `${r} 1 A ${r} ALA 2 ${100 - r * 15}`),
      '',
    ].join('\n');
  const api = 'https://alphafold.ebi.ac.uk/api/prediction/P69905';
  const file = 'https://alphafold.ebi.ac.uk/files/AF-P69905-F1-predicted_aligned_error_v6.json';
  const serve = (url: string) =>
    url === api
      ? JSON.stringify([{ entryId: 'AF-P69905-F1', paeDocUrl: file, latestVersion: 6 }])
      : url === file
        ? JSON.stringify([
            { predicted_aligned_error: [0, 1, 2, 3].map((i) => [0, 1, 2, 3].map((j) => Math.abs(i - j) + 1)) },
          ])
        : undefined;

  it('composes both parts as stubs; an AlphaFold model gets the toolbar button, its pae.show fetches through the app policy and opens the pane; 1TQN none', async () => {
    expect(appPluginSpec().extensions?.map((e) => e.id)).toContain('model-archive');
    expect(appViewerSpec(readUrlOptions('')).extensions?.map((e) => e.id)).toContain('model-archive');
    const el = document.createElement('div');
    document.body.append(el);
    const assets = recordingAssets(serve);
    const { plugin, viewer } = await composeApp(el, '', {
      ports: { assets, clock: manualClock(), persistKey: 'struct-viewer-test' },
      canvasHost: null,
    });
    try {
      const { flush } = await import('@molstar/ui/dom');
      const settle = async () => {
        await viewer.settle();
        await new Promise((r) => setTimeout(r, 0));
        flush();
      };
      const info = () => plugin.extensions.list.value.find((e) => e.id === 'model-archive');
      expect(info()).toMatchObject({ lazy: true, state: 'stub' });
      // before anything loads: the quality themes in Color by, v5's two presets in the catalog (the stub's)
      expect(plugin.models.themes.catalog.value.map((t) => t.name)).toEqual(
        expect.arrayContaining(['plddt-confidence', 'qmean-score']),
      );
      expect(plugin.models.presets.catalog.value.map((p) => p.id)).toEqual(
        expect.arrayContaining(['ext:model-archive-plddt', 'ext:model-archive-qmean']),
      );
      const tool = () =>
        [...el.querySelectorAll<HTMLButtonElement>('button')].find(
          (b) => b.getAttribute('aria-label') === 'Predicted aligned error' && !b.hidden,
        );
      // 1TQN's shape (no AlphaFold DB id): nothing shown
      const r0 = await plugin.api.data.loadData({ data: afdbCif('1TQN'), format: 'mmcif' }, { origin: 'host' });
      expect(r0.ok).toBe(true);
      await settle();
      expect(tool()).toBeUndefined();
      const r = await plugin.api.data.loadData({ data: afdbCif(), format: 'mmcif' }, { origin: 'host' });
      expect(r.ok).toBe(true);
      await settle();
      expect(tool()).toBeTruthy();
      // its confidence: the automatic preset's theme loaded the part, the band shows the confidence track
      await plugin.settle();
      expect(info()?.state).toBe('loaded');
      const af = plugin.models.scene.roots.value.filter((n) => n.kind === 'structure').at(-1)!.id;
      expect(plugin.models.sequence.band(af).tracks).toContain('model-archive.confidence');
      expect((await viewer.run('pae.show', { structure: af })).ok).toBe(true);
      await settle();
      expect(info()?.state).toBe('loaded');
      expect(assets.reads).toEqual([api, file]);
      expect(viewer.panes.value).toContain('model-archive.pane.pae');
      expect(tool()?.getAttribute('aria-pressed')).toBe('true');
      // the box's tones are the 3D marks' (plugin › Interaction › Channels): the look's two tones, which the canvas
      // writes as the renderer's `markPrimaryColor` and `markSecondaryColor`
      viewer.shell.setArea(1200, 800);
      const { loadPaneChrome } = await import('@molstar/struct-viewer/testing');
      await loadPaneChrome();
      // the pane's chunk is a dynamic import: waited on until it rendered, a busy machine's budget (a wait is a generous budget:
      // CI is slower than a laptop; 50 macrotasks were too few under load)
      await until(
        async () => {
          await settle();
          if (!el.querySelector('[data-pae-plot]')) throw new Error('the PAE plot not drawn yet');
        },
        { timeout: 60_000, interval: 5 },
      );
      const plot = el.querySelector<HTMLElement>('[data-pae-plot]')!;
      expect(plot).toBeTruthy();
      plot.dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowRight', bubbles: true }));
      plot.dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowDown', shiftKey: true, bubbles: true }));
      await settle();
      const rgb = (c: number) => `rgb(${(c >> 16) & 255}, ${(c >> 8) & 255}, ${c & 255})`;
      const bar = (k: string) => el.querySelector<HTMLElement>(`[data-pae-range="${k}"]`)!.style.background;
      expect(bar('scored')).toBe(rgb(0xe5001a));
      expect(bar('aligned')).toBe(rgb(0xc026d3));
      // a tone changed in the look (the settings' Marking): the plot follows, its bars and its diagonal segments
      await plugin.commands.run('canvas.set', {
        look: { marking: { markPrimaryColor: 0x22aa44, markSecondaryColor: 0x3366ff } },
      });
      await settle();
      expect(bar('aligned')).toBe(rgb(0x22aa44));
      expect(bar('scored')).toBe(rgb(0x3366ff));
      const seg = (r: string) => el.querySelector(`[data-pae-diagonal-range="${r}"]`)!.getAttribute('stroke');
      expect([seg('aligned'), seg('scored')]).toEqual(['#22aa44', '#3366ff']);
      await plugin.commands.run('canvas.set', {
        look: { marking: { markPrimaryColor: 0xc026d3, markSecondaryColor: 0xe5001a } },
      });
      await settle();
      expect(plugin.models.highlight.marks.value.get('model-archive.pane.pae')?.map((m) => m.tone)).toEqual([
        'primary',
        'secondary',
      ]);
      // Settings opened over the docked pane: open on the rail, its box and marks kept, covered, so the toolbar's
      // button is not pressed (a press brings the pane back instead of closing it)
      const marks = () => plugin.models.highlight.marks.value.get('model-archive.pane.pae')?.length;
      const boxShown = () => el.querySelector('[data-pae-box]')?.getAttribute('visibility');
      expect(boxShown()).toBe('visible');
      expect(tool()?.getAttribute('aria-pressed')).toBe('true');
      expect((await viewer.run('view.open', { view: 'core.tab.settings', section: 'canvas' })).ok).toBe(true);
      await settle();
      expect(viewer.panes.value).toContain('model-archive.pane.pae');
      expect(marks()).toBe(2);
      expect(tool()?.getAttribute('aria-pressed')).toBe('false');
      // `pae.show` itself raises a covered pane (the button runs it)
      expect((await viewer.run('pae.show', { structure: af })).ok).toBe(true);
      await settle();
      expect(tool()?.getAttribute('aria-pressed')).toBe('true');
      await viewer.run('view.open', { view: 'core.tab.settings' });
      await settle();
      expect(tool()?.getAttribute('aria-pressed')).toBe('false');
      tool()!.click();
      await settle();
      expect(viewer.panes.value).toContain('model-archive.pane.pae');
      expect(tool()?.getAttribute('aria-pressed')).toBe('true');
      expect(boxShown()).toBe('visible');
      expect(marks()).toBe(2);
    } finally {
      await viewer.dispose();
      await plugin.dispose();
      el.remove();
    }
  });

  it("an AlphaFold model loaded first: the band's confidence track draws each residue's pLDDT (its layer's values)", async () => {
    const el = document.createElement('div');
    document.body.append(el);
    const { plugin, viewer } = await composeApp(el, '', {
      ports: { assets: recordingAssets(serve), clock: manualClock(), persistKey: 'struct-viewer-test' },
      canvasHost: null,
    });
    /** The band's Seq* viewer: its described document (a layer of a type Seq* has not, or naming no data, draws nothing). */
    interface BandNode {
      kind: string;
      id?: string;
      params?: Record<string, unknown>;
      children?: BandNode[];
    }
    interface ResolvedLayer {
      address?: string;
      type: string;
      placed: boolean;
    }
    interface Band {
      spec: { root: { value: BandNode } };
      view: { resolved: { value: { sections: { tracks: { layers: ResolvedLayer[] }[] }[] } } };
    }
    const band = () => (plugin.models.sequence as unknown as { current: Band }).current;
    const all = (n: BandNode): BandNode[] => [n, ...(n.children ?? []).flatMap(all)];
    try {
      // the band shows the structure while the theme's load of the part is in flight
      const r = await plugin.api.data.loadData({ data: afdbCif(), format: 'mmcif' }, { origin: 'host' });
      expect(r.ok).toBe(true);
      await viewer.settle();
      await plugin.settle();
      expect(plugin.extensions.list.value.find((e) => e.id === 'model-archive')?.state).toBe('loaded');
      const nodes = all(band().spec.root.value);
      // the track's layer: a Seq* values layer over a values node on the entity's sequence, each residue's pLDDT
      const layer = nodes.find((n) => n.kind === 'layer' && String(n.id).startsWith('model-archive.confidence'));
      expect(layer?.params?.type).toBe('values');
      const data = nodes.find((n) => n.kind === 'values' && `/data/${n.id}` === String(layer?.params?.data));
      expect([...((data?.params?.values as ArrayLike<number>) ?? [])]).toEqual([85, 70, 55, 40]);
      // drawn: Seq* resolves it placed (its type known, its data reaching the section)
      const resolved = band()
        .view.resolved.value.sections.flatMap((x) => x.tracks.flatMap((t) => t.layers))
        .filter((l) => l.address?.includes('model-archive.confidence'));
      expect(resolved.map((l) => [l.type, l.placed])).toEqual([['values', true]]);
      expect(plugin.log.issues.value.filter((i) => i.code === 'struct.sequence.track-failed')).toEqual([]);
    } finally {
      await viewer.dispose();
      await plugin.dispose();
      el.remove();
    }
  });
});

describe('the app: video export (lazy)', () => {
  it('composes it lazy: its stub only (video.export, video.encoders), Export’s Animation output; showing it loads the part', async () => {
    expect(appPluginSpec().extensions?.map((e) => e.id)).toContain('video-export');
    expect(appViewerSpec(readUrlOptions('')).extensions?.map((e) => e.id)).toContain('video-export');
    const el = document.createElement('div');
    document.body.append(el);
    const { plugin, viewer } = await composeApp(el, '', {
      ports: { assets: fixtureAssets(), clock: manualClock(), persistKey: 'struct-viewer-test' },
      canvasHost: null,
    });
    try {
      const info = () => plugin.extensions.list.value.find((e) => e.id === 'video-export');
      expect(info()).toMatchObject({ lazy: true, state: 'stub' });
      expect(plugin.commands.get('video.export')).toBeDefined();
      expect(plugin.commands.get('video.encoders')).toBeDefined();
      expect(viewer.shell.sections('export-output').value.map((s) => [s.id, s.title])).toEqual([
        ['video-export.output.animation', 'Animation'],
      ]);
      // "Export a video…": the Export tab on the Animation side, which loads the extension
      const { flush } = await import('@molstar/ui/dom');
      const { loadAnimationView } = await import('@molstar/video-export-extension/struct-viewer');
      await loadAnimationView();
      expect(await plugin.extensions.load('video-export')).toEqual({ ok: true });
      expect((await viewer.run('view.export', { output: 'video-export.output.animation' })).ok).toBe(true);
      await plugin.settle();
      // the lazy view mounts when its chunk has loaded: waited on, not counted
      await until(() => {
        flush();
        expect(el.querySelector('[data-section="image"]')?.textContent).toContain('Image & animation');
      });
      expect(info()?.state).toBe('loaded');
      const section = el.querySelector<HTMLElement>('[data-section="image"]');
      // no view attached: Render greyed with its reason
      expect(section?.textContent).toContain('No view is attached');
    } finally {
      await viewer.dispose();
      await plugin.dispose();
      el.remove();
    }
  });
});

describe('the app: the data extensions (PDBe, RCSB, wwPDB, Zenodo, G3D, backgrounds)', () => {
  it('composes them: the lazy ones as stubs (their themes, presets, format and commands listed), the backgrounds’ styles offered, Home’s Zenodo section', async () => {
    const ids = appPluginSpec().extensions?.map((e) => e.id);
    expect(ids).toEqual(expect.arrayContaining(['backgrounds', 'pdbe', 'rcsb', 'wwpdb', 'zenodo', 'g3d']));
    expect(appViewerSpec(readUrlOptions('')).extensions?.map((e) => e.id)).toContain('zenodo');
    const el = document.createElement('div');
    document.body.append(el);
    const { plugin, viewer } = await composeApp(el, '', {
      ports: { assets: fixtureAssets(), clock: manualClock(), persistKey: 'struct-viewer-test' },
      canvasHost: null,
    });
    try {
      const state = (id: string) => plugin.extensions.list.value.find((e) => e.id === id)?.state;
      for (const id of ['pdbe', 'rcsb', 'wwpdb', 'zenodo', 'g3d']) expect(state(id), id).toBe('stub');
      const themes = plugin.models.themes.catalog.value.map((t) => t.name);
      expect(themes).toEqual(
        expect.arrayContaining(['pdbe-structure-quality-report', 'rcsb-geometry-quality', 'rcsb-density-fit']),
      );
      const presets = plugin.models.presets.catalog.value.map((x) => x.id);
      expect(presets).toEqual(expect.arrayContaining(['ext:rcsb-geometry-quality', 'ext:wwpdb-chemical-component']));
      expect(plugin.models.formats.value.find((f) => f.id === 'g3d')).toMatchObject({ owner: 'g3d', state: 'lazy' });
      for (const id of ['zenodo.list', 'zenodo.load', 'wwpdb.connections', 'rcsb.select-clashes', 'pdbe.domains'])
        expect(plugin.commands.get(id as never), id).toBeDefined();
      expect(plugin.models.canvas.backgroundStyles.value.map((s) => s.label)).toContain('Purple Nebula Skybox');
      expect(viewer.shell.sections('home-import').value.map((s) => [s.id, s.title])).toEqual([
        ['zenodo.home', 'Load from Zenodo'],
        ['sb-ncbr.home.tunnels', 'Tunnels'],
      ]);
    } finally {
      await viewer.dispose();
      await plugin.dispose();
      el.remove();
    }
  });
});

describe('the app: the analysis extensions (ANVIL, DNATCO, SB NCBR, Kinemage)', () => {
  it('composes them lazy: their stubs’ commands, presets, themes, format and session kinds listed, nothing loaded', async () => {
    const ids = appPluginSpec().extensions?.map((e) => e.id);
    expect(ids).toEqual(expect.arrayContaining(['anvil', 'dnatco', 'sb-ncbr', 'kinemage']));
    expect(appViewerSpec(readUrlOptions('')).extensions?.map((e) => e.id)).toEqual(
      expect.arrayContaining(['anvil', 'sb-ncbr']),
    );
    const el = document.createElement('div');
    document.body.append(el);
    const { plugin, viewer } = await composeApp(el, '', {
      ports: { assets: fixtureAssets(), clock: manualClock(), persistKey: 'struct-viewer-test' },
      canvasHost: null,
    });
    try {
      const state = (id: string) => plugin.extensions.list.value.find((e) => e.id === id)?.state;
      for (const id of ['anvil', 'dnatco', 'sb-ncbr', 'kinemage']) expect(state(id), id).toBe('stub');
      const presets = plugin.models.presets.catalog.value.map((x) => x.id);
      expect(presets).toEqual(
        expect.arrayContaining([
          'ext:anvil-membrane',
          'ext:dnatco-confal-pyramids',
          'ext:dnatco-ntc-tube',
          'ext:sb-ncbr-partial-charges',
          'ext:sb-ncbr-tunnels',
        ]),
      );
      const themes = plugin.models.themes.catalog.value.map((t) => t.name);
      expect(themes).toEqual(expect.arrayContaining(['confal-pyramids', 'ntc-tube', 'sb-ncbr-partial-charges']));
      expect(plugin.models.formats.value.find((f) => f.id === 'KIN')).toMatchObject({
        owner: 'kinemage',
        state: 'lazy',
      });
      for (const id of ['anvil.show', 'anvil.fit', 'dnatco.show', 'sb-ncbr.set-charge-set', 'sb-ncbr.load-tunnels'])
        expect(plugin.commands.get(id as never), id).toBeDefined();
    } finally {
      await viewer.dispose();
      await plugin.dispose();
      el.remove();
    }
  });
});

describe('the app: extensions’ icons', () => {
  type Iconed = { place: string; icon?: string };
  const places = () =>
    (appViewerSpec(readUrlOptions('')).extensions ?? []).flatMap((e) =>
      ('stub' in e ? e.stub.places : e.places).map((p) => [e.id, p as Iconed] as const),
    );

  it('never gives an extension’s canvas toolbar button the open and dock affordance panel-right; the PAE’s is a glyph', () => {
    const buttons = places().filter(([, p]) => p.place === 'canvas-toolbar');
    expect(buttons.map(([id]) => id)).toContain('model-archive');
    for (const [, p] of buttons) {
      expect(p.icon).not.toBe('panel-right');
    }
    expect(buttons.find(([id]) => id === 'model-archive')?.[1].icon?.startsWith('<')).toBe(true);
  });

  it('shows the PAE as one glyph: its toolbar button, stage pane, Scene row and atom menu row', () => {
    const pae = places().filter(([id]) => id === 'model-archive');
    expect(pae.map(([, p]) => p.place).sort()).toEqual([
      'atom-menu',
      'canvas-toolbar',
      'scene-other-row',
      'stage-pane',
    ]);
    expect(new Set(pae.map(([, p]) => p.icon)).size).toBe(1);
    expect(pae[0]![1].icon?.startsWith('<')).toBe(true);
  });
});

describe('the app: status', () => {
  it('is beta: its viewer spec carries the badge Home and Help show (viewer › Home)', () => {
    expect(appViewerSpec({ embedded: false }).badge).toBe('Beta');
  });
});
