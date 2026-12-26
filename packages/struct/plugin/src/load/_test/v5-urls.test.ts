/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { Task } from '@molstar/core/task';
import { Asset } from '@molstar/core/util/assets';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { DownloadStructure } from '@molstar/engine/state/actions/structure';
import { DownloadDensity } from '@molstar/engine/state/actions/volume';
import { VolumeConfigDefaults } from '../../features/volume/config.js';
import type { StructPlugin, StructPluginInternals } from '../../plugin.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { testStructPlugin } from '../../testing.js';
import { DataConfigDefaults } from '../config.js';
import { entryLocation } from '../entries.js';

// The plugin's entry URLs against v5's own builders (plugin › Loading › Entries): v5's `DownloadStructure` and
// `DownloadDensity` are run over the plugin's engine, their downloads recorded and stopped before any read; every
// source, server, variant, encoding, map type and detail compared with `entryLocation` for the same params.

let plugin: StructPlugin;
let engine: StructPluginInternals['host']['engine'];
beforeAll(async () => {
  plugin = await testStructPlugin({ features: DefaultStructPluginSpec().features, replace: true });
  engine = (plugin as StructPluginInternals).host.engine;
});
afterAll(async () => {
  vi.restoreAllMocks();
  await plugin?.dispose();
});

/** A download v5's action asked for: its URL, binary flag and name. */
interface V5Download {
  url: string;
  binary: boolean;
  label: string | undefined;
}

/** The AlphaFold DB index v5 reads first answers with these file addresses. */
const AfdbFiles = {
  bcifUrl: 'https://alphafold.example/AF-Q8W3K0-F1.bcif',
  cifUrl: 'https://alphafold.example/AF.cif',
};

/** Runs a v5 action with `source` (its case's defaults merged with `over`); the downloads it asks for, never read. */
async function v5Downloads(
  action: typeof DownloadStructure | typeof DownloadDensity,
  name: string,
  over: (defaults: any) => any,
): Promise<{ downloads: V5Download[]; fetched: string[] }> {
  const params = (action.definition.params as (a: never, ctx: never) => PD.Params)(undefined as never, engine as never);
  const source = params.source as PD.Mapped<any>;
  const defaults = (source.map(name) as PD.Group<any>).defaultValue;
  const downloads: V5Download[] = [];
  const fetched: string[] = [];
  const stop = new Error('recorded');
  const record = (p: { url: string | Asset.Url; isBinary?: boolean; label?: string }) => {
    downloads.push({ url: Asset.getUrl(p.url), binary: !!p.isBinary, label: p.label });
    throw stop;
  };
  const download = vi.spyOn(engine.builders.data, 'download').mockImplementation(record as never);
  const blob = vi.spyOn(engine.builders.data, 'downloadBlob').mockImplementation(((p: { sources: any[] }) => {
    for (const s of p.sources) downloads.push({ url: Asset.getUrl(s.url), binary: !!s.isBinary, label: undefined });
    throw stop;
  }) as never);
  const fetch = vi.spyOn(engine, 'fetch').mockImplementation(((p: { url: string }) => {
    fetched.push(p.url);
    return Task.create('index', async () => [AfdbFiles]);
  }) as never);
  try {
    const value = { source: { name, params: over(structuredClone(defaults)) } };
    await engine.runTask(engine.state.data.applyAction(action as never, value)).catch((e: unknown) => {
      if (e !== stop && !String(e).includes('recorded')) throw e;
    });
  } finally {
    download.mockRestore();
    blob.mockRestore();
    fetch.mockRestore();
  }
  return { downloads, fetched };
}

const entries = DataConfigDefaults().data.entries;
const volumes = VolumeConfigDefaults().data.volume.sources;

/** v5's structure case → the plugin's source, its args, and the id. */
interface StructureCase {
  readonly v5: string;
  readonly source: string;
  readonly id: string;
  readonly over: (d: any) => any;
  readonly args: object;
}

const withId =
  (id: string, f: (p: any) => void = () => {}) =>
  (d: any) => {
    if (d.provider) d.provider.id = id;
    else d.id = id;
    f(d);
    return d;
  };

const StructureCases: StructureCase[] = [
  ...(['updated-bcif', 'updated', 'archival'] as const).map((variant) => ({
    v5: `pdb · PDBe · ${variant}`,
    source: 'pdb',
    id: '1TQN',
    over: withId('1TQN', (d) => {
      d.provider.server = { name: 'pdbe', params: { variant } };
    }),
    args: { provider: 'pdbe', variant },
  })),
  ...(['bcif', 'cif'] as const).map((encoding) => ({
    v5: `pdb · RCSB · ${encoding}`,
    source: 'pdb',
    id: '1tqn',
    over: withId('1tqn', (d) => {
      d.provider.server = { name: 'rcsb', params: { encoding } };
    }),
    args: { provider: 'rcsb', encoding },
  })),
  {
    v5: 'pdb · PDBj',
    source: 'pdb',
    id: '1TQN',
    over: withId('1TQN', (d) => {
      d.provider.server = { name: 'pdbj', params: {} };
    }),
    args: { provider: 'pdbj' },
  },
  ...(['bcif', 'cif'] as const).flatMap((encoding) =>
    ['8zzc', 'pdb_00008zzc', '00000012', 'PDBDEV_00000012'].map((id) => ({
      v5: `pdb-ihm · ${encoding} · ${id}`,
      source: 'pdb-ihm',
      id,
      over: withId(id, (d) => {
        d.provider.encoding = encoding;
      }),
      args: { encoding },
    })),
  ),
  {
    v5: 'pdb · PDBj · extended id',
    source: 'pdb',
    id: 'pdb_00001tqn',
    over: withId('pdb_00001tqn', (d) => {
      d.provider.server = { name: 'pdbj', params: {} };
    }),
    args: { provider: 'pdbj' },
  },
  { v5: 'swissmodel', source: 'swissmodel', id: 'q9y2i8', over: withId('q9y2i8'), args: {} },
  { v5: 'modelarchive', source: 'model-archive', id: 'MA-BAK-CEPC-0003', over: withId('MA-BAK-CEPC-0003'), args: {} },
  { v5: 'pubchem', source: 'pubchem', id: '2244', over: withId('2244'), args: {} },
];

describe("data.load-entry's URLs are v5's DownloadStructure's", () => {
  it.each(StructureCases)('$v5', async (c) => {
    const name = c.v5.split(' · ')[0];
    const { downloads } = await v5Downloads(DownloadStructure, name, c.over);
    expect(downloads).toHaveLength(1);
    const ours = entryLocation(entries[c.source], c.id, c.args, 'pdbe')!;
    expect({ url: ours.url, binary: ours.binary, label: ours.label }).toEqual(downloads[0]);
  });

  it.each(['bcif', 'cif'] as const)(
    'alphafolddb · %s: the prediction index read first, its file the download',
    async (encoding) => {
      const { downloads, fetched } = await v5Downloads(
        DownloadStructure,
        'alphafolddb',
        withId('af-q8w3k0-f1-v6', (d) => {
          d.provider.encoding = encoding;
        }),
      );
      const ours = entryLocation(entries.afdb, 'af-q8w3k0-f1-v6', { encoding }, 'pdbe')!;
      expect(ours.url).toBe(fetched[0]);
      const field = ours.index as keyof typeof AfdbFiles;
      expect(downloads[0]).toEqual({ url: AfdbFiles[field], binary: ours.binary, label: ours.label });
    },
  );

  it('the default source and server are v5’s: PDB at PDBe, Updated (bcif), 1tqn', async () => {
    const { downloads } = await v5Downloads(DownloadStructure, 'pdb', (d) => d);
    const ours = entryLocation(entries.pdb, entries.pdb.id!.example!, {}, 'pdbe')!;
    expect({ url: ours.url, binary: ours.binary, label: ours.label }).toEqual(downloads[0]);
  });
});

/** v5's density case → the plugin's source and args. */
const DensityCases = [
  ...(['2fofc', 'fofc'] as const).map((type) => ({
    name: `pdb-xray · ${type}`,
    source: 'pdb-xray',
    id: '1TQN',
    over: (d: any) => ({ ...d, provider: { ...d.provider, id: '1TQN' }, type }),
    args: { type },
    detail: 3,
  })),
  ...['pdb-xray-ds', 'pdb-emd-ds'].flatMap((source) =>
    ['pdbe', 'rcsb'].flatMap((server) =>
      [0, 3, 6].map((detail) => {
        const id = source === 'pdb-emd-ds' ? 'EMD-8004' : '1TQN';
        return {
          name: `${source} · ${server} · detail ${detail}`,
          source,
          id,
          over: (d: any) => ({ ...d, provider: { id, server }, detail }),
          args: { provider: server },
          detail,
        };
      }),
    ),
  ),
];

describe("data.load-volume's URLs are v5's DownloadDensity's", () => {
  it.each(DensityCases)('$name', async (c) => {
    const { downloads } = await v5Downloads(DownloadDensity, c.source, c.over);
    expect(downloads).toHaveLength(1);
    const ours = entryLocation(volumes[c.source], c.id, c.args, 'pdbe', { detail: c.detail })!;
    expect({ url: ours.url, binary: ours.binary, label: ours.label }).toEqual(downloads[0]);
  });

  it("the default is v5's: PDB X-ray maps, 2Fo-Fc, 1tqn", async () => {
    const { downloads } = await v5Downloads(DownloadDensity, 'pdb-xray', (d) => d);
    const ours = entryLocation(volumes['pdb-xray'], volumes['pdb-xray'].id!.example!, {}, 'pdbe')!;
    expect({ url: ours.url, binary: ours.binary, label: ours.label }).toEqual(downloads[0]);
  });
});

describe('the tables cover every v5 source', () => {
  const v5Sources = (action: typeof DownloadStructure | typeof DownloadDensity) => {
    const params = (action.definition.params as (a: never, ctx: never) => PD.Params)(
      undefined as never,
      engine as never,
    );
    return (params.source as PD.Mapped<any>).select.options.map((o) => o[0] as string).filter((k) => k !== 'url');
  };

  it('DownloadStructure: each source but the URL (the Load file well) has its rows, MOL read for PubChem', () => {
    const covered = new Set([...StructureCases.map((c) => c.v5.split(' · ')[0]), 'alphafolddb']);
    expect(v5Sources(DownloadStructure).sort()).toEqual([...covered].sort());
  });

  it('DownloadDensity: each source but the URL has its rows', () => {
    expect(v5Sources(DownloadDensity).sort()).toEqual([...new Set(DensityCases.map((c) => c.source))].sort());
  });
});
