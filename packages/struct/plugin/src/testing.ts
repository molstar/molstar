/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/struct-plugin/testing` (plugin › Testing): every test's plugin. The minimal spec plus what a test names,
// Node-safe ports, an asset manager over the repository's fixtures that never reaches the network, a manual clock.
// Node only (it reads the fixtures from disk).

import { readFileSync } from 'node:fs';
import { encodeMsgPack } from '@molstar/core/data/msgpack';
import { Asset, type AssetManager, DefaultAssetManager } from '@molstar/core/util/assets';
import { Task } from '@molstar/core/task';
import type { DataType } from '@molstar/core/util/data-source';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import {
  type AssetManagerProvider,
  type ManualClock,
  manualClock,
  type StructMediaPort,
  type StructStorage,
} from './engine/ports.js';
import { createStructPlugin, type StructPlugin, type StructPluginInternals } from './plugin.js';
import type { StructPluginSpec } from './spec.js';
import { MinimalStructPluginSpec } from './spec-minimal.js';

export { manualClock, type ManualClock };

/** The repository's fixtures (`data/examples`). */
const FixtureDir = new URL('../../../../data/examples/', import.meta.url);

/**
 * An asset manager over fixtures only: a URL whose last segment names one of `names` (or `fixture:<name>`; a name in a
 * folder by its last segment) reads that file; any other URL fails at once, never fetched.
 */
class FixtureAssetManager extends DefaultAssetManager {
  readonly #files = new Map<string, Asset.File>();
  constructor(readonly names: readonly string[]) {
    super();
  }

  override resolve<T extends DataType>(
    asset: Asset,
    type: T,
    options?: boolean | AssetManager.ResolveOptions,
  ): Task<Asset.Wrapper<T>> {
    if (!Asset.isUrl(asset)) return super.resolve(asset, type, options);
    const name =
      asset.url
        .replace(/^fixture:/, '')
        .split(/[?#]/)[0]
        .split('/')
        .pop() ?? '';
    // a fixture in a folder (`audio/x.mp3`) is named by its last segment too
    const path = this.names.find((n) => n === name || n.endsWith(`/${name}`));
    if (!path) {
      return Task.create(`Read ${asset.url}`, async () => {
        throw new Error(`Not a fixture: ${asset.url} (tests never reach the network)`);
      });
    }
    let file = this.#files.get(name);
    if (!file) {
      const bytes = readFileSync(new URL(path, FixtureDir));
      file = Asset.File(new File([bytes], name));
      this.#files.set(name, file);
    }
    return super.resolve(file, type, options);
  }
}

/**
 * A recording fetch port: each URL read is recorded in order (`reads`), and answered with what `serve` gives for it,
 * as a network read (named by the URL's last segment, its size checked against the read's `maxBytes`); a URL `serve`
 * answers nothing for fails at once, never fetched. A test's server: the URL a load asks for, and a fixture of its kind.
 */
export function recordingAssets(
  serve: (url: string) => Uint8Array | string | undefined,
): AssetManagerProvider & { readonly reads: readonly string[] } {
  const reads: string[] = [];
  class RecordingAssetManager extends DefaultAssetManager {
    override resolve<T extends DataType>(
      asset: Asset,
      type: T,
      options?: boolean | AssetManager.ResolveOptions,
    ): Task<Asset.Wrapper<T>> {
      if (!Asset.isUrl(asset)) return super.resolve(asset, type, options);
      reads.push(asset.url);
      const body = serve(asset.url);
      if (body === undefined) {
        return Task.create(`Read ${asset.url}`, async () => {
          throw new Error(`Not served: ${asset.url} (tests never reach the network)`);
        });
      }
      const name = asset.url.split(/[?#]/)[0].split('/').pop() || 'served';
      return super.resolve(Asset.File(new File([body as BlobPart], name)), type, options);
    }
  }
  return Object.assign(() => ({ manager: new RecordingAssetManager() }), { reads });
}

/** A Gaussian blob of height `peak` on an n³ grid (x fastest), with its statistics. */
function blob(n: number, peak: number) {
  const values = new Float32Array(n * n * n);
  const c = (n - 1) / 2;
  let min = Infinity;
  let max = -Infinity;
  let sum = 0;
  for (let z = 0, i = 0; z < n; z++)
    for (let y = 0; y < n; y++)
      for (let x = 0; x < n; x++, i++) {
        const d2 = (x - c) ** 2 + (y - c) ** 2 + (z - c) ** 2;
        const v = peak * Math.exp(-d2 / 4);
        values[i] = v;
        min = Math.min(min, v);
        max = Math.max(max, v);
        sum += v;
      }
  const mean = sum / values.length;
  let sq = 0;
  for (const v of values) sq += (v - mean) ** 2;
  return { values, min, max, mean, sigma: Math.sqrt(sq / values.length) };
}

/**
 * A CCP4 map (little endian, mode 2) of a Gaussian blob of height `peak` on an n³ grid (9³: its peak on a grid point),
 * `cell` Å a side: the 1,024-byte header and float32 values.
 */
export function ccp4Map(name: string, o: { n?: number; peak?: number; cell?: number } = {}) {
  const n = o.n ?? 9;
  const cell = o.cell ?? 16;
  const { values, min, max, mean } = blob(n, o.peak ?? 1);
  const bytes = new Uint8Array(1024 + values.byteLength);
  const view = new DataView(bytes.buffer);
  const int = (w: number, v: number) => view.setInt32(w * 4, v, true);
  const float = (w: number, v: number) => view.setFloat32(w * 4, v, true);
  for (const [w, v] of [n, n, n, 2, 0, 0, 0, n, n, n].entries()) int(w, v);
  for (const [w, v] of [cell, cell, cell, 90, 90, 90].entries()) float(10 + w, v);
  int(16, 1);
  int(17, 2);
  int(18, 3);
  float(19, min);
  float(20, max);
  float(21, mean);
  int(22, 1);
  int(23, 0);
  bytes.set([77, 65, 80, 32], 52 * 4); // 'MAP '
  bytes.set([68, 65, 0, 0], 53 * 4); // little endian
  bytes.set(new Uint8Array(values.buffer), 1024);
  return { name, bytes };
}

/**
 * A 1TQN-like mmCIF (plugin › Testing): a protein (chain A, label and author numbers apart), two HEM copies whose
 * label and author chains differ (`B [auth A]`, `F [auth B]`), waters in two chains, and two glycans: one without a
 * description (NAG, NAG, BMA, MAN, MAN: `Man3GlcNAc2`), one described with a xylose and an unknown saccharide.
 */
export function entitiesCif(): string {
  const entities = [
    "1 polymer 'Cytochrome P450 3A4'",
    "2 non-polymer 'PROTOPORPHYRIN IX CONTAINING FE'",
    '3 water water',
    '4 branched ?',
    "5 branched 'xylosylated glycan'",
  ];
  // comp, label_asym, entity, label_seq, auth_asym, auth_seq
  const residues: [string, string, number, string, string, number][] = [
    ['MET', 'A', 1, '1', 'A', 23],
    ['ALA', 'A', 1, '2', 'A', 24],
    ['GLY', 'A', 1, '3', 'A', 25],
    ['HEM', 'B', 2, '.', 'A', 508],
    ['HEM', 'F', 2, '.', 'B', 509],
    ['HOH', 'C', 3, '.', 'A', 601],
    ['HOH', 'C', 3, '.', 'A', 602],
    ['HOH', 'G', 3, '.', 'B', 603],
    ['NAG', 'D', 4, '.', 'A', 701],
    ['NAG', 'D', 4, '.', 'A', 702],
    ['BMA', 'D', 4, '.', 'A', 703],
    ['MAN', 'D', 4, '.', 'A', 704],
    ['MAN', 'D', 4, '.', 'A', 705],
    ['XYS', 'E', 5, '.', 'A', 801],
    ['ZZZ', 'E', 5, '.', 'A', 802],
  ];
  const lines = [
    'data_ENTITIES',
    '_entry.id ENTITIES',
    'loop_',
    '_entity.id',
    '_entity.type',
    '_entity.pdbx_description',
    ...entities,
    'loop_',
    ...['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_comp_id', 'label_asym_id', 'label_entity_id']
      .concat(['label_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'auth_asym_id', 'auth_seq_id', 'pdbx_PDB_model_num'])
      .map((c) => `_atom_site.${c}`),
  ];
  residues.forEach(([comp, asym, entity, seq, auth, authSeq], i) => {
    const group = entity === 1 ? 'ATOM' : 'HETATM';
    const [atom, element] = entity === 1 ? ['CA', 'C'] : entity === 3 ? ['O', 'O'] : ['C1', 'C'];
    const x = (i * 3.8).toFixed(1);
    lines.push(
      `${group} ${i + 1} ${element} ${atom} ${comp} ${asym} ${entity} ${seq} ${x} 0.0 0.0 ${auth} ${authSeq} 1`,
    );
  });
  return `${lines.join('\n')}\n`;
}

/**
 * A density server's answer to a `cell` query (BinaryCIF, its `SERVER` block, then one block a channel: `2FO-FC` and
 * `FO-FC` for X-ray, `EM` otherwise), each a Gaussian blob on an n³ grid: what a `dscif` load reads.
 */
export function densityServerCif(o: { n?: number; channels?: readonly string[] } = {}): Uint8Array {
  const n = o.n ?? 9;
  const { values, min, max, mean, sigma } = blob(n, 1);
  /** A float column: its values as little-endian float32 bytes (the reader's `ByteArray`, type 32). */
  const column = (name: string, data: ArrayLike<number>) => {
    const f = Float32Array.from(data);
    return {
      name,
      data: { encoding: [{ kind: 'ByteArray', type: 32 }], data: new Uint8Array(f.buffer) },
      mask: null,
    };
  };
  const vector = (name: string, v: readonly number[]) => v.map((x, i) => column(`${name}[${i}]`, [x]));
  const info = [
    column('name', [0]),
    ...vector('axis_order', [0, 1, 2]),
    ...vector('origin', [0, 0, 0]),
    ...vector('dimensions', [1, 1, 1]),
    column('sample_rate', [1]),
    ...vector('sample_count', [n, n, n]),
    column('spacegroup_number', [1]),
    ...vector('spacegroup_cell_size', [16, 16, 16]),
    ...vector('spacegroup_cell_angles', [90, 90, 90]),
    ...(['mean', 'sigma', 'min', 'max'] as const).flatMap((k) => {
      const v = { mean, sigma, min, max }[k];
      return [column(`${k}_source`, [v]), column(`${k}_sampled`, [v])];
    }),
  ];
  const block = (header: string) => ({
    header,
    categories: [
      { name: '_volume_data_3d_info', rowCount: 1, columns: info },
      { name: '_volume_data_3d', rowCount: values.length, columns: [column('values', values)] },
    ],
  });
  const channels = o.channels ?? ['2FO-FC', 'FO-FC'];
  return encodeMsgPack({
    version: '0.3.0',
    encoder: 'struct-plugin testing',
    dataBlocks: [{ header: 'SERVER', categories: [] }, ...channels.map(block)],
  });
}

/** An asset manager over fixtures only (`data/examples/<name>`). */
export function fixtureAssets(...names: string[]): AssetManagerProvider {
  return () => ({ manager: new FixtureAssetManager(names) });
}

export interface TestStructPluginOptions {
  /** Features beside the minimal spec's (after them), or the whole list with `replace`. */
  readonly features?: StructPluginSpec['features'];
  readonly replace?: boolean;
  readonly extensions?: StructPluginSpec['extensions'];
  readonly config?: StructPluginSpec['config'];
  readonly overrides?: StructPluginSpec['overrides'];
  /** The fixtures its URLs may read. */
  readonly fixtures?: readonly string[];
  readonly clock?: ManualClock;
  /** What is kept between plugins (one `MemoryStorageArea` shared by several): in memory for the run by default. */
  readonly storage?: StructStorage;
  /** The media port (a fake player); none by default, as headless. */
  readonly media?: StructMediaPort;
  /** The assets port (`recordingAssets`); default the fixtures'. */
  readonly assets?: AssetManagerProvider;
}

/** The minimal spec plus what a test names, Node-safe ports, fixture assets, a manual clock. */
export function testStructPlugin(options: TestStructPluginOptions = {}): Promise<StructPlugin> {
  const minimal = MinimalStructPluginSpec();
  const features = options.replace ? [...(options.features ?? [])] : [...minimal.features, ...(options.features ?? [])];
  return createStructPlugin(
    {
      features,
      ...(options.extensions ? { extensions: [...options.extensions] } : {}),
      // the tests' read policy (plugin › Security › Defaults): the fixture adapter's locations, never the network
      config: { ...options.config, security: { host: 'test', ...options.config?.security } },
      ...(options.overrides ? { overrides: options.overrides } : {}),
    },
    {
      assets: options.assets ?? fixtureAssets(...(options.fixtures ?? [])),
      clock: options.clock ?? manualClock(),
      ...(options.storage ? { storage: options.storage } : {}),
      ...(options.media ? { media: options.media } : {}),
    },
  );
}

/**
 * v5's load actions' params over a plugin's engine (`DownloadStructure`, `DownloadDensity`, `OpenFiles`,
 * `DownloadFile`, `LoadTrajectory`, the root's `Download` transformer), by the command that carries each: what a test
 * compares the loads' params and Home's wells with, field by field (plugin › Loading › Params).
 */
export async function v5LoadActionParams(plugin: StructPlugin): Promise<Record<string, PD.Params>> {
  const engine = (plugin as StructPluginInternals).host.engine;
  const [structure, volume, file, fetch] = await Promise.all([
    import('@molstar/plugin/state/actions/structure'),
    import('@molstar/plugin/state/actions/volume'),
    import('@molstar/plugin/state/actions/file'),
    import('@molstar/plugin/state/transforms/data/fetch'),
  ]);
  const of = (a: { definition: { params?: (a: never, ctx: never) => unknown } }) =>
    (a.definition.params?.(undefined as never, engine as never) ?? {}) as PD.Params;
  return {
    'data.load-entry': of(structure.DownloadStructure),
    'data.load-volume': of(volume.DownloadDensity),
    'data.load-files': of(file.OpenFiles),
    'data.load-url': of(file.DownloadFile),
    'data.load-trajectory': of(structure.LoadTrajectory),
    'data.download': of(fetch.Download),
  };
}
