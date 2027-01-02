/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// `@molstar/struct-plugin/testing` (plugin › Testing): every test's plugin. The minimal spec plus what a test names,
// Node-safe ports, an asset manager over the repository's fixtures that never reaches the network, a manual clock.
// Node only (it reads the fixtures from disk).

import { readFileSync } from 'node:fs';
import { Asset, type AssetManager, DefaultAssetManager } from '@molstar/core/util/assets';
import { Task } from '@molstar/core/task';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import type { DataType } from '@molstar/core/util/data-source';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CIF } from '@molstar/io/reader/cif';
import { trajectoryFromMmCIF } from '@molstar/model/formats/structure/mmcif';
import { Model, Structure } from '@molstar/model/model/structure';
import { Coordinates, type Frame, Time } from '@molstar/model/model/structure/coordinates';
import { ArrayTrajectory } from '@molstar/model/model/structure/trajectory';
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
export { entitiesCif, hemeCif } from './testing-cifs.js';
export { entryLocation } from './load/entries.js';
// the list of what an app's extensions bring, for the app's test of it (plugin › Reporting › Codes)
export { type BroughtBy, ExtensionRows } from './reporting/brought-by.js';
export { Sel } from './selection/sel.js';

/** The models of an mmCIF, without a plugin. */
export async function modelsOfCif(text: string): Promise<Model[]> {
  const parsed = await CIF.parseText(text).run();
  if (parsed.isError) throw new Error(parsed.message);
  const trajectory = await trajectoryFromMmCIF(parsed.result.blocks[0], parsed.result).run();
  return Array.from({ length: trajectory.frameCount }, (_, i) => trajectory.getFrameAtIndex(i) as Model);
}

/** One structure of several models, of one file or of several. */
export const structureOfModels = (...models: Model[]): Promise<Structure> =>
  Structure.ofTrajectory(new ArrayTrajectory(models), SyncRuntimeContext);

/** Three frames from coordinates that move a model, numbered 0 to 2 whatever its number in the file is. */
export function framesOf(model: Model): Model[] {
  const elementCount = model.atomicHierarchy.atoms._rowCount;
  const zero = new Array(elementCount).fill(0);
  const frame = (i: number): Frame => ({
    elementCount,
    time: Time(i, 'ps'),
    x: zero.map((_, k) => i + k),
    y: zero,
    z: zero,
    xyzOrdering: { isIdentity: true },
  });
  const coordinates = Coordinates.create([0, 1, 2].map(frame), Time(1, 'ps'), Time(0, 'ps'));
  const moved = Model.trajectoryFromModelAndCoordinates(model, coordinates);
  return [0, 1, 2].map((i) => moved.getFrameAtIndex(i) as Model);
}

/** The repository's fixtures (`data/examples`). */
const FixtureDir = new URL('../../../../data/examples/', import.meta.url);

/** No ranges in tests (a pack is read whole, by `resolve`): the default manager's requests would reach the network. */
const noRequests = () => async () => {
  throw new Error('No range requests in tests');
};

/**
 * An asset manager over fixtures only: a URL whose last segment names one of `names` (or `fixture:<name>`; a name in a
 * folder by its last segment) reads that file; any other URL fails at once, never fetched.
 */
class FixtureAssetManager extends DefaultAssetManager {
  override readonly openRequests = noRequests;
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
 * A recording fetch port: each download is recorded in order (`reads`; not a read of what is held), and answered with what `serve` gives for it,
 * as a network read (named by the URL's last segment, its size checked against the read's `maxBytes`); a URL `serve`
 * answers nothing for fails at once, never fetched. A test's server: the URL a load asks for, and a fixture of its kind.
 */
export function recordingAssets(
  serve: (url: string) => Uint8Array | string | undefined,
  /** Each read waits for it before it answers: a slow server. */
  answers?: () => Promise<void>,
): AssetManagerProvider & { readonly reads: readonly string[] } {
  const reads: string[] = [];
  // held bytes are read again from memory, as the engine's manager keeps them (by address)
  const held = new Map<string, number>();
  class RecordingAssetManager extends DefaultAssetManager {
    override readonly openRequests = noRequests;
    override resolve<T extends DataType>(
      asset: Asset,
      type: T,
      options?: boolean | AssetManager.ResolveOptions,
    ): Task<Asset.Wrapper<T>> {
      if (!Asset.isUrl(asset)) return super.resolve(asset, type, options);
      const key = asset.url;
      if (!held.get(key)) reads.push(asset.url);
      const body = serve(asset.url);
      if (body === undefined) {
        return Task.create(`Read ${asset.url}`, async () => {
          throw new Error(`Not served: ${asset.url} (tests never reach the network)`);
        });
      }
      const name = asset.url.split(/[?#]/)[0].split('/').pop() || 'served';
      held.set(key, (held.get(key) ?? 0) + 1);
      return Task.create(`Read ${asset.url}`, async (ctx) => {
        await answers?.();
        const w = await super.resolve(Asset.File(new File([body as BlobPart], name)), type, options).runInContext(ctx);
        let isHeld = true;
        return {
          ...w,
          dispose: () => {
            if (isHeld) held.set(key, held.get(key)! - 1);
            isHeld = false;
            w.dispose();
          },
        };
      });
    }
  }
  return Object.assign(() => ({ manager: new RecordingAssetManager() }), { reads });
}

export { ccp4Map, densityServerCif, densityServerHeader } from './testing-maps.js';
export { cellPackCif, framesSimularium, picksStar } from './testing-picks.js';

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
    import('@molstar/engine/state/actions/structure'),
    import('@molstar/engine/state/actions/volume'),
    import('@molstar/engine/state/actions/file'),
    import('@molstar/engine/state/transforms/data/fetch'),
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

/**
 * What a sequence track says at a position of the band's `unit`-th chain (0-based on its sequence, `label_seq_id - 1`):
 * its `cell` as the lens, a pin and the hover card ask it (plugin › Sequence › Tracks). `item`: a `ranges` track's range
 * there.
 */
export function trackSays(plugin: StructPlugin, track: string, position: number, { unit = 0, item = false } = {}) {
  const cell = plugin.models.sequence.cells?.[track];
  if (!cell) throw new Error(`The band has no words for the track '${track}'`);
  const range = { key: 0, label: '', start: position, end: position + 1 };
  return cell({
    track,
    type: 'test',
    system: `/data/structure/u${unit}`,
    position,
    number: String(position + 1),
    ...(item ? { item: range } : {}),
  });
}
