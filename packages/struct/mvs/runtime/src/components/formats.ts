/**
 * Copyright (c) 2023-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Adam Midlik <midlik@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { murmurHash3_128_fromBytes } from '@molstar/core/data/util';
import { StringLike } from '@molstar/core/util/string-like';
import { DataFormatProvider } from '@molstar/engine/state/formats/provider';
import { PluginStateObject as SO } from '@molstar/engine/state/objects';
import { Download } from '@molstar/engine/state/transforms/data/fetch';
import { PluginContext } from '@molstar/engine/context';
import { StateAction, StateObjectRef } from '@molstar/core/state';
import { RuntimeContext, Task } from '@molstar/core/task';
import { Asset, type AssetManager } from '@molstar/core/util/assets';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { unzip } from '@molstar/core/util/zip/zip';
import { loadMVS, type MVSLoadOptions } from '@molstar/mvs/load';
import { MVSData } from '@molstar/mvs-builder/mvs-data';
import { MVSTransform } from './annotation-structure-component.js';
import { mapCustomUrls } from '../tree/molstar/custom-urls.js';

/** Plugin state object storing `MVSData` */
export class Mvs extends SO.Create<{ mvsData: MVSData; sourceUrl?: string }>({ name: 'MVS Data', typeClass: 'Data' }) {}

/** Transformer for parsing data in MVSJ format */
export const ParseMVSJ = MVSTransform({
  name: 'mvs-parse-mvsj',
  display: { name: 'MolViewSpec from MVSJ', description: 'Create MolViewSpec view from MVSJ data' },
  from: [SO.Data.String, SO.Data.Binary, SO.Data.Response],
  to: Mvs,
})({
  apply({ a }, plugin: PluginContext) {
    return Task.create('Parse MVSJ', async (ctx) => {
      const mvsData = MVSData.fromMVSJ(StringLike.toString(await SO.Data.readText(ctx, a)));
      const sourceUrl = tryGetDownloadUrl(a, plugin);
      return new Mvs({ mvsData, sourceUrl });
    });
  },
});

/** Transformer for parsing data in MVSX format (= zipped MVSJ + referenced files like structures and annotations) */
export const ParseMVSX = MVSTransform({
  name: 'mvs-parse-mvsx',
  display: { name: 'MolViewSpec from MVSX', description: 'Create MolViewSpec view from MVSX data' },
  from: [SO.Data.Binary, SO.Data.Response],
  to: Mvs,
  params: {
    mainFilePath: PD.Text('index.mvsj'),
  },
})({
  apply({ a, params }, plugin: PluginContext) {
    return Task.create('Parse MVSX file', async (ctx) => {
      const data = await loadMVSX(plugin, ctx, SO.Data.readBytes(a), params.mainFilePath);
      return new Mvs(data);
    });
  },
});

/** Params for the `LoadMvsData` action */
export const LoadMvsDataParams = {
  appendSnapshots: PD.Boolean(false, {
    description: 'If true, add snapshots from MVS into current snapshot list; if false, replace the snapshot list.',
  }),
  keepCamera: PD.Boolean(false, {
    description:
      'If true, any camera positioning from the MVS state will be ignored and the current camera position will be kept.',
  }),
  keepCameraOrientation: PD.Boolean(false, {
    description:
      'If true, any camera orientation from the MVS state will be ignored and the current camera orientation will be kept (camera target position will be loaded from MVS). keepCamera option overrides this.',
  }),
  applyExtensions: PD.Boolean(true, {
    description: 'If true, apply builtin MVS-loading extensions (not a part of standard MVS specification).',
  }),
};

/** State action which loads a MVS view into Mol* */
export const LoadMvsData = StateAction.build({
  display: { name: 'Load MVS Data' },
  from: Mvs,
  params: LoadMvsDataParams,
})(({ a, params }, plugin: PluginContext) =>
  Task.create('Load MVS Data', async () => {
    const { mvsData, sourceUrl } = a.data;
    await loadMVS(plugin, mvsData, {
      appendSnapshots: params.appendSnapshots,
      keepCamera: params.keepCamera,
      keepCameraOrientation: params.keepCameraOrientation,
      sourceUrl: sourceUrl,
      extensions: params.applyExtensions ? undefined : [],
    });
  }),
);

/** Data format provider for MVSJ format.
 * If Visuals:On, it will load the parsed MVS view;
 * otherwise it will just create a plugin state object with parsed data. */
export const MVSJFormatProvider = DataFormatProvider({
  name: 'MVSJ',
  label: 'MVSJ',
  description: 'MVSJ',
  category: 'Miscellaneous',
  stringExtensions: ['mvsj'],
  parse: async (plugin, data) => {
    return plugin.state.data.build().to(data).apply(ParseMVSJ).commit();
  },
  visuals: async (plugin, data) => {
    const ref = StateObjectRef.resolveRef(data);
    const params = PD.getDefaultValues(LoadMvsDataParams);
    return await plugin.state.data.applyAction(LoadMvsData, params, ref).run();
  },
});

/** Data format provider for MVSX format.
 * If Visuals:On, it will load the parsed MVS view;
 * otherwise it will just create a plugin state object with parsed data. */
export const MVSXFormatProvider = DataFormatProvider({
  name: 'MVSX',
  label: 'MVSX',
  description: 'MVSX',
  category: 'Miscellaneous',
  binaryExtensions: ['mvsx'],
  parse: async (plugin, data) => {
    return plugin.state.data.build().to(data).apply(ParseMVSX).commit();
  },
  visuals: MVSJFormatProvider.visuals,
});

/** Parse binary data `data` as MVSX archive,
 * add all contained files to `plugin`'s asset manager,
 * and parse the main file in the archive as MVSJ.
 * Return parsed MVS data and `sourceUrl` for resolution of relative URIs.  */
export async function loadMVSX(
  plugin: PluginContext,
  runtimeCtx: RuntimeContext,
  data: Uint8Array<ArrayBuffer>,
  mainFilePathOrOptions?:
    | string
    | {
        mainFilePath?: string;
        doNotClearAssets?: boolean;
        /**
         * Each file is addressed by its own bytes and path, and the document names it so: one that is the same in the
         * next archive is the same address, not read again. Default: every file by the bytes of the whole archive.
         */
        addressByFile?: boolean;
      },
): Promise<{ mvsData: MVSData; sourceUrl: string; urls: string[] }> {
  // TODO: on next major version, streamline mainFilePathOrOptions
  if (typeof mainFilePathOrOptions === 'string') {
    mainFilePathOrOptions = { mainFilePath: mainFilePathOrOptions };
  }
  const mainFilePath = mainFilePathOrOptions?.mainFilePath ?? 'index.mvsj';
  const doNotClearAssets = mainFilePathOrOptions?.doNotClearAssets ?? false;

  // Ensure at most one generation of MVSX file assets exists in the asset manager.
  // Hopefully, this is a reasonable compromise to ensure MVSX files work in multi-snapshot
  // states.
  if (!doNotClearAssets) clearMVSXFileAssets(plugin);

  const archiveId = `ni,MurmurHash3_128;${murmurHash3_128_fromBytes(data, 42)}`;
  let files: { [path: string]: Uint8Array<ArrayBuffer> };
  try {
    files = (await unzip(runtimeCtx, data.buffer)) as typeof files;
  } catch (err) {
    plugin.log.error('Invalid MVSX file');
    throw err;
  }
  const byFile = typeof mainFilePathOrOptions === 'object' && !!mainFilePathOrOptions.addressByFile;
  const urls: string[] = [];
  const addresses = new Map<string, string>();
  for (const path in files) {
    const id = byFile ? `ni,MurmurHash3_128;${murmurHash3_128_fromBytes(files[path], 42)}` : archiveId;
    const url = arcpUri(id, path);
    urls.push(url);
    addresses.set(arcpUri(archiveId, path), url);
    // (the document itself is read below: held too, a story of 100 MB would stay twice)
    if (path === mainFilePath) continue;
    // Need to use static assets so they persist accross snapsho
    await ensureUrlAsset(plugin.managers.asset, url, files[path], { isFile: true });
  }
  const mainFile = files[mainFilePath];
  if (!mainFile) throw new Error(`File ${mainFilePath} not found in the MVSX archive`);
  const mvsData = MVSData.fromMVSJ(decodeUtf8(mainFile));
  const sourceUrl = arcpUri(archiveId, mainFilePath);
  return { mvsData: byFile ? readdressed(mvsData, sourceUrl, addresses) : mvsData, sourceUrl, urls };
}

/** `data` with each address of a file in `addresses` (as `sourceUrl` resolves it) in its new form. */
function readdressed(data: MVSData, sourceUrl: string, addresses: ReadonlyMap<string, string>): MVSData {
  const at = (url: string) => {
    try {
      return addresses.get(new URL(url, sourceUrl).href) ?? url;
    } catch {
      return url;
    }
  };
  const visit = (value: unknown, key?: string): unknown => {
    if (typeof value === 'string') return key === 'url' || key === 'uri' ? at(value) : value;
    if (key === 'custom') value = mapCustomUrls(value as { [key: string]: unknown }, at);
    if (Array.isArray(value)) return value.map((v) => visit(v));
    if (typeof value !== 'object' || value === null) return value;
    return Object.fromEntries(Object.entries(value).map(([k, v]) => [k, visit(v, k)]));
  };
  return visit(data) as MVSData;
}

export async function loadMVSData(
  plugin: PluginContext,
  data: MVSData | StringLike | Uint8Array<ArrayBuffer>,
  format: 'mvsj' | 'mvsx',
  options?: MVSLoadOptions,
) {
  if (typeof data === 'string' && data.startsWith('base64')) {
    data = Uint8Array.from(atob(data.substring(7)), (c) => c.charCodeAt(0)); // Decode base64 string to Uint8Array
  }

  if (format === 'mvsj') {
    if ((data as Uint8Array).BYTES_PER_ELEMENT && (data as Uint8Array).buffer) {
      data = new TextDecoder().decode(data as Uint8Array); // Decode Uint8Array to string using UTF8
    }

    let mvsData: MVSData;
    if (typeof data === 'string') {
      mvsData = MVSData.fromMVSJ(data);
    } else {
      mvsData = data as MVSData;
    }
    await loadMVS(plugin, mvsData, { sanityChecks: true, sourceUrl: undefined, ...options });
  } else if (format === 'mvsx') {
    if (typeof data === 'string') {
      throw new Error(
        "loadMvsData: if `format` is 'mvsx', then `data` must be a Uint8Array or a base64-encoded string prefixed with 'base64,'.",
      );
    }
    await plugin.runTask(
      Task.create('Load MVSX file', async (ctx) => {
        const parsed = await loadMVSX(plugin, ctx, data as Uint8Array<ArrayBuffer>, {
          doNotClearAssets: options?.appendSnapshots,
        });
        await loadMVS(plugin, parsed.mvsData, { sanityChecks: true, ...options, sourceUrl: parsed.sourceUrl });
      }),
    );
  } else {
    throw new Error(`Unknown MolViewSpec format: ${format}`);
  }

  return data;
}

function clearMVSXFileAssets(plugin: PluginContext) {
  plugin.managers.asset.clearTag('mvsx-file');
}

/** If the PluginStateObject `pso` comes from a Download transform, try to get its `url` parameter. */
function tryGetDownloadUrl(
  pso: SO.Data.String | SO.Data.Binary | SO.Data.Response,
  plugin: PluginContext,
): string | undefined {
  const theCell = plugin.state.data.selectQ((q) => q.ofTransformer(Download)).find((cell) => cell.obj === pso);
  const urlParam = theCell?.transform.params?.url;
  return urlParam ? Asset.getUrl(urlParam) : undefined;
}

/** Return a URI referencing a file within an archive, using ARCP scheme (https://arxiv.org/pdf/1809.06935.pdf).
 * `archiveId` corresponds to the `authority` part of URI (e.g. 'uuid,EYVwjDiZhM20PWbF1OWWvQ' or 'ni,MurmurHash3_128;e6494f6be71f34c556f3de73d306780c')
 * `path` corresponds to the path to a file within the archive */
function arcpUri(archiveId: string, path: string): string {
  return new URL(path, `arcp://${archiveId}/`).href;
}

/** Add a URL asset to asset manager.
 * Skip if an asset with the same URL and bytes already exists (a session may hold others under an archive's address). */
async function ensureUrlAsset(
  manager: AssetManager,
  url: string,
  data: Uint8Array<ArrayBuffer>,
  options?: { isFile?: boolean },
) {
  const asset = Asset.getUrlAsset(manager, url);
  const held = manager.assets.find((a) => Asset.isUrl(a.asset) && a.asset.url === url)?.file;
  if (!held || !(await hasBytes(held, data))) {
    const filename = url.split('/').pop() ?? 'file';
    // We need to mark files as static resources to prevent deleting them
    // when changing state snapshots.
    manager.set(asset, new File([data], filename), options?.isFile ? { isStatic: true, tag: 'mvsx-file' } : undefined);
  }
}

async function hasBytes(file: File, bytes: Uint8Array): Promise<boolean> {
  if (file.size !== bytes.length) return false;
  const held = new Uint8Array(await file.arrayBuffer());
  for (let i = 0; i < held.length; i++) if (held[i] !== bytes[i]) return false;
  return true;
}

/** Decode bytes to text using UTF-8 encoding */
function decodeUtf8(bytes: Uint8Array): string {
  _decoder ??= new TextDecoder();
  return _decoder.decode(bytes);
}
let _decoder: TextDecoder | undefined;
