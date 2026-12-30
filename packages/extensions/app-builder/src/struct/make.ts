/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A page made of the scene as it is now (the package's `_spec`, From the viewer): the session, the files it reads beside it
// in the page's table, Mol*'s own file, and a page and a script to go on from.

import { Asset, type AssetManager } from '@molstar/core/util/assets';
import type { Node } from '@molstar/core/repr/tree';
import { PLUGIN_VERSION } from '@molstar/engine/version';
import type { PluginContext } from '@molstar/engine/context';
import { codedError, type SavedFile, type StructExtensionContext } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import { keysOf, withoutPassword } from '@molstar/struct-plugin/extension';
import { sessionReads, sessionTree } from '@molstar/struct-plugin/session-io';
import {
  type DataFile,
  DataFolder,
  dataTable,
  exportNote,
  inlinePage,
  mediaType,
  MolstarScripts,
  NoteFile,
  sceneFiles,
  sizeForScene,
  StoryScripts,
  templateFiles,
  zipFiles,
} from '../index.js';
import { tryScene } from './trial.js';
import type { AppExportArgs, AppExportOptions, AppGap, AppItem, AppPackage } from './types.js';

export interface MakeHost {
  readonly ctx: StructExtensionContext;
  readonly engine: PluginContext;
  /** What the run reads through, judged as it is. */
  readonly assets: AssetManager;
}

const Session = './scene.molsx';
const encode = (text: string) => new TextEncoder().encode(text);
const decode = (bytes: Uint8Array) => new TextDecoder().decode(bytes);
const messageOf = (e: unknown) => (e instanceof Error ? e.message : String(e));

/** Of an address, the file's name; its host where it has none. */
function fileName(address: string): string {
  const { pathname, host } = new URL(address);
  return pathname.split('/').filter(Boolean).pop() ?? host;
}

/** Mol*'s file for a page, by its place in the package. */
function runtimeAddress(place: string, { runtime }: AppExportOptions): string {
  if (runtime !== undefined) {
    const folder = new URL(runtime.replace(/\/?$/, '/'), globalThis.document?.baseURI);
    return new URL(place, folder).href;
  }
  const isStory = Object.values(StoryScripts).includes(place);
  const of = isStory ? '@molstar/mvs-stories' : 'molstar';
  const folder = isStory ? 'build' : 'build/view';
  return `https://cdn.jsdelivr.net/npm/${of}@${PLUGIN_VERSION}/${folder}/${place.split('/').pop()}`;
}

/** The files of a person's that the session holds, from its index. */
function ownFiles(root: Node): AppItem[] {
  const assets = root.children?.find((c) => c.kind === 'assets')?.children ?? [];
  return assets.flatMap(({ params }): AppItem[] => {
    if (params?.source !== 'file' || !params.held) return [];
    const { name, size, address } = params as { name?: string; size?: number; address?: string };
    return [
      {
        name: name || 'Data with no name',
        size: size ?? 0,
        kind: 'file',
        ...(address ? { address } : { isOwn: true as const }),
      },
    ];
  });
}

export async function makeApp(
  { ctx, engine, assets }: MakeHost,
  { format = 'zip', title: given }: AppExportArgs,
  options: AppExportOptions,
  signal: AbortSignal,
  onProgress: (label: string) => void,
): Promise<AppPackage> {
  // 1. The scene as it is
  onProgress('Saving the scene');
  const saved = await ctx.commands.run(
    'session.save',
    { form: 'archive', ...(given?.trim() ? { title: given.trim() } : {}) },
    { signal, quiet: true },
  );
  if (!saved.ok) throw codedError(saved.code ?? 'failed', saved.message);
  const session = (saved.value as SavedFile).bytes;
  const root = await sessionTree(session);
  const steps = root.children?.find((c) => c.kind === 'snapshots')?.children?.length ?? 0;
  const said = root.params?.title;
  const loaded = ctx.models.scene.roots.value.map((r) => r.label).join(', ');
  const title = (typeof said === 'string' && said.trim()) || loaded || 'A scene';

  // 2. What it reads: as it is held here, else read again by the policy that let it be read
  onProgress('Reading its files');
  const read = async (address: string): Promise<Uint8Array> => {
    const held = engine.managers.asset.assets.find(
      ({ asset }) => Asset.isUrl(asset) && withoutPassword(asset.url) === address,
    );
    if (held) return new Uint8Array(await held.file.arrayBuffer());
    const file = await engine.runTask(assets.resolve(Asset.Url(address), 'binary', { signal }));
    try {
      return file.data.slice();
    } finally {
      file.dispose();
    }
  };
  const { addresses, told, servers } = sessionReads(root);
  const gaps: AppGap[] = servers.map((server) => ({
    what: `The map from ${new URL(server).host}`,
    why: 'it is read in parts, so it is drawn only with a network',
  }));
  const files = new Map<string, Uint8Array>();
  const items: AppItem[] = [{ name: 'The scene', size: session.length, kind: 'scene' }, ...ownFiles(root)];
  await Promise.all(
    [...addresses, ...told].map(async (address) => {
      try {
        files.set(address, await read(address));
      } catch (e) {
        signal.throwIfAborted();
        gaps.push({ what: fileName(address), why: `it could not be read (${messageOf(e)})` });
      }
    }),
  );
  for (const [address, { length }] of files) {
    const keys = keysOf(address);
    items.push({ name: fileName(address), size: length, kind: 'file', address, ...(keys.length ? { keys } : {}) });
  }

  // 3. What draws it
  onProgress('Reading Mol*');
  const size = sizeForScene(root);
  const place = (steps ? StoryScripts : MolstarScripts)[size];
  const from = runtimeAddress(place, options);
  const script = await read(from).catch((e) => {
    signal.throwIfAborted();
    throw codedError('struct.app.no-runtime', `Mol*'s file for a page could not be read from ${from}: ${messageOf(e)}`);
  });
  const licences = await read(new URL('THIRD-PARTY-LICENSES.txt', from).href).catch(() => undefined);
  signal.throwIfAborted();
  items.push({ name: 'Mol*', size: script.length, kind: 'molstar' });

  // 4. Whether it is whole
  onProgress('Trying the page');
  gaps.push(...(await tryScene(session, root, files, signal)));

  // 5. The page
  onProgress('Packing');
  const page = { title, scene: Session.slice(2) };
  const made: Files = new Map(
    Object.entries(
      steps
        ? templateFiles('story', { version: PLUGIN_VERSION, story: page, packed: size })
        : sceneFiles(page, { version: PLUGIN_VERSION, packed: size }),
    ).map(([name, text]) => [name, encode(text)]),
  );
  const data: DataFile[] = [{ address: Session, bytes: session }].concat(
    [...files].map(([address, bytes]) => ({ address, bytes, type: mediaType(address) })),
  );
  for (const [name, bytes] of dataTable(data, 'file').files) made.set(`${DataFolder}/${name}`, bytes);
  made.set(place, script);
  const licence = `Mol*: MIT, https://molstar.org\n\n${licences ? decode(licences) : ''}`;
  const name = title.replace(/[^\p{L}\p{N}_-]+/gu, '-').replace(/^-+|-+$/g, '') || 'scene';
  if (format === 'html') {
    const { html } = await inlinePage(decode(made.get('index.html')!), async (path) => made.get(path));
    const whole = `${html}\n<!--\n${licence.replace(/-(?=-)/g, '- ')}\n-->\n`;
    return { file: { name: `${name}.html`, bytes: encode(whole), type: 'text/html' }, title, steps, items, gaps };
  }
  made.set('LICENSES.txt', encode(licence));
  made.set(NoteFile, encode(exportNote({ hasSteps: !!steps, molstar: size, data: data.map((d) => d.address) })));
  return {
    file: { name: `${name}.zip`, bytes: await zipFiles(made), type: 'application/zip' },
    title,
    steps,
    items,
    gaps,
  };
}

type Files = Map<string, Uint8Array>;
