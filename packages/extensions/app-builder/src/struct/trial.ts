/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The package tried before anybody saves it: its scene opened in a second plugin, made as the page's is, which reads the
// packed files alone. What is not there is known by name, from the code that will say so in the page.

import { Asset, type AssetManager, DefaultAssetManager } from '@molstar/core/util/assets';
import type { DataType } from '@molstar/core/util/data-source';
import { type Node, visitTree } from '@molstar/core/repr/tree';
import { Task } from '@molstar/core/task';
import { createStructPlugin, type StructExtension } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import { ensureLookNames } from '@molstar/struct-plugin/extension';
import { ScenePluginSpec } from '@molstar/struct-plugin/mvs';
import { PackedBase } from '@molstar/struct-plugin/packed-base';
import { sessionFeatures } from '@molstar/struct-plugin/session-scene';
import { embeddedSecurityDefaults } from '@molstar/struct-plugin/security/policy';
import type { AppGap } from './types.js';

/** A page's read policy, in Node too, where the default lists no host. */
function asInPage() {
  const { host, person, url, file, link } = embeddedSecurityDefaults();
  const any = <P extends object>(policy: P) => ({ ...policy, hosts: 'any' as const });
  return { host: any(host), person: any(person), url: any(url), file: any(file), link: any(link) };
}

/** The packed files and nothing else, as a page with no network has. */
class OnlyThese extends DefaultAssetManager {
  constructor(private readonly files: ReadonlyMap<string, Uint8Array>) {
    super();
  }

  override resolve<T extends DataType>(
    asset: Asset,
    type: T,
    options?: boolean | AssetManager.ResolveOptions,
  ): Task<Asset.Wrapper<T>> {
    if (Asset.isUrl(asset) && !this.has(asset)) {
      const bytes = this.files.get(asset.url);
      if (!bytes)
        return Task.create('', async () => {
          throw new Error('its file is not in the package');
        });
      this.set(asset, new File([bytes as Uint8Array<ArrayBuffer>], asset.url));
    }
    return super.resolve(asset, type, options);
  }
}

/** The names of what draws the structures, of the scene and of every step. */
function lookNames(root: Node) {
  const names = { representations: new Set<string>(), colorThemes: new Set<string>(), sizeThemes: new Set<string>() };
  const nameOf = (v: unknown) => (v as { name?: unknown } | undefined)?.name;
  visitTree(root, ({ kind, params }) => {
    if (kind !== 'structure-representation-3d' || !params) return;
    for (const [key, into] of [
      ['type', names.representations],
      ['colorTheme', names.colorThemes],
      ['sizeTheme', names.sizeThemes],
    ] as const) {
      const name = nameOf(params[key]);
      if (typeof name === 'string') into.add(name);
    }
  });
  return names;
}

/** What of a session a page made of it does not show; `root` is its tree. */
export async function tryScene(
  session: Uint8Array,
  root: Node,
  files: ReadonlyMap<string, Uint8Array>,
  signal: AbortSignal,
): Promise<AppGap[]> {
  let config: object | undefined;
  const Probe: StructExtension = {
    id: 'app-builder-trial',
    title: 'Trial',
    models: (ctx) => {
      config = ctx.config;
      return {};
    },
  };
  const { features } = ScenePluginSpec();
  const more = (await sessionFeatures()).filter((f) => !features.some((x) => x.id === f.id));
  signal.throwIfAborted();
  // (by an address, as the page does: what a file names is judged otherwise than what a page's script says)
  const at = `${PackedBase}scene.molsx`;
  const plugin = await createStructPlugin(
    {
      features: [...features, ...more],
      extensions: [Probe],
      config: { security: { host: 'embedded', embedded: asInPage() } },
    },
    { assets: () => ({ manager: new OnlyThese(new Map([...files, [at, session]])), disposeWithPlugin: true }) },
  );
  try {
    const r = await plugin.commands.run('session.open', { url: at, confirm: true }, { origin: 'host', signal });
    signal.throwIfAborted();
    if (!r.ok) return [{ what: 'The scene', why: r.message }];
    const gaps = (r.value?.missing ?? []).map(({ what, why }) => ({ what, why }));
    const { representations, colorThemes, sizeThemes } = lookNames(root);
    const unknown = async (names: Parameters<typeof ensureLookNames>[1], what: (name: string) => string) => {
      for (const name of config ? await ensureLookNames(config, names) : [])
        gaps.push({ what: what(name), why: 'nothing in the page draws it' });
    };
    await unknown({ representations: [...representations] }, (n) => `The representation ${n}`);
    await unknown({ colorThemes: [...colorThemes] }, (n) => `The colors ${n}`);
    await unknown({ sizeThemes: [...sizeThemes] }, (n) => `The sizes ${n}`);
    return gaps;
  } finally {
    await plugin.dispose();
  }
}
