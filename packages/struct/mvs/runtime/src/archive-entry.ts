/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Asset, type AssetManager } from '@molstar/core/util/assets';

/** The archive (`loadMVSX`'s id) an address is in: `arcp://<id>/<path>`. */
export function archiveOf(address: string | undefined): string | undefined {
  if (!address || !URL.canParse(address)) return undefined;
  const { protocol, host } = new URL(address);
  return protocol === 'arcp:' ? host : undefined;
}

/** A path as people read it (a Mac's zip has its accents apart). */
const decoded = (text: string) => {
  try {
    return decodeURIComponent(text).normalize();
  } catch {
    return text.normalize();
  }
};

/**
 * What `uri`, in a text of the document at `source`, names in the document's own archive, by its whole path (`./`, `../`,
 * which cannot leave the archive, percent-encoding); `'missing'` where the archive has no such file. Undefined: not the
 * archive's to say (the document is of none, or `uri` is an address of its own).
 */
export function archiveEntry(
  assets: Pick<AssetManager, 'assets'>,
  source: string | undefined,
  uri: string,
): File | 'missing' | undefined {
  const archive = archiveOf(source);
  if (archive === undefined) return undefined;
  let at: URL;
  try {
    at = new URL(uri.trim(), source);
  } catch {
    return 'missing';
  }
  if (at.protocol !== 'arcp:') return undefined;
  if (at.host !== archive) return 'missing';
  const root = `arcp://${archive}`;
  // (a name may hold a `?`; else what follows one is no part of it)
  const paths = [decoded(at.href.slice(root.length)), decoded(at.pathname)];
  let found: File | undefined;
  for (const { asset, file } of assets.assets) {
    if (!Asset.isUrl(asset) || !asset.url.startsWith(`${root}/`)) continue;
    const i = paths.indexOf(decoded(asset.url.slice(root.length)));
    if (i === 0) return file;
    if (i > 0) found = file;
  }
  return found ?? 'missing';
}

/** What a bare name (`logo.png`), no path of the archive, is there in any of its folders: how 5.x found every file. */
export function archiveFileByName(
  assets: Pick<AssetManager, 'assets'>,
  source: string | undefined,
  name: string,
): File | undefined {
  const archive = archiveOf(source);
  if (archive === undefined || name.includes('/')) return undefined;
  return assets.assets.find(
    ({ asset, file }) =>
      Asset.isUrl(asset) && asset.url.startsWith(`arcp://${archive}/`) && decoded(file.name) === decoded(name),
  )?.file;
}
