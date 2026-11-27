/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The app's URL (F-URL-1, F-URL-3; viewer › The app): what it loads after ready, in a fixed order, as origin
// `url`, and the UI options. So far `?snapshot-url=` (a saved state: the Snapshots tab's share link, v5's), `?pdb=`
// (database ids, comma or space separated) and `?embedded=1`; the other parameters land with their lanes, each in its
// place in the order.

import type { StructPlugin } from '@molstar/struct-plugin';

export interface UrlOptions {
  /** A saved state to open first (`?snapshot-url=`, v5's; a share link's): `session.open { url }`. */
  readonly snapshotUrl?: string;
  /** Database ids to load (`?pdb=1cbs,4hhb`). */
  readonly pdb: readonly string[];
  /** The embedded layout (`?embedded=1`): the host's option, never the size's. */
  readonly embedded: boolean;
}

/** Reads the query string; invalid values are ignored. */
export function readUrlOptions(search: string): UrlOptions {
  const q = new URLSearchParams(search);
  const pdb = (q.get('pdb') ?? '')
    .split(/[\s,]+/)
    .map((s) => s.trim())
    .filter((s) => /^[0-9a-z]{4}$|^pdb_[0-9a-z]{8}$/i.test(s));
  const embedded = ['1', 'true', 'on'].includes((q.get('embedded') ?? '').toLowerCase());
  const snapshotUrl = q.get('snapshot-url')?.trim();
  return { ...(snapshotUrl ? { snapshotUrl } : {}), pdb, embedded };
}

/** Runs the URL's loads in their order (F-URL-1); true when one ran. A failure is the status line's. */
export async function runUrlLoads(plugin: StructPlugin, options: UrlOptions): Promise<boolean> {
  let ran = false;
  // F-URL-1's order: snapshot, structure URL, MolViewSpec, database ids, any URL, SeqViewSpec (the snapshot and the ids
  // so far)
  if (options.snapshotUrl) {
    // read through the policy as the URL's (a state server, any public host by the app's policy)
    await (plugin.commands as unknown as UntypedRun).run(
      'session.open',
      { url: options.snapshotUrl },
      { origin: 'url' },
    );
    ran = true;
  }
  if (options.pdb.length) {
    await plugin.api.data.loadEntry({ source: 'pdb', ids: options.pdb }, { origin: 'url' });
    ran = true;
  }
  return ran;
}

interface UntypedRun {
  run(id: string, args: object, options: { origin: 'url' }): Promise<unknown>;
}
