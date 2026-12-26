/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// v5's loading calls as data (viewer › Hosts › Loads): what a URL, an attribute or a host's call loads, the command of
// each, and their run in order. Apart from `host.ts`, which makes the viewer: the canvas alone (`canvas.ts`) loads by the
// same calls.

import type { StructPlugin, StructResult } from '@molstar/struct-plugin';

/** v5's default state server (`PluginConfig.State.DefaultServer`): where `snapshot-id` reads a saved state. */
export const DefaultStateServer = 'https://webchem.ncbr.muni.cz/molstar-state';

/** The servers of `StructHostOptions` some loads read from. */
export interface StructHostLoadServers {
  readonly emdbProvider?: string;
  readonly stateServer?: string;
}

/** A structure load's modifiers (the URL's `assembly`, `all-models`). */
export interface StructHostLoadOptions {
  readonly assembly?: string;
  readonly hierarchy?: 'default' | 'model' | 'all-models';
}

/** One of v5's loading calls, as data (viewer › Hosts › Loads): what a URL, an attribute or a host's call loads. */
export type StructHostLoad =
  /** v5's `loadSnapshotFromUrl` (any of its types: the bytes tell), `setRemoteSnapshot` (`id` on the state server). */
  | { readonly kind: 'snapshot'; readonly url: string }
  | { readonly kind: 'snapshot-id'; readonly id: string }
  /** v5's `loadStructureFromUrl` and `loadUrl`: `data.load-url` (no format: detected). */
  | ({
      readonly kind: 'url';
      readonly url: string;
      readonly format?: string;
      readonly binary?: boolean;
    } & StructHostLoadOptions)
  /** v5's `loadMvsFromUrl`, `loadMvsData` (`.mvsx` data as bytes, or base64 text after `base64,`). */
  | { readonly kind: 'mvs'; readonly url: string; readonly format?: 'mvsj' | 'mvsx' }
  | { readonly kind: 'mvs-data'; readonly data: string | Uint8Array; readonly format?: 'mvsj' | 'mvsx' }
  /** v5's `loadPdb`, `loadPdbIhm`, `loadAlphaFoldDb`, `loadModelArchive`: `data.load-entry`. */
  | ({ readonly kind: 'entry'; readonly source: string; readonly ids: readonly string[] } & StructHostLoadOptions)
  /** v5's `loadEmdb` (the EMD density server, `emdbProvider`'s): `data.load-volume`. */
  | { readonly kind: 'emdb'; readonly id: string; readonly detail?: number };

const modifiers = (l: StructHostLoadOptions) => ({
  ...(l.assembly ? { assembly: l.assembly } : {}),
  ...(l.hierarchy ? { hierarchy: l.hierarchy } : {}),
});

/** `mvsx` data given as text: base64 after `base64,` (v5's `loadMvsData`). */
function mvsData(data: string | Uint8Array, format: 'mvsj' | 'mvsx' | undefined): string | Uint8Array {
  if (typeof data !== 'string' || format !== 'mvsx') return data;
  const b64 = data.startsWith('base64,') ? data.slice(7) : data;
  let bytes: string;
  try {
    bytes = atob(b64);
  } catch {
    throw new Error('mvs-data is not base64 (an .mvsx as text is base64 after "base64,")');
  }
  return Uint8Array.from(bytes, (c) => c.charCodeAt(0));
}

/** The command and args of one load (exported for the URL's table test). */
export function hostLoadCommand(
  load: StructHostLoad,
  o: StructHostLoadServers = {},
): { readonly command: string; readonly args: object } {
  switch (load.kind) {
    case 'snapshot':
      return { command: 'session.open', args: { url: load.url } };
    case 'snapshot-id':
      return {
        command: 'session.open',
        args: { url: `${o.stateServer ?? DefaultStateServer}/get/${encodeURIComponent(load.id)}` },
      };
    case 'url':
      return {
        command: 'data.load-url',
        args: {
          url: load.url,
          ...(load.format ? { format: load.format } : {}),
          ...(load.binary !== undefined ? { binary: load.binary } : {}),
          ...modifiers(load),
        },
      };
    case 'mvs':
      return { command: 'data.load-mvs', args: { url: load.url } };
    case 'mvs-data':
      return { command: 'data.load-mvs', args: { data: mvsData(load.data, load.format) } };
    case 'entry':
      return { command: 'data.load-entry', args: { source: load.source, ids: load.ids, ...modifiers(load) } };
    case 'emdb':
      return {
        command: 'data.load-volume',
        args: {
          source: 'pdb-emd-ds',
          id: load.id,
          ...(o.emdbProvider ? { provider: o.emdbProvider } : {}),
          ...(load.detail !== undefined ? { detail: load.detail } : {}),
        },
      };
  }
}

/**
 * Runs the loads in their order (F-URL-1), each as `origin` (`url` from the URL, `host` from a host's call), one after
 * the other; a failure is the status line's and the next still runs. The results, in order.
 */
export async function runHostLoads(
  plugin: StructPlugin,
  loads: readonly StructHostLoad[],
  options: StructHostLoadServers & { readonly origin?: 'url' | 'host' } = {},
): Promise<StructResult[]> {
  const results: StructResult[] = [];
  for (const load of loads) {
    // one load's error is its own (bad base64, a run that throws): said in the log, the next still runs, never a reject
    try {
      const { command, args } = hostLoadCommand(load, options);
      results.push(
        await (plugin.commands as unknown as UntypedRun).run(command, args, { origin: options.origin ?? 'host' }),
      );
    } catch (e) {
      const message = `Could not load ${load.kind}: ${e instanceof Error ? e.message : String(e)}`;
      plugin.models.log.write({ text: message, kind: 'error', source: options.origin ?? 'host' });
      results.push({ ok: false, code: 'invalid', message });
    }
  }
  return results;
}

interface UntypedRun {
  run(id: string, args: object, options: { origin: 'url' | 'host' }): Promise<StructResult>;
}
