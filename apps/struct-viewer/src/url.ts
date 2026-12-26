/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The app's URL (F-URL-1…3; viewer › Hosts › Parameters, viewer › The app): v5's viewer parameters read by the hosts'
// one reader (`readHostParams`) into the options the composition takes and the loads it runs after ready, in their
// fixed order, as origin `url`. What the URL says that is not read is said once in the log, never dropped silently.

import type { StructPlugin } from '@molstar/struct-plugin';
import { type HostParams, meantParam, queryParams, readHostParams } from '@molstar/struct-viewer/host-params';
import { runHostLoads } from '@molstar/struct-viewer/host';

/** The URL's options and loads. */
export interface UrlOptions extends HostParams {
  /** The embedded layout (`?embedded=1`): the host's option, never the size's. */
  readonly embedded: boolean;
}

/**
 * Reads the query string as v5's page did (`queryParams`: a `+` stays a `+`); invalid values and unknown names are
 * listed (`problems`, `unknown`), never applied.
 */
export function readUrlOptions(search: string): UrlOptions {
  const params = readHostParams(queryParams(search));
  return { ...params, embedded: !!params.options.embedded };
}

/** What the URL said that was not read: one warning in the log, naming each (F-URL-2: "logged once"). */
export function reportUrl(plugin: StructPlugin, url: UrlOptions): void {
  const lines = [
    ...(url.unknown.length
      ? [`Unknown URL parameters: ${url.unknown.map((n) => `${n}${meantParam(n)}`).join(', ')}`]
      : []),
    ...url.problems.map((p) => `URL parameter ${p}`),
  ];
  if (!lines.length) return;
  plugin.models.log.write({
    text: lines.length === 1 ? lines[0] : `${lines.length} URL parameters were not read`,
    kind: 'warning',
    source: 'url',
    ...(lines.length > 1 ? { detail: lines.join('\n') } : {}),
  });
}

/** Runs the URL's loads in their order (F-URL-1), as origin `url`; true when one ran. A failure is the status line's. */
export async function runUrlLoads(plugin: StructPlugin, url: UrlOptions): Promise<boolean> {
  await runHostLoads(plugin, url.loads, { ...url.options, origin: 'url' });
  return url.loads.length > 0;
}
