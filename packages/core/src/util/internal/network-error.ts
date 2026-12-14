/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { NetworkError } from '../data-source.js';
import { RUNNING_IN_NODEJS } from '../nodejs-shims.js';

const GenericMessage =
  'Failed to download data. Possible reasons: Resource is not available, or CORS is not allowed on the server.';

/**
 * The `NetworkError` of what `fetch`, or reading its body, failed with. A browser hides why (XHR gave the generic
 * message); Node.js says why, and its message is kept.
 */
export function networkError(e: unknown, url: string | undefined) {
  const message = RUNNING_IN_NODEJS ? (e instanceof Error ? e.message : String(e)) : GenericMessage;
  return new NetworkError(message, url, { cause: e });
}

/**
 * What a rejected `fetch(url, init)` is: `e` itself where the call was a mistake (an invalid URL or header name, which
 * no retry mends), else the `NetworkError` of it. `fetch` rejects with a `TypeError` for both, so the request is made
 * again without sending it: only a mistake throws there. Made after the failure, it costs a download nothing, and
 * resolves a relative URL as `fetch` did.
 */
export function requestError(e: unknown, url: string, init: RequestInit) {
  try {
    // without the signal, which the request would listen to
    new Request(url, { ...init, signal: null });
  } catch {
    return e;
  }
  return networkError(e, url);
}
