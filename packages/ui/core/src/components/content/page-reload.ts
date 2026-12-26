/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { OwnAction } from '../action/action.js';
import { Pending } from '../button/pending.js';

const pending = /* @__PURE__ */ new Pending();
let own: { readonly reload: () => unknown } | undefined;

/**
 * The page is the caller's: `reload` is what a Reload offered in it does (styles §8.6), told first so it can keep what
 * the page holds, and ending in `location.reload()`. None given (a part in another's page): no Reload is offered.
 * Returns the release. Its code stands in the start: it runs when chunks no longer come.
 */
export function setPageReload(reload: () => unknown): () => void {
  const mine = { reload };
  own = mine;
  return () => {
    if (own === mine) own = undefined;
  };
}

/** The Reload of the page, where it is its app's to offer (`setPageReload`). */
export function pageReload(label: string): OwnAction | undefined {
  if (!own) return undefined;
  return pending.action('reload', { label, icon: 'refresh-cw', run: () => own?.reload() });
}
