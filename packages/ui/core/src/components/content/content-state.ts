/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { pageReload } from './page-reload.js';
import type { Action } from '../action/action.js';

/** What a panel, a section, a row or a lazy part has to show now (styles §8.6): the one way to say each. */
export type ContentState<T> =
  /** Not on: what turning it on does or costs (`offer`), and what turns it on. */
  | { readonly state: 'off'; readonly offer?: string; readonly action?: Action }
  /** On its way: `what` in words ("Fetching from RCSB PDB…"); `cancel` where it can be stopped. */
  | { readonly state: 'loading'; readonly what?: string; readonly cancel?: Action }
  /** Nothing here: why, and what to do about it. */
  | { readonly state: 'empty'; readonly why: string; readonly action?: Action }
  /** It cannot be had here. */
  | { readonly state: 'unavailable'; readonly why: string }
  /**
   * It did not come about. `retry` tries again; `busy` while it does, the failure stays with it (action §5). `reload`:
   * of the page, for code that is gone (`codeFailed`).
   */
  | { readonly state: 'failed'; readonly message: string; readonly retry?: Action; readonly reload?: Action }
  | { readonly state: 'ready'; readonly value: T };

/** The words of the states: the app's, by default these. */
export interface ContentWords {
  readonly off: string;
  readonly loading: string;
  readonly retry: string;
  /** A row's line, which has no look to say it. */
  unavailable(why: string): string;
  failed(message: string): string;
  /** Code that did not load (`LazyPart`). */
  couldNotLoad(what: string): string;
  /** Code that is no longer there: the page was updated since it was opened. */
  pageUpdated(what: string): string;
  readonly reload: string;
}

export const DefaultContentWords: ContentWords = {
  off: 'Off',
  loading: 'Loading…',
  retry: 'Retry',
  unavailable: (why) => `Not available: ${why}`,
  failed: (message) => `Failed: ${message}`,
  couldNotLoad: (what) => `${what} could not load`,
  pageUpdated: (what) => `${what} could not load: the page was updated since it was opened`,
  reload: 'Reload',
};

/**
 * Code that did not load (styles §8.6): with its Retry; a Reload of the page where it `isGone` (`LoadOnce.isGone`), which
 * no retry brings back; both where it is `perhaps`. The Reload is the page's (`setPageReload`): none where nobody gave it.
 */
export function codeFailed(
  what: string,
  isGone: boolean | 'perhaps',
  retry: Action,
  words: Pick<ContentWords, 'couldNotLoad' | 'pageUpdated' | 'reload'> = DefaultContentWords,
): ContentState<never> {
  const action = isGone ? pageReload(words.reload) : undefined;
  const reload = action ? { reload: action } : {};
  if (isGone === true) return { state: 'failed', message: words.pageUpdated(what), ...reload };
  return { state: 'failed', message: words.couldNotLoad(what), retry, ...reload };
}

/** A state in a row's one line (its description); none once it is ready: the row says its own then. */
export function contentLine(
  content: ContentState<unknown>,
  words: ContentWords = DefaultContentWords,
): string | undefined {
  switch (content.state) {
    case 'off':
      return words.off;
    case 'loading':
      return content.what ?? words.loading;
    case 'empty':
      return content.why;
    case 'unavailable':
      return words.unavailable(content.why);
    case 'failed':
      return words.failed(content.message);
    case 'ready':
      return undefined;
  }
}
