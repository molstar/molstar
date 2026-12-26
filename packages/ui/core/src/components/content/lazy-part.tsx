/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { Child } from '../../dom/index.js';
import type { LoadOnce } from '../../load-once.js';
import type { OwnAction } from '../action/action.js';
import { codeFailed, type ContentState, type ContentWords, DefaultContentWords } from './content-state.js';
import { ViewContent } from './view-content.js';

/**
 * Code as content (styles §8.6): asked for now unless it is there; `what` names it where it could not load. A failure
 * shown stays while it is tried again, its Retry at work; whoever tries, every part of one `LoadOnce` follows.
 */
export function lazyContent<T>(
  code: LoadOnce<T>,
  what: string,
  words: ContentWords = DefaultContentWords,
): ReadonlyState<ContentState<T>> {
  const load = () => {
    code.load().catch((e: unknown) => console.error(words.couldNotLoad(what), e));
  };
  const retry: OwnAction = { label: words.retry, busy: derive(code.state, (s) => s === 'loading'), run: load };
  const loading: ContentState<T> = { state: 'loading' };
  if (code.state.value !== 'loaded' && code.state.value !== 'loading') load();
  let now = loading as ContentState<T>;
  return derive(code.state, (s) => {
    if (s === 'loaded') now = { state: 'ready', value: code.value as T };
    else if (s === 'failed') now = codeFailed(what, code.isGone || (code.isPerhapsGone && 'perhaps'), retry, words);
    else if (now.state !== 'failed') now = loading;
    return now;
  });
}

/**
 * A part whose code is a chunk (styles §8.6): `code`, one `LoadOnce` for every place it is mounted, is asked for as it
 * mounts; there already, the part shows at once. Until then its `placeholder` (or "Loading…"); one that could not load
 * says so with a Retry, or a Reload where the page was updated since. Mounted again, one that failed is asked for again.
 */
export function LazyPart<T>(props: {
  code: LoadOnce<T>;
  /** What it is, in the words of its failure ("The density's settings"). */
  what: string;
  children: (code: T) => Child;
  placeholder?: () => Child;
  words?: ContentWords;
}) {
  return (
    <ViewContent
      state={lazyContent(props.code, props.what, props.words)}
      {...(props.placeholder ? { placeholder: props.placeholder } : {})}
      {...(props.words ? { words: props.words } : {})}
    >
      {(value) => props.children(value.value)}
    </ViewContent>
  );
}
