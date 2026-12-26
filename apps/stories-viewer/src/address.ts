/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page's address: the story it names, the links it gives the menu, the step after `#`. Every parameter of the first
// stories viewer is read as there (`apps/mvs-stories/src/index.html`; `_test/address.test.ts` runs both), so its
// addresses work here; `data-format` has nothing to say (the bytes say what they are).

import { State } from '@molstar/core/reactive';
import type { StepPlace } from '@molstar/mvs-stories/view';
import type { ThemeName } from '@molstar/ui/styles/theme';

/** What the page's address says. */
export interface StoryAddress {
  /** The document's; none: the page says what it is for. */
  readonly url?: string;
  /** The published story's id (`story-id`). */
  readonly id?: string;
  /** Its session in MolViewStories (`story-session-url`): only where Edit leads. */
  readonly sessionUrl?: string;
  /** One of the examples (`example`), when no story is named. */
  readonly example?: string;
  /** For this visit (`theme`): not kept. */
  readonly theme?: ThemeName;
  /** In a page of somebody's (`embed=1`): nothing is kept, and `f` is the page's. */
  readonly isEmbedded: boolean;
}

const dataOf = (id: string) => `https://stories.molstar.org/api/story/${encodeURIComponent(id)}/data`;

const Themes: readonly ThemeName[] = ['light', 'dark', 'auto'];

/** Reads the page's address; `base`: what a relative `story-url` is relative to, the page. */
export function readStoryAddress(search: string, base?: string): StoryAddress {
  const params = new URLSearchParams(search);
  const get = (name: string) => params.get(name) || undefined;
  const id = get('story-id');
  const url = id ? dataOf(id) : absolute(get('story-url'), base);
  const sessionUrl = get('story-session-url');
  const example = url ? undefined : get('example');
  const theme = Themes.find((t) => t === params.get('theme'));
  return {
    isEmbedded: params.get('embed') === '1',
    ...(url ? { url } : {}),
    ...(id ? { id } : {}),
    ...(sessionUrl ? { sessionUrl } : {}),
    ...(example ? { example } : {}),
    ...(theme ? { theme } : {}),
  };
}

/** As it is where it is no address: the read says what is wrong with it. */
function absolute(url: string | undefined, base: string | undefined): string | undefined {
  if (!url || !base) return url;
  try {
    return new URL(url, base).href;
  } catch {
    return url;
  }
}

/** Where a story's menu leads; a link with nowhere to go is not there. */
export interface StoryLinks {
  readonly edit?: string;
}

export function storyLinks(a: StoryAddress): StoryLinks {
  const builder = 'https://molstar.org/mol-view-stories/builder';
  const edit = a.id
    ? `${builder}?published-session-id=${encodeURIComponent(a.id)}`
    : a.sessionUrl
      ? `${builder}?session-url=${encodeURIComponent(a.sessionUrl)}`
      : undefined;
  return edit ? { edit } : {};
}

/** The step the address names (`#key`); a malformed one names none. */
export function stepOfHash(hash: string): string | undefined {
  try {
    return decodeURIComponent(hash.replace(/^#/, '')) || undefined;
  } catch {
    return undefined;
  }
}

/** The page's own address as `StepPlace`; `stop` ends it. */
export function pageStep(page: Window = window): StepPlace & { stop(): void } {
  const named = new State(stepOfHash(page.location.hash));
  const onChange = () => named.set(stepOfHash(page.location.hash));
  page.addEventListener('hashchange', onChange);
  return {
    named: named.asReadonly,
    show(key) {
      if (stepOfHash(page.location.hash) === key) return;
      page.history.replaceState(page.history.state, '', `#${encodeURIComponent(key)}`);
      // (replaced by the page's own hand: no `hashchange` comes)
      named.set(key);
    },
    stop: () => page.removeEventListener('hashchange', onChange),
  };
}
