/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The app on its page: the address read, the story's page or the one that says what this is, the theme on the root (what
// menus read, and what is behind the page), the tab's title.

import { type Choices, DefaultChoices } from '@molstar/mvs-stories/view';
import { renderRoot } from '@molstar/ui/styles/root';
import { ThemeAttribute } from '@molstar/ui/styles/theme';
import { AboutPage } from './about.js';
import { pageStep, readStoryAddress, storyLinks } from './address.js';
import { exampleStory } from './examples.js';
import { readerSettings } from './kept.js';
import { StoriesPage, type StoriesPageProps } from './page.js';

/** Told on the document once the page is up: `index.html` takes its first paint away. */
export const ReadyEvent = 'stories-viewer:ready';

const PageTitle = 'Mol* Stories';

export interface StartOptions {
  readonly choices?: Choices;
  /** A test's scene. */
  readonly canvas?: StoriesPageProps['canvas'];
}

/** The page in `element`, by the window's address; what it returns takes it away. */
export function startApp(element: HTMLElement, options: StartOptions = {}): () => void {
  const choices = options.choices ?? DefaultChoices;
  const address = readStoryAddress(location.search, document.baseURI);
  const { url, id, example, theme, isEmbedded } = address;
  const settings = readerSettings({ ...(theme ? { theme } : {}), keep: !isEmbedded });
  const root = document.documentElement;
  const themed = settings.theme.subscribe((t) => {
    root.setAttribute(ThemeAttribute, t);
    root.style.background = 'var(--msui-bg)';
  });

  let end: () => void;
  if (!url && !example) {
    end = renderRoot(() => <AboutPage />, element);
  } else {
    const step = pageStep();
    const page = renderRoot(
      () => (
        <StoriesPage
          source={url ? { url } : { read: () => exampleStory(example!) }}
          name={id ?? example}
          links={storyLinks(address)}
          step={step}
          settings={settings}
          isEmbedded={isEmbedded}
          choices={choices}
          canvas={options.canvas}
          onTitle={(t) => {
            document.title = t ? `${t} · ${PageTitle}` : PageTitle;
          }}
        />
      ),
      element,
    );
    end = () => {
      page();
      step.stop();
    };
  }
  document.dispatchEvent(new Event(ReadyEvent));
  return () => {
    end();
    themed.unsubscribe();
    root.removeAttribute(ThemeAttribute);
    root.style.background = '';
  };
}
