/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// An example of `examples/struct-*` as a story: its own page (`index.html`: its header, text, field, font and colors)
// drawn in the story, its own start run on it, and the code a person copies beside it, all from the example's files.

import { derive, State } from '@molstar/core/reactive';
import { For, onCleanup, Show } from '@molstar/ui/dom';
import { mock } from '../support/mock-frame.js';
import { fixtureUrl } from '../support/real-plugin.js';

export interface HostPage {
  /** The example's `index.html`. */
  readonly html: string;
  /** The example's start over `file`, once its page is in the story. */
  start(file: string): Promise<readonly { dispose(): unknown }[]>;
  /** The structure it opens (`data/examples`); default 1CBS. */
  readonly file?: Parameters<typeof fixtureUrl>[0];
  /** The files to copy, by name. */
  readonly code: Readonly<Record<string, string>>;
  /** The example's own CSS files. */
  readonly css?: string;
  /** The page's section to show (`data-panel`), where it has one a way. */
  readonly section?: string;
}

/** A source without its header comments (the licence, a JSX pragma). */
export const codeOf = (source: string) =>
  source.replace(/^(\s*\/\*\*[\s\S]*?(@author|@jsxImportSource)[\s\S]*?\*\/)+\s*/, '');

/** The page of an example's `index.html`: its styles and its body's elements, without its script. */
export function pageOf({ html, css, section }: Pick<HostPage, 'html' | 'css' | 'section'>): HTMLElement {
  const doc = new DOMParser().parseFromString(html, 'text/html');
  const page = document.createElement('div');
  const styles = [...doc.querySelectorAll('style')].map((s) => s.textContent).concat(css ?? '');
  page.append(Object.assign(document.createElement('style'), { textContent: styles.join('\n') }));
  for (const el of [...doc.body.children]) if (el.localName !== 'script') page.append(document.adoptNode(el));
  if (section) {
    for (const el of page.querySelectorAll<HTMLElement>('[data-panel]')) if (el.dataset.panel !== section) el.remove();
  }
  return page;
}

const Aside =
  'box-sizing: border-box; display: grid; grid-template-columns: minmax(0, 1fr); align-content: start; gap: var(--msui-space-3); padding: var(--msui-space-4);';
const Pre =
  'margin: 0; padding: var(--msui-space-3); white-space: pre-wrap; overflow-wrap: anywhere; border-radius: var(--msui-radius-lg); background: var(--msui-surface); font: var(--msui-text-sm) / 1.5 var(--msui-font-mono);';
const Name = 'padding-bottom: var(--msui-space-1); color: var(--msui-text-muted);';

/** A Storybook `render` result: the example's page, and beside it its code and what it said in the console. */
export function hostPage(o: HostPage): HTMLElement {
  const page = pageOf(o);
  page.style.cssText = 'flex: 3 1 640px; min-width: 0;';
  const beside = mock(() => {
    const said = new State<readonly string[]>([]);
    const { warn, error } = console;
    const listen =
      (to: typeof console.warn) =>
      (...args: unknown[]) => {
        to(...args);
        if (String(args[0]).startsWith('Struct*:')) said.set([...said.value, String(args[0])]);
      };
    console.warn = listen(warn);
    console.error = listen(error);
    let gone = false;
    let made: readonly { dispose(): unknown }[] = [];
    const leave = () => {
      for (const m of made) void m.dispose();
    };
    onCleanup(() => {
      gone = true;
      console.warn = warn;
      console.error = error;
      leave();
    });
    queueMicrotask(async () => {
      if (gone) return;
      // what a browser does as it loads a page, not as one is put in a story
      page.querySelector<HTMLElement>('[autofocus]')?.focus();
      try {
        made = await o.start(fixtureUrl(o.file ?? '1cbs_full.bcif'));
        if (gone) leave();
      } catch (e) {
        said.set([...said.value, `The example could not start: ${e instanceof Error ? e.message : String(e)}`]);
      }
    });
    return (
      <aside style={Aside}>
        {Object.entries(o.code).map(([name, source]) => (
          <section>
            <div style={Name}>{name}</div>
            <pre style={Pre}>{codeOf(source)}</pre>
          </section>
        ))}
        <Show when={derive(said, (lines) => lines.length > 0)}>
          {() => (
            <section data-story-console>
              <div style={Name}>The page’s console</div>
              <For each={said}>{(line) => <pre style={Pre}>{line}</pre>}</For>
            </section>
          )}
        </Show>
      </aside>
    );
  });
  beside.style.flex = '1 1 380px';
  beside.style.minWidth = '0';
  // the page outside the UI's root: what reaches it here reaches any page
  const story = document.createElement('div');
  story.style.cssText = 'display: flex; flex-wrap: wrap;';
  story.append(page, beside);
  return story;
}
