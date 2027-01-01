/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// An example that is no guide: what it is for, how it is begun and where to change it, beside the live packed page.

import type { PackedApp } from '../../.storybook/packed-app.js';
import type { Child } from '@molstar/ui/dom';
import { Prompt } from './code.js';
import { type PageOf, PackedPage, PageWindow } from './packed-page.js';
import { Styles } from './styles.js';

export interface Example {
  readonly title: string;
  readonly lead: string;
  readonly prompt: string;
  /** The line that writes its source. */
  readonly command: string;
  /** What to change first: a file and what is in it. */
  readonly change: readonly (readonly [file: string, what: string])[];
  readonly name: string;
  readonly packed: PackedApp;
  readonly page: Pick<PageOf<undefined>, 'title' | 'isFilled'>;
}

export function ExamplePage(props: { of: Example }): Child {
  const { title, lead, prompt, command, change, name, packed, page } = props.of;
  const shown = new PackedPage<undefined>({
    ...page,
    address: packed.modules.address,
    first: undefined,
    css: '',
    apply: () => {},
  });
  return (
    <div class="gt gt-side gt-example">
      <style>{Styles}</style>
      <div class="gt-stage">
        <section class="gt-slide">
          <h2>{title}</h2>
          <p>{lead}</p>
          <pre class="gt-output" tabIndex={0}>
            <b>{command}</b>
          </pre>
          <p>That writes the source of the page beside this. Then make it yours:</p>
          <ul class="gt-files">
            {change.map(([file, what]) => (
              <li>
                {file} <span>{what}</span>
              </li>
            ))}
          </ul>
          <Prompt>{prompt}</Prompt>
          <p class="gt-actions">
            <a class="gt-download" href={packed.zip.address} download={`${name}.zip`}>
              Download it packed, {(packed.zip.size / 1e6).toFixed(1)} MB
            </a>
            <a href={packed.modules.address} target="_blank" rel="noreferrer">
              Open it by itself
            </a>
          </p>
        </section>
        <div class="gt-app">
          <PageWindow page={shown} />
        </div>
      </div>
    </div>
  );
}
