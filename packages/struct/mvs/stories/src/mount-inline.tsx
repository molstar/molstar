/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the element draws with, in a chunk of its own: the story as a part of a page, its theme and font the page's.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { onPageChange } from '@molstar/struct-viewer/canvas';
import { parseCssColor } from '@molstar/ui/styles/color';
import { resolveColors } from '@molstar/ui/styles/drawing';
import { renderRoot } from '@molstar/ui/styles/root';
import type { ThemeName } from '@molstar/ui/styles/theme';
import type { StoryReader } from './reader.js';
import {
  type InlineStory,
  type StepPlace,
  type StorySource,
  StoryView,
  type StoryViewProps,
  type TextSize,
} from './view.js';

export interface InlineOptions {
  readonly source: StorySource;
  readonly step: StepPlace;
  /** `light` or `dark` forced; none: the page's where the story stands. */
  readonly theme: ReadonlyState<'light' | 'dark' | undefined>;
  readonly tools: ReadonlyState<boolean>;
  readonly inline: Omit<InlineStory, 'instead'>;
  readonly onReader: (reader: StoryReader) => void;
  readonly canvas?: StoryViewProps['canvas'];
}

/** Draws a story into `host`, in the shadow root of `element`; answers its end. */
export function mountInline(element: HTMLElement, host: HTMLElement, options: InlineOptions): () => void {
  const theme = new State<ThemeName>('light');
  const read = () => {
    const style = getComputedStyle(element);
    const { color, fontFamily } = style;
    host.toggleAttribute('data-accent', !!style.getPropertyValue('--mvs-story-accent').trim());
    const pages = isLight(parseCssColor(color) ?? resolveColors(element, [color])[0]) ? 'dark' : 'light';
    const own = options.theme.value ?? pages;
    // the page's ground is not the forced theme's: the story brings its own (`data-apart`), and its own ink
    const isApart = own !== pages;
    if (isApart) host.dataset.apart = own;
    else delete host.dataset.apart;
    set(host, '--stories-ink', isApart ? undefined : color);
    set(host, '--stories-font', fontFamily || undefined);
    theme.set(own);
  };
  read();
  const stop = onPageChange(element, read);
  const forced = options.theme.subscribe(read);
  const end = renderRoot(
    () => (
      <StoryView
        source={options.source}
        step={options.step}
        text={new State<TextSize>('medium')}
        theme={theme}
        tools={options.tools}
        onReader={options.onReader}
        inline={{ ...options.inline, instead: () => <slot /> }}
        {...(options.canvas ? { canvas: options.canvas } : {})}
      />
    ),
    host,
  );
  return () => {
    stop();
    forced.unsubscribe();
    end();
  };
}

const set = (el: HTMLElement, name: string, value: string | undefined) =>
  value === undefined ? el.style.removeProperty(name) : el.style.setProperty(name, value);

/** Whether a text of this color is written on a dark ground. */
function isLight(color: readonly [number, number] | undefined): boolean {
  if (!color) return false;
  const [r, g, b] = [16, 8, 0].map((at) => ((color[0] >> at) & 255) / 255);
  return 0.2126 * r + 0.7152 * g + 0.0722 * b > 0.5;
}
