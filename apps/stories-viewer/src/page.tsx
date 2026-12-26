/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page of one story: the story (`@molstar/mvs-stories`) with a reader's kept settings, the menu and the full screen.

import { type MenuItems, StoryView, type StoryViewProps, type TextSize } from '@molstar/mvs-stories/view';
import { isEditable, on } from '@molstar/ui/dom';
import type { ThemeName } from '@molstar/ui/styles/theme';
import type { StoryLinks } from './address.js';
import { type ReaderSettings, readerSettings } from './kept.js';

export interface StoriesPageProps
  extends Pick<StoryViewProps, 'source' | 'name' | 'step' | 'choices' | 'onTitle' | 'canvas'> {
  readonly links?: StoryLinks;
  readonly settings?: ReaderSettings;
  /** The story sits in somebody's page: `f` is theirs. */
  readonly isEmbedded?: boolean;
}

const TextSizes: readonly { readonly id: TextSize; readonly label: string }[] = [
  { id: 'small', label: 'Small' },
  { id: 'medium', label: 'Medium' },
  { id: 'large', label: 'Large' },
];
const Themes: readonly { readonly id: ThemeName; readonly label: string }[] = [
  { id: 'light', label: 'Light' },
  { id: 'dark', label: 'Dark' },
  { id: 'auto', label: 'As the system' },
];

export function StoriesPage(props: StoriesPageProps) {
  const { links, settings = readerSettings({ keep: false }), isEmbedded, ...story } = props;
  let page!: HTMLElement;
  const canFill = typeof document !== 'undefined' && document.fullscreenEnabled;
  const fullScreen = () => {
    if (document.fullscreenElement) void document.exitFullscreen();
    else void page.requestFullscreen?.();
  };
  on<KeyboardEvent>(document, 'keydown', (e) => {
    if (e.key !== 'f' || !canFill || isEmbedded || !page.isConnected) return;
    if (e.defaultPrevented || e.metaKey || e.ctrlKey || e.altKey) return;
    const t = e.target as HTMLElement;
    if (isEditable(t) || t.closest?.('[role="menu"], [role="dialog"], [role="listbox"]')) return;
    fullScreen();
    e.preventDefault();
  });

  const menu = (): MenuItems => [
    ...TextSizes.map((s, i) => ({
      id: `text-${s.id}`,
      label: s.label,
      choice: true,
      group: 'text',
      ...(i ? {} : { heading: 'Text size' }),
      on: settings.text.value === s.id,
      run: () => settings.setText(s.id),
    })),
    ...Themes.map((t, i) => ({
      id: `theme-${t.id}`,
      label: t.label,
      choice: true,
      group: 'theme',
      ...(i ? {} : { heading: 'Theme' }),
      on: settings.theme.value === t.id,
      run: () => settings.setTheme(t.id),
    })),
    ...(canFill
      ? [
          {
            id: 'full',
            label: 'Full screen',
            icon: 'maximize' as const,
            group: 'page',
            ...(isEmbedded ? {} : { keys: 'f' }),
            run: fullScreen,
          },
        ]
      : []),
    ...(links?.edit
      ? [
          {
            id: 'edit',
            label: 'Edit in MolViewStories',
            group: 'story',
            run: () => void window.open(links.edit, '_blank', 'noopener'),
          },
        ]
      : []),
  ];
  return (
    <StoryView
      {...story}
      text={settings.text}
      theme={settings.theme}
      menu={menu}
      ref={(el) => {
        page = el;
      }}
    />
  );
}
