/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Note, page, story, ThemePair } from '../../../_stories/support.js';
import { FindStage } from './find-stage.js';

/**
 * Find in the command menu (commands §5.6): two stand-in sources, Files (`/`, answers at once) and Symbols (`@`, a
 * moment later, grouped into functions and types, cancelled by the next query). The menu opens through the keymap of
 * a real `CommandManager` (`handleKey`): ⌘/Ctrl+K the commands, ⌘/Ctrl+P find in every source.
 */
const meta: Meta = { title: 'Components/Command menu/Find' };
export default meta;

/** A prefix typed in the commands: Files alone (`/`), answers under one caption with its count. */
export const ByPrefix: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <Note>“/” finds files, “@” symbols; ⌫ on an empty box goes back to the commands; ⇧F10 or ⋯ a row’s menu.</Note>
        <ThemePair children={() => <FindStage open="commands" initial="/s" />} />
      </div>
    )),
};

/** Opened for find (⌘P): every source, a caption per source or group, eight a group then Show all; Searching… said. */
export const EverySource: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <ThemePair children={() => <FindStage open="find" initial="e" />} />
      </div>
    )),
};

/** The query's parse error under the box (a source's `check`), no search run. */
export const ParseError: StoryObj = {
  render: () =>
    story(() => (
      <div style={page}>
        <ThemePair children={() => <FindStage open="commands" initial="@parse(" />} />
      </div>
    )),
};
