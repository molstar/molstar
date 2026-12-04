/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { LiveExamples, liveStory } from './live.js';

// The Docs pages' live examples, each a page's `<Canvas of>`: not listed in the sidebar (`!dev`); the stories they
// stand for are (each page links them). Light and dark by the toolbar's theme.

const meta: Meta = { title: 'Viewer/Docs/Live', tags: ['!dev'], parameters: { layout: 'fullscreen' } };
export default meta;

/** The default viewer, 1CBS loaded: the Introduction's. */
export const Viewer: StoryObj = { render: () => liveStory(LiveExamples.viewer) };

/** Three commands and an undo, History open: Concepts' commands, steps and undo. */
export const CommandsAndUndo: StoryObj = { render: () => liveStory(LiveExamples.commandsAndUndo) };

/** The minimal extension, both parts composed: Extending's. */
export const HelloExtension: StoryObj = { render: () => liveStory(LiveExamples.helloExtension, '480px') };

/** `createStructViewerHost` with `embedded`: Embedding's. */
export const Embedded: StoryObj = { render: () => liveStory(LiveExamples.embedded, '420px') };
