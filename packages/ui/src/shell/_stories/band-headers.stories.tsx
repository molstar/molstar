/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story } from '../../_stories/support.js';
import { HeadersDemo } from './band-headers.js';

// A band's header and a cap per edge (shell §2.1): strips at the top of a dark scene, each with a header line.

const meta: Meta = { title: 'Shell/Bands/Headers', parameters: { layout: 'fullscreen' } };
export default meta;

/**
 * Headers. Genes, Variants and Coverage at the top of a dark scene, at most two open there: Genes, opened first, is
 * folded to its header line. Each header: the strip's icon and name, its words (its rows), its own Add a row, then the
 * edge's strips as one menu (ticked while open; a row opens or folds one), its fold and its close. Try: open Genes from
 * the menu: Variants, now the oldest open, folds. Fold one: its header line stays. Close one (✕): it is hidden in
 * place, the focus on the next header; the menu (or Put back) brings it back. Over the dark scene the headers keep
 * the surface's tone and ink, so their words read.
 */
export const Headers: StoryObj = { render: () => story(() => <HeadersDemo height="100vh" />) };
