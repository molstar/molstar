/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Help tab's part view (viewer › Help): the panel is a chunk loaded at its first open, mounted into the tab's host
// once loaded; closed before then, nothing is mounted.

import { ButtonsType } from '@molstar/core/util/input/input-observer';
import { boundCommand, canonicalBinding } from '@molstar/struct-plugin/events/bindings';
import type { ViewRenderer } from '@molstar/ui/dom';
import { lazyView } from '@molstar/ui/shell/view-host';
import type { BuiltInViewContext as StructViewContext } from '../../spec.js';
import type { HelpReaders } from './help-model.js';

/** Loads the panel's chunk (once; a test or a host may load it ahead). */
export const loadHelpPanel = () => import('./help-view.js');

/**
 * What the chunk reads of the engine and the plugin, from modules the start loads anyway (`HelpReaders`). Imported
 * statically: a dynamic import of a module the start holds makes it a chunk boundary of its own (+3 kB at start).
 */
export const DefaultHelpReaders: HelpReaders = {
  buttons: ButtonsType,
  canonicalBinding,
  boundCommand,
};

export const HelpView: ViewRenderer<StructViewContext> = lazyView(
  () => loadHelpPanel().then((m) => m.helpPanel(DefaultHelpReaders)),
  { what: 'The Help panel' },
);
