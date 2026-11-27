/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Help tab's part view (viewer › Help): the panel is a chunk loaded at its first open, mounted into the tab's host
// once loaded; closed before then, nothing is mounted.

import { ButtonsType } from '@molstar/core/util/input/input-observer';
import { DefaultTrackballBindings } from '@molstar/graphics/canvas3d/controls/trackball';
import { canonicalBinding } from '@molstar/struct-plugin/events/bindings';
import { chordOfId } from '@molstar/struct-plugin/features/keys/keymap';
import type { ViewRenderer } from '@molstar/ui/dom';
import type { StructViewContext } from '../../spec.js';
import type { HelpReaders } from './help-model.js';

/** Loads the panel's chunk (once; a test or a host may load it ahead). */
export const loadHelpPanel = () => import('./help-view.js');

/**
 * What the chunk reads of the engine and the plugin, from modules the start loads anyway (`HelpReaders`). Imported
 * statically: a dynamic import of a module the start holds makes it a chunk boundary of its own (+3 kB at start).
 */
export const DefaultHelpReaders: HelpReaders = {
  trackball: DefaultTrackballBindings,
  buttons: ButtonsType,
  canonicalBinding,
  chordOfId,
};

export const HelpView: ViewRenderer<StructViewContext> = {
  mount(host, ctx, scope) {
    let gone = false;
    let unmount: (() => void) | undefined;
    void loadHelpPanel().then((m) => {
      if (!gone) unmount = m.helpPanel(DefaultHelpReaders).mount(host, ctx, scope);
    });
    return () => {
      gone = true;
      unmount?.();
    };
  },
};
