/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The one host of the viewer's views (viewer › Hosts › One host): what they are over, whatever lays them out, a viewer's
// shell or a page's own elements. It brings no view and no shell.

import { addStructLabelWords, codedError, registerStructIcons, type StructPlugin } from '@molstar/struct-plugin';
import type { ShellSection, ShellViewContext } from '@molstar/ui/shell/shell-model';
import { runHostLoads } from '../host-loads.js';
import { sectionsOf } from '../part-view.js';
import type { composePlaces } from '../places.js';
import { sharedModels } from '../shared-models.js';
import { followMessageSeconds } from '../status.js';
import { defineViewerStyles } from '../theme.js';
import { structUiOf } from '../ui-of.js';
import type { PanelHost } from './panel.js';
import { asPerson } from '../views/run-options.js';

/** Refuses a plugin that has a host (viewer › Hosts › One plugin). */
export function refuseTaken(plugin: StructPlugin): void {
  const taken = (why: string) => codedError('struct.viewer.plugin-taken', why);
  if (structUiOf(plugin))
    throw taken(
      'The plugin has panels of its own (createStructUi): structUiOf(plugin) gives their ui, or dispose it first.',
    );
  if (plugin.extensions.list.value.some((e) => e.id === 'viewer'))
    throw taken('The plugin has a viewer already, whose panels are in it: dispose it first.');
}

/** The host's parts beside its theme, which is its layout's: a viewer's one, a page's by what is behind each panel. */
export type HostBase = Omit<PanelHost, 'theme' | 'apart'>;

export function panelHost(
  plugin: StructPlugin,
  options: Pick<PanelHost, 'spec' | 'status'> & {
    readonly composed: ReturnType<typeof composePlaces>;
    readonly load?: PanelHost['load'];
  },
): {
  readonly host: HostBase;
  /** The sections the parts add to its views; `context`: what the layout gives them. */
  sections(context: (ctx: ShellViewContext) => object): readonly ShellSection[];
  dispose(): void;
} {
  // what the views draw by; the plugin added the last two, again for one made elsewhere (plugin › Commands, Icons, Label
  // words)
  defineViewerStyles();
  registerStructIcons();
  addStructLabelWords();
  const { composed, spec, status, load = (...loads) => runHostLoads(plugin, loads) } = options;
  const { places } = composed;
  const shared = sharedModels();
  const undo = [() => shared.dispose(), followMessageSeconds(plugin, status), composed.follow()];
  return {
    host: {
      plugin,
      status,
      shared,
      places,
      spec,
      load,
      run: asPerson(plugin),
    },
    sections(context) {
      const { sections, dispose } = sectionsOf(plugin, places.sections, context);
      undo.push(dispose);
      return sections;
    },
    dispose() {
      for (const u of undo.splice(0).reverse()) u();
    },
  };
}
