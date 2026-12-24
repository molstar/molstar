/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The sequence band's eager side (viewer › Sequence): whether it shows (a pane of the split stage above the canvas,
// `core.top.sequence`), its part view and `mountSequenceBand`, each loading the band's chunk (Seq*'s canvas) at the
// first show. Nothing of Seq* is in the viewer's start bundle.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { ViewRenderer } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { StructSequenceModel } from '@molstar/struct-plugin/default';
import type { StructViewContext } from '../../spec.js';

/** Loads the band's chunk (once; a test or a host may load it ahead). */
export const loadSequenceBand = () => import('./band-view.js');

/** Loads Scene's group inspectors' chunk (the Sequence node's, the frame row's): at the first pick of either row. */
export const loadGroupInspectors = () => import('./inspectors.js');

/** The plugin's sequence model, when its feature is composed. */
export const sequenceOf = (plugin: StructPlugin): StructSequenceModel | undefined =>
  (plugin.models as { readonly sequence?: StructSequenceModel }).sequence;

const Never = new State(false).asReadonly;

const Wanted = new WeakMap<StructPlugin, State<number | undefined>>();

/**
 * The height the band's content wants (viewer › Sequence, Height), px: its tracks as Seq* laid them out and the legend
 * row while it shows, written by the mounted band at each frame; undefined until it has drawn.
 */
export function bandContentHeight(plugin: StructPlugin): State<number | undefined> {
  let s = Wanted.get(plugin);
  if (!s) {
    s = new State<number | undefined>(undefined);
    Wanted.set(plugin, s);
  }
  return s;
}

/**
 * Whether the band shows (viewer › Sequence, Defaults): the style shows something, and a SeqViewSpec is loaded or the
 * structure followed has polymers (EC-44: none, no band) and a chain shown (EC-124: chains none, no band).
 */
export function sequenceBandShown(plugin: StructPlugin): ReadonlyState<boolean> {
  const seq = sequenceOf(plugin);
  if (!seq) return Never;
  // the shown structure's chains as a state: a structure whose data arrives or is rebuilt is read again
  return derive(
    [seq.style, seq.source, seq.structure, seq.bands, seq.shownChains],
    (style, source, structure, _b, all) => {
      if (style === 'none') return false;
      if (source === 'svs') return true;
      if (source !== 'structure' || structure === undefined) return false;
      const chains = seq.band(structure).chains;
      return all.length > 0 && (chains === 'all' || chains.length > 0);
    },
  );
}

/** The band as a part (`core.top.sequence`): its chunk loaded at the first mount. */
export const SequenceBandView: ViewRenderer<StructViewContext> = {
  mount(host, ctx) {
    let gone = false;
    let unmount: (() => void) | undefined;
    void loadSequenceBand().then((m) => {
      if (!gone) unmount = m.mountBand(ctx.plugin, host, ctx.viewer.stage);
    });
    return () => {
      gone = true;
      unmount?.();
    };
  },
};

/**
 * The band alone on any element (viewer › Sequence): the followed structure's sequences,
 * linked to the plugin's hover, selection and focus; `dispose()` takes it away. Escape on it is the plugin's
 * (`focus.escape`), as in the viewer, whose root it has none of.
 */
export function mountSequenceBand(plugin: StructPlugin, element: HTMLElement): { dispose(): void } {
  let gone = false;
  let unmount: (() => void) | undefined;
  void loadSequenceBand().then((m) => {
    if (!gone) unmount = m.mountBand(plugin, element);
  });
  const escape = (e: KeyboardEvent) => {
    // with nothing to clear the key is the page's (a dialog around it)
    const { focus, selection } = plugin.models;
    if (e.key !== 'Escape' || (!focus?.current.value && (selection?.summary.value.empty ?? true))) return;
    if (plugin.commands.handleKey(e)) e.preventDefault();
  };
  element.addEventListener('keydown', escape);
  return {
    dispose() {
      gone = true;
      element.removeEventListener('keydown', escape);
      unmount?.();
    },
  };
}
