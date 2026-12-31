/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The sequence band's eager side (viewer › Sequence): whether it shows (a pane of the split stage above the canvas,
// `core.top.sequence`), its part view and `mountSequenceBand`, each loading the band's chunk (Seq*'s canvas) at the
// first show. Nothing of Seq* is in the viewer's start bundle.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { type ViewRenderer, ViewScope } from '@molstar/ui/dom';
import { lazyView } from '@molstar/ui/shell/view-host';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { SequenceBand, StructSequenceModel, TrackLeftOut } from '@molstar/struct-plugin/default';
import { escapeClears } from '../../own-keys.js';
import type { BuiltInViewContext as StructViewContext } from '../../spec.js';
import { viewerMenuHost } from '../selection/viewer-menus.js';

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

/** The height of a band of the default tracks, px: Seq*'s inset, the ruler with the chains' names, two rows. */
export const DefaultBandPx = 98;
/** What a track after them adds, px: its row (`EmptyRowPx.coming` in the plugin) and the gap. */
const MoreTrackPx = 36;
const DefaultTracks = ['ruler', 'letters', 'secondary'];

/** The height a band will have, told by its tracks; undefined: only its picture says (other tracks, chains apart). */
function heightToCome({ tracks, apart }: SequenceBand): number | undefined {
  if (apart || !DefaultTracks.every((t) => tracks.includes(t))) return undefined;
  return DefaultBandPx + (tracks.length - DefaultTracks.length) * MoreTrackPx;
}

/**
 * The height the band's room has (viewer › Sequence, Its room from the build on): its content's once drawn, before that
 * what the tracks of the structure to come say, so it moves the canvas once.
 */
export function sequenceBandHeight(plugin: StructPlugin): ReadonlyState<number | undefined> {
  const drawn = bandContentHeight(plugin);
  const seq = sequenceOf(plugin);
  if (!seq) return drawn;
  return derive([drawn, seq.coming, seq.structure, seq.bands, seq.style], (px, coming, shown, _b, style) => {
    if (px !== undefined || style !== 'tracks') return px;
    const structure = coming ?? shown;
    return structure === undefined ? undefined : heightToCome(seq.band(structure));
  });
}

const Reading = new WeakMap<StructPlugin, State<boolean>>();

/** Whether the band's lens shows the residue pointed at in the band now, written by the mounted band. */
export function bandLensShows(plugin: StructPlugin): State<boolean> {
  let s = Reading.get(plugin);
  if (!s) Reading.set(plugin, (s = new State(false)));
  return s;
}

/**
 * Whether the band shows (viewer › Sequence, Defaults): the style shows something, and a SeqViewSpec is loaded or the
 * structure followed has polymers (EC-44: none, no band) and a chain shown (EC-124: chains none, no band).
 */
export function sequenceBandShown(plugin: StructPlugin): ReadonlyState<boolean> {
  const seq = sequenceOf(plugin);
  if (!seq) return Never;
  // who asks has a place for it (plugin › Sequence, On demand)
  void seq.want();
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

/**
 * Whether the band has its room (viewer › Sequence, Defaults): while it shows, and from the moment a load builds the
 * structure it will show, before the first picture, so the picture does not move as the band comes.
 */
export function sequenceBandRoom(plugin: StructPlugin): ReadonlyState<boolean> {
  const seq = sequenceOf(plugin);
  if (!seq) return Never;
  return derive(
    [sequenceBandShown(plugin), seq.coming, seq.style],
    (shown, coming, style) => shown || (coming !== undefined && style !== 'none'),
  );
}

/** The band's tracks left out of it now: those of the structure and the tracks it shows. */
export function shownLeftOut(plugin: StructPlugin): ReadonlyState<readonly TrackLeftOut[]> {
  const seq = sequenceOf(plugin)!;
  return derive([seq.leftOut, seq.structure, seq.bands], (left, structure) =>
    left.filter((l) => l.structure === structure && seq.band(l.structure).tracks.includes(l.track)),
  );
}

/** The band's view, its code loaded at the first mount: one that does not load says so, with a Retry. */
interface BandContext extends Partial<Pick<StructViewContext, 'viewer' | 'around'>> {
  readonly plugin: StructPlugin;
  /** Alone on a page's element (`SequenceBandOptions.fit`). */
  readonly fit?: boolean;
}
const LazyBand: ViewRenderer<BandContext> = lazyView(
  () =>
    loadSequenceBand().then((m) => ({
      mount: (host, { plugin, viewer, around, fit }) =>
        m.mountBand(plugin, host, viewer?.stage, viewer && viewerMenuHost(viewer), fit ? 'host' : around?.mostHeight),
    })),
  { what: 'The sequence' },
);

/** The band as a part (`core.top.sequence`). */
export const SequenceBandView: ViewRenderer<StructViewContext> = LazyBand;

export interface SequenceBandOptions {
  /**
   * A genome ring is as large as the element, seen whole in it, and follows its size: for an element whose height is the
   * page's, not its content's. Default off: as large as the element is wide.
   */
  readonly fit?: boolean;
}

/**
 * The band alone on any element (viewer › Sequence): the followed structure's sequences,
 * linked to the plugin's hover, selection and focus; `dispose()` takes it away. Escape on it is the plugin's
 * (`focus.escape`), as in the viewer, whose root it has none of.
 */
export function mountSequenceBand(
  plugin: StructPlugin,
  element: HTMLElement,
  { fit }: SequenceBandOptions = {},
): { dispose(): void } {
  const scope = new ViewScope();
  void sequenceOf(plugin)?.want();
  const unmount = LazyBand.mount(element, { plugin, fit }, scope);
  const escape = (e: KeyboardEvent) => {
    if (escapeClears(plugin, e) && plugin.commands.handleKey(e)) e.preventDefault();
  };
  element.addEventListener('keydown', escape);
  return {
    dispose() {
      element.removeEventListener('keydown', escape);
      unmount();
      scope.dispose();
    },
  };
}
