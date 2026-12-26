/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @molstar/seq-viewer/link-host (_spec/commands.md "Host link"): the wiring between a viewer and a host's own objects
// through two maps the host gives (a Location to its targets and back): the viewer's hover, selection and jumps out as
// the host's targets, the side's hover, selection and focus in. What it adds over the viewer's events is per link:
// echoes never sent back, one selection message a frame, a stale hover dropped, a pending target sent again, the
// link's own light put out at its end. No behavior, no port: a host that never calls it carries none of it.

import { EmptyKeys, isEmptyLocation, type Location, locationsEqual } from '@molstar/seq-core/query';
import { DefaultSyncLimits, type SyncLimits } from '@molstar/seq-core/structure';
import { cancelFrameCallback, requestFrameCallback } from '@molstar/ui/dom/frame';
import type { PickModifiers } from '@molstar/seq-viewer/models';
import type { SeqViewer } from './viewer.js';

export type { SyncLimits };

/** A side's channel's own color and display name (`Emphasized.color`, `label`). */
export interface ChannelLook {
  readonly color?: string;
  readonly label?: string;
}

/** A host's objects as the host gives them: what Seq\* tells it, and its own events, on its targets `T`. */
export interface HostSide<T> {
  /** Seq\*'s hover, selection and jumps, as the host's targets (`null`: cleared). */
  highlight(target: T | null): void;
  /** The selection changed in Seq\*; a link that ends tells nothing: what is selected stays the host's. */
  select(target: T | null): void;
  /**
   * A click the side decides (the `select` behavior's `clicks: 'pick'`): what it picks, the modifiers held and the
   * click's count (2: a double-click's second, for the side's double-click), at once; Seq*'s selection unchanged, the
   * side's own back through `onSelect`. `null`: a click on nothing (one on what the side has no object for is not told).
   */
  pick?(target: T | null, modifiers: PickModifiers, count: 1 | 2): void;
  focus(target: T, options: { readonly durationMs: number }): void;
  /** The host's own events; each returns its unsubscribe. */
  /**
   * `at` is when the host's hover happened (`performance.now()`); absent, it is taken as now. A hover older than the
   * pointer's last own hover is dropped (a late message never takes the hover from the pointer).
   */
  onHover?(fn: (target: T | null, at?: number) => void): () => void;
  /**
   * May call `fn` at once, as it subscribes, with what is selected now: a link made over a selection shows it, and the
   * view stays where it is.
   */
  onSelect?(fn: (target: T | null) => void): () => void;
  /**
   * `null`: the focus was cleared, or moved off what Seq\* shows (`config.focus.cleared`); `lost`: it went with what
   * it was on (an object removed, a model switched), so the view stays where it is.
   */
  onFocus?(fn: (target: T | null, lost?: boolean) => void): () => void;
  /**
   * The host's own lit objects, each on a highlight channel of Seq\*'s by name: drawn in `look.color` when given
   * (spelled as `config.highlight.colors`' values: `#rrggbb`, `token:<name>`), else `config.highlight.colors[channel]`,
   * named `look.label` in the legend (else the channel's name); `null` clears that channel. Cleared with the link.
   */
  onChannel?(fn: (channel: string, target: T | null, look?: ChannelLook) => void): () => void;
  /** Aborted when the host's objects go: the link clears and disposes itself. */
  readonly signal?: AbortSignal;
}

/** The two maps between a Location and a host's targets, and the echo test by value (_spec/commands.md "Host link"). */
export interface HostMap<T> {
  /**
   * A non-empty Location as the host's target (one Location to any number of its objects: `T` an array or a set when
   * it maps to many) under the direction's size gate; `null` when it names none. `pending`: a map it could take waits
   * for data, so a `null` is held, never sent, and asked again on the store's `nodeVersion`.
   */
  toHost(location: Location, limits: SyncLimits): { readonly target: T | null; readonly pending?: boolean };
  /** A host's target as a Location (many to one: the union is the host's); empty when it names nothing shown. */
  fromHost(target: T): Location;
  /** Whether two targets are the same (the echo test; default `===`): the host's equality, never the link's guess. */
  same?(a: T, b: T): boolean;
}

/** Which way a path is linked: both ways, Seq\* to the side only, the side to Seq\* only, or not. */
export type LinkDirection = 'both' | 'out' | 'in' | 'none';

export interface LinkHostOptions {
  readonly hover?: LinkDirection;
  readonly select?: LinkDirection;
  readonly focus?: LinkDirection;
  /** What a selection from the side does to the view: revealed (the zoom kept), focused, or nothing. */
  readonly revealOnSelect?: 'reveal' | 'focus' | 'none';
  /** Whether back and forward bring the side's focus (a step that names a Location). */
  readonly followJumps?: boolean;
  /** The size gate a direction (`DefaultSyncLimits`), given to `toHost`. */
  readonly limits?: { readonly hover?: SyncLimits; readonly select?: SyncLimits };
}

const out = (d: LinkDirection | undefined) => d === undefined || d === 'both' || d === 'out';
const inward = (d: LinkDirection | undefined) => d === undefined || d === 'both' || d === 'in';

/**
 * Links a viewer to a host's side both ways through its map (_spec/commands.md "Host link"); returns the disposer. The
 * disposer, the side's `signal` or the viewer retiring ends the link once: what it lit goes at both ends (`highlight(null)`
 * when a hover it sent stands, the side's hover and channels here); the selection and the focus stay as they are.
 */
export function linkHost<T>(
  viewer: SeqViewer,
  side: HostSide<T>,
  map: HostMap<T>,
  options: LinkHostOptions = {},
): () => void {
  const hoverLimits = options.limits?.hover ?? DefaultSyncLimits.hover;
  const selectLimits = options.limits?.select ?? DefaultSyncLimits.select;
  const reveal = options.revealOnSelect ?? 'reveal';
  const followJumps = options.followJumps ?? true;
  /** The link's own: the hover the side gives (EC-141; the pointer taking it takes it from the link), its focus's home. */
  const owner = { link: 'host' };
  const offs: (() => void)[] = [];
  let disposed = false;
  /** The last hover sent (`null`: cleared or never). */
  let sentHover: T | null = null;
  /** The last selection sent, and the last set from the side (echoes by value). */
  let sentSelection: T | null = null;
  let fromSide: Location | undefined;
  /** The frame callback a selection message waits for (one a frame). */
  let selectionDue: number | undefined;
  /** While a message from the side is applied: what it moves is not sent back. */
  let inbound = false;
  let inboundJump: number | undefined;

  /** Whether the last hover and selection sent wait for a map's data (EC-169): sent again once it resolves. */
  let waitingHover = false;
  /** When the hover last changed other than by the side's (the pointer's own, or its leaving). */
  let lastOwnHover = Number.NEGATIVE_INFINITY;
  let waitingSelection = false;
  const none = { target: null, pending: false } as const;
  /** A Location as the host's target, and whether a map it could take waits for its data (the map's own result). */
  const toHost = (loc: Location, limits: SyncLimits): { readonly target: T | null; readonly pending?: boolean } =>
    isEmptyLocation(loc) ? none : map.toHost(loc, limits);
  const sameTarget = map.same;
  const same = (a: T | null, b: T | null) =>
    a === b || (a !== null && b !== null && sameTarget !== undefined && sameTarget(a, b));
  /** The side's target on Seq*'s systems; `undefined` when it names nothing. */
  const fromHost = (target: T | null): Location | undefined => {
    if (target === null) return undefined;
    const loc = map.fromHost(target);
    return isEmptyLocation(loc) ? undefined : loc;
  };
  const apply = (fn: () => void) => {
    if (disposed) return;
    inbound = true;
    try {
      fn();
    } finally {
      inbound = false;
      // a jump the side's focus made, told after this returns when it arrived inside a flush: never sent back
      inboundJump = viewer.view.jumps.value;
    }
  };

  // ---- out: the viewer's hover, selection and jumps ----

  const sendHover = () => {
    // the side's own hover, carried in, is never sent back: it only ends the pointer's sent before it
    const loc = viewer.hover.owner === owner ? undefined : viewer.hover.location();
    const { target, pending } = loc ? toHost(loc, hoverLimits) : none;
    // waiting for a map's data: held (the last sent stays), never sent as nothing; sent once it resolves
    waitingHover = !!pending;
    if (pending && target === null) return;
    if (same(target, sentHover)) return;
    sentHover = target;
    side.highlight(target);
  };
  if (out(options.hover))
    offs.push(
      viewer.hover.version.listen(() => {
        if (viewer.hover.owner !== owner) lastOwnHover = performance.now();
        sendHover();
      }),
    );

  const sendSelection = () => {
    selectionDue = undefined;
    if (disposed) return;
    const shown = viewer.selection.value.value.shown;
    if (fromSide && locationsEqual(shown, fromSide)) return;
    fromSide = undefined;
    const { target, pending } = toHost(shown, selectLimits);
    waitingSelection = !!pending;
    if (pending && target === null) return;
    if (same(target, sentSelection)) return;
    sentSelection = target;
    side.select(target);
  };
  if (out(options.select))
    offs.push(
      viewer.selection.value.listen(() => {
        // a drag moves it every pointer event: one message a frame
        if (selectionDue !== undefined) return;
        selectionDue = requestFrameCallback(sendSelection);
      }),
    );

  // a click the side decides: told at once, as the host's target (nothing when it names none)
  if (out(options.select) && side.pick)
    offs.push(
      viewer.selection.picked.listen((p) => {
        if (disposed || !p) return;
        if (isEmptyLocation(p.shown)) return side.pick!(null, p.modifiers, p.count);
        const t = toHost(p.shown, selectLimits).target;
        if (t !== null) side.pick!(t, p.modifiers, p.count);
      }),
    );

  if (out(options.focus))
    offs.push(
      viewer.view.jumps.listen(() => {
        const j = viewer.view.lastJump;
        if (inbound || viewer.view.jumps.value === inboundJump || !j?.location) return;
        if ((j.kind === 'back' || j.kind === 'forward') && !followJumps) return;
        const t = toHost(j.location, selectLimits).target;
        if (t === null) return;
        // the host's focus from here on: its clearing returns to the view before it
        if (j.kind === 'focus') viewer.view.focusSent(owner);
        side.focus(t, { durationMs: j.durationMs });
      }),
    );

  // data arriving (the store's nodes): what waited for it is sent again
  if (out(options.hover) || out(options.select))
    offs.push(
      viewer.store.store.nodeVersion.listen(() => {
        if (disposed) return;
        if (waitingHover) sendHover();
        if (waitingSelection && selectionDue === undefined) sendSelection();
      }),
    );

  // ---- in: the side's hover, selection and focus ----

  if (inward(options.hover) && side.onHover)
    offs.push(
      side.onHover((target, at = performance.now()) =>
        apply(() => {
          // a hover the pointer has since overtaken (it happened before the pointer's last own hover) is stale
          if (at < lastOwnHover) return;
          const loc = fromHost(target);
          // a stale null (the pointer took the hover since) clears nothing: only the link's own
          if (loc) viewer.hover.setLocation(loc, owner);
          else viewer.hover.clear(owner);
        }),
      ),
    );

  if (inward(options.select) && side.onSelect) {
    // what is selected as the link is made is shown, not gone to
    let starting = true;
    offs.push(
      side.onSelect((target) =>
        apply(() => {
          const loc = fromHost(target);
          if (!loc) {
            viewer.selection.clear();
            fromSide = viewer.selection.value.value.shown;
            sentSelection = null;
            return;
          }
          // the same atoms of another frame, or what was selected here, back: nothing to go to
          const moves = !starting && !locationsEqual(loc, viewer.selection.value.value.shown);
          viewer.selection.set({ elements: EmptyKeys, location: loc, shown: loc });
          fromSide = loc;
          sentSelection = target;
          if (!moves) return;
          // the host's move, no hand's (_spec/models.md "ViewModel", Home)
          viewer.view.automatic(() => {
            if (reveal === 'reveal') viewer.addresses.revealLocation(loc);
            else if (reveal === 'focus') viewer.addresses.focusLocation(loc);
          });
        }),
      ),
    );
    starting = false;
  }

  if (inward(options.focus) && side.onFocus)
    offs.push(
      side.onFocus((target, lost) =>
        apply(() => {
          const loc = fromHost(target);
          if (loc) viewer.view.hostFocus(() => viewer.addresses.focusLocation(loc), owner);
          else if (lost) viewer.view.dropHome(owner);
          else viewer.view.focusCleared(viewer.config.focus.cleared, owner);
        }),
      ),
    );

  // the side's own channels, lit in theirs (never sent back: Seq*'s highlight channels go nowhere)
  const channels = new Set<string>();
  if (side.onChannel)
    offs.push(
      side.onChannel((channel, target, look) => {
        if (disposed) return;
        const loc = fromHost(target);
        if (!loc) {
          channels.delete(channel);
          viewer.highlight.clear(channel);
          return;
        }
        channels.add(channel);
        viewer.highlight.set(channel, {
          elements: EmptyKeys,
          location: loc,
          shown: loc,
          ...(look?.color === undefined ? {} : { color: look.color }),
          ...(look?.label === undefined ? {} : { label: look.label }),
        });
      }),
    );

  // a pointer resting on the view as the link is made: what it is on is said, as its next move would not (the same
  // position is no new hover)
  if (out(options.hover) && viewer.hover.location()) sendHover();

  // ---- the end: the disposer, the side going, the viewer retiring ----

  const dispose = () => {
    if (disposed) return;
    // a selection made in this frame is told before the end; a viewer or a side that goes takes it with it
    if (selectionDue !== undefined) {
      cancelFrameCallback(selectionDue);
      if (!viewer.retiredSignal.aborted && !side.signal?.aborted) sendSelection();
    }
    disposed = true;
    for (const off of offs.splice(0)) off();
    // what it lit goes; the selection and the focus are the host's, and an unlink says nothing about them
    if (sentHover !== null) side.highlight(null);
    viewer.hover.clear(owner);
    // a link made again over the same view still clears the focus this one made
    viewer.view.leaveHome(owner);
    for (const c of channels) viewer.highlight.clear(c);
    channels.clear();
  };
  const ends = [side.signal, viewer.retiredSignal];
  for (const s of ends) {
    if (!s) continue;
    if (s.aborted) {
      dispose();
      break;
    }
    s.addEventListener('abort', dispose, { once: true });
    offs.push(() => s.removeEventListener('abort', dispose));
  }
  return dispose;
}
