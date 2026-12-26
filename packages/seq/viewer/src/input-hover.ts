/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import type { Hit as RenderHit } from '@molstar/seq-core/render';
import type { HoverBehavior, HoverCardBehavior } from '@molstar/seq-viewer/behaviors';
import { upright } from './input-geometry.js';
import { type Hit, isUnobserved, unobservedRanges } from '@molstar/seq-viewer/models';
import type { SeqViewer } from './viewer.js';
import type { ModifierKeys } from './input-modifiers.js';
import type { FrameProbe } from './input-probe.js';

/** The pointer over the canvas: where it rests, the hover and `inert` that follow it, the window part it lights. */
export class PointerHover {
  /** The pointer's last place while it rests over the canvas (EC-143's re-hit reads it). */
  x = Number.NaN;
  y = Number.NaN;

  /** The window part under the pointer (a rail's, a ring's): it lights; copied, kept while it holds. */
  windowHit: RenderHit | undefined;

  /**
   * The unobserved position under the pointer that the host keeps inert (`selection.unobserved`): nothing hovers there,
   * a lens is over it (_spec/models.md "Lenses"). One record, reused: `inertMoved` says it changed.
   */
  readonly inert = {
    on: false,
    section: '',
    system: '',
    position: 0,
    layer: undefined as string | undefined,
  };
  readonly inertMoved = new State(0);

  /** The pointer as the hover card is told it (reused). */
  readonly pointerAt = new Float64Array(2);

  constructor(
    private readonly viewer: SeqViewer,
    private readonly probe: FrameProbe,
    private readonly modifiers: ModifierKeys,
  ) {}

  private get hoverBehavior(): HoverBehavior | undefined {
    return this.viewer.behavior<HoverBehavior>('hover');
  }

  /**
   * The hover card, by name and only when listed (no issue when not: they are no gesture's), so a
   * viewer without them bundles nothing of theirs.
   */
  get card(): HoverCardBehavior | undefined {
    return this.viewer.behaviors.get('hoverCard');
  }

  /** Whether the pointer is over the canvas. */
  get resting(): boolean {
    return !Number.isNaN(this.x);
  }

  /** The window under the pointer as lit: copied when it changes (its section, part, navigator or layer), a frame asked. */
  windowHover(hit: RenderHit | undefined): void {
    const h = hit?.target === 'window' && hit.part ? hit : undefined;
    const w = this.windowHit;
    // outside a window its place is marked (the rail's `markAt`): a move along it is a change, drawn at every move
    const place = h?.part === 'outside' && h.position !== w?.position;
    if (
      !place &&
      h?.section === w?.section &&
      h?.part === w?.part &&
      h?.navigator === w?.navigator &&
      h?.layer === w?.layer
    )
      return;
    this.windowHit = h && { ...h };
    this.viewer.schedule();
  }

  /**
   * A drag-select ended (released or cancelled): the hover where the pointer rests again, and a frame (what follows the
   * frame: a host's twin waiting for the release).
   */
  back(): void {
    if (this.resting) this.follow(this.probe.hitAt(this.x, this.y));
    this.viewer.schedule();
  }

  /** The hover follows a hit, and `inert` with it: written before the hover changes, told after. */
  follow(hit: Hit | undefined): void {
    const inert = hit !== undefined && this._isInert(hit);
    const moved = this._setInert(inert ? hit : undefined);
    this.hoverBehavior?.move(inert ? undefined : this._hoverable(hit), this.modifiers.record);
    if (moved) this.inertMoved.set(this.inertMoved.value + 1);
  }

  unhover(): void {
    const moved = this._setInert(undefined);
    this.hoverBehavior?.leave();
    if (moved) this.inertMoved.set(this.inertMoved.value + 1);
  }

  private _setInert(hit: Hit | undefined): boolean {
    const at = this.inert;
    const section = hit && (hit.section ?? this.viewer.hover.sectionOf(hit.layer));
    if (!hit || section === undefined || hit.system === undefined) {
      const was = at.on;
      at.on = false;
      return was;
    }
    const position = Math.floor(hit.position!);
    if (
      at.on &&
      at.position === position &&
      at.system === hit.system &&
      at.section === section &&
      at.layer === hit.layer
    )
      return false;
    at.on = true;
    at.section = section;
    at.system = hit.system;
    at.position = position;
    at.layer = hit.layer;
    return true;
  }

  /** A unit's unobserved position the host keeps inert (`selection.unobserved`): no hover, no card. */
  private _isInert(hit: Hit): boolean {
    return (
      !hit.element &&
      hit.position !== undefined &&
      this.viewer.config.selection.unobserved === 'inert' &&
      isUnobserved(unobservedRanges(this.viewer.spec.model.value, hit.system), Math.floor(hit.position))
    );
  }

  /** What the hover model (and so the card and the data hover) takes of a hit: a rail's is the rail's own, none. */
  private _hoverable(hit: Hit | undefined): Hit | undefined {
    if (hit?.target !== 'window') return hit;
    const n = hit.navigator;
    return n === 'rail' || upright(n) ? undefined : hit;
  }

  interrupt(): void {
    this.card?.interrupt();
    this.viewer.interrupted.set(this.viewer.interrupted.value + 1);
  }
}
