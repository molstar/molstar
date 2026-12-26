/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Node as SpecNode } from '@molstar/core/repr/tree';
import { RowsRail, SectionRail, railUnitAt } from '@molstar/seq-core/render';
import type { HeaderActionEntry } from './header-entries.js';
import { DomHost } from '@molstar/ui/dom/host';
import { CladeActions, type ModifierState } from '@molstar/seq-viewer/bindings';
import type { NavigatorBehavior, SelectBehavior } from '@molstar/seq-viewer/behaviors';
import { trackOfLayer } from '@molstar/seq-viewer/behaviors/two-axes';
import { upright } from './input-geometry.js';
import {
  type Anchor,
  type Emphasized,
  type Hit,
  type HitTarget,
  hitTarget,
  isNothing,
} from '@molstar/seq-viewer/models';
import type { SeqViewer } from './viewer.js';
import type { KeyState, ClickState } from './input-types.js';
import type { ModifierKeys } from './input-modifiers.js';
import type { FrameProbe } from './input-probe.js';
import type { PressDrag } from './input-press.js';
import type { WheelInput } from './input-wheel.js';
import { focusOf, blockFit, locationOf } from './input-focus.js';

/** Clicks and double-clicks through the bindings, and what a double-click gives back of its first click. */
export class ClickInput {
  /** When the last click came (`DomHost.now`): what a double click may still take back is not said yet. */
  clickedAt = Number.NEGATIVE_INFINITY;

  /** How many times the selection changed: what a click cleared is given back only if nothing changed it since. */
  private _selectionChanges = 0;

  /**
   * What the first click of a double-click changed (clicking the only selected element cleared it; a Shift+click
   * extended it), until the next click: the selection before and after it.
   */
  private _cleared: { value: Emphasized; anchor: Anchor | undefined; changes: number } | undefined;

  clicking: string | undefined;

  constructor(
    private readonly viewer: SeqViewer,
    private readonly probe: FrameProbe,
    private readonly press: PressDrag,
    private readonly wheel: WheelInput,
    private readonly modifiers: ModifierKeys,
  ) {
    viewer.selection.value.subscribe(() => this._selectionChanges++);
  }

  private get selectBehavior(): SelectBehavior | undefined {
    return this.viewer.behavior<SelectBehavior>('select');
  }

  private get navigatorBehavior(): NavigatorBehavior | undefined {
    return this.viewer.behavior<NavigatorBehavior>('navigator');
  }

  /** A click's binding scoped to the hit's layer type, run with the hit (`_runScoped`). */
  private _scoped(gesture: 'click', section: string, x: number, y: number, mods: ModifierState): boolean {
    const hit = this.probe.hitAt(x, y);
    return !!hit && hit.layer !== undefined && this._runScoped(gesture, section, hit, mods, hitTarget(hit));
  }

  /**
   * Runs the action a binding scoped to the hit's layer type gives the gesture there, with a copy of the hit; false when
   * there is none (_spec/behaviors.md "Bindings", Scoped).
   */
  private _runScoped(
    gesture: 'click' | 'double-click',
    section: string,
    hit: Hit,
    mods: ModifierState,
    target: HitTarget,
  ): boolean {
    const type = hit.layer === undefined ? undefined : this.probe.layerTypeOf(section, hit.layer);
    const own = type && this.viewer.bindings.resolveIn(type, gesture, mods, target);
    if (!own) return false;
    this.viewer.runCommand(own, { section, hit: { ...hit } });
    return true;
  }

  /**
   * A click at (x, y) through the bindings (select, extend, toggle, clear): what was hit is the granularity. The click
   * that ends a drag, and the second click of a double-click, are not clicks. True when a binding took it.
   */
  click(x: number, y: number, e: ClickState = {}): boolean {
    if (this.viewer.retired) return false;
    // a jump's motion stops where it is drawn: the input reads one picture
    this.viewer.stopMotion();
    this._secondClick = (e.detail ?? 1) > 1;
    this.clickedAt = DomHost.now();
    // what a click cleared is kept for that click's double-click only: any click but a double-click's second drops it
    if ((e.detail ?? 1) <= 1) this._cleared = undefined;
    // a rail's click: outside its window it centres there (a jump, its own step); its second a double-click's
    const rr = this.press.rowsRailClick;
    if (rr) {
      this.press.rowsRailClick = undefined;
      this.press.suppressClick = false;
      if (rr.window.hit?.navigator === SectionRail)
        this.press.sectionRailGesture.click(rr.track, rr.part, rr.at, e.detail ?? 1);
      else this.press.rowsRailGesture?.click(rr.track, rr.part, rr.at, rr.window, e.detail ?? 1);
      return true;
    }
    const rc = this.press.railClick;
    if (rc) {
      this.press.railClick = undefined;
      this.press.suppressClick = false;
      this.navigatorBehavior?.click(rc.section, rc.part === 'outside' ? rc.at : undefined, e.detail ?? 1);
      return true;
    }
    // a rows layer's column title: the rows ordered by its field (one patch), again the other direction; before the
    // double-click's drop, so a fast second click flips too (the order read from the spec as it is now)
    const title = this.viewer.hit(x, y);
    if (title?.target === 'column-title' && title.state !== undefined) {
      let n: SpecNode | undefined = this.viewer.spec.root.value;
      for (const id of title.layer.split('/').filter(Boolean)) n = n?.children?.find((c) => c.id === id);
      const now = n?.params?.order as { field?: unknown; direction?: unknown } | undefined;
      const here = typeof now === 'object' && now?.field === title.state;
      // ascending, descending, then none: the third click clears this column's sort
      if (here && now!.direction === 'descending')
        void this.viewer.execute('rows.unsort', { track: trackOfLayer(title.layer) });
      else
        void this.viewer.execute('rows.order', {
          track: trackOfLayer(title.layer),
          order: { field: title.state, direction: here ? 'descending' : 'ascending' },
        });
      this.press.suppressClick = false;
      return true;
    }
    if (this.press.suppressClick) {
      this.press.suppressClick = false;
      return false;
    }
    if ((e.detail ?? 1) > 1) {
      this._restoreCleared();
      // a host's clicks (`clicks: 'pick'`): the second click told too, its count 2 (the host's double-click decides
      // it); the grammar takes none
      const select = this.selectBehavior;
      const section = select ? this.probe.sectionAt(y) : undefined;
      const hit = select ? this.probe.hitAt(x, y) : undefined;
      return (
        !!select &&
        !!hit &&
        select.click(section, { ...hit, ...(section !== undefined ? { section } : {}) }, this.modifiers.of(e), 2)
      );
    }
    const chip = this.viewer.hit(x, y);
    // the hidden-columns chip: its hover names them, a click does nothing
    if (chip?.target === 'columns-hidden') return true;
    // a narrow frame's tree toggle: the tree opened (session state, `rows.tree`)
    if (chip?.target === 'tree-toggle') {
      void this.viewer.execute('rows.tree', { track: trackOfLayer(chip.layer) });
      return true;
    }
    // a header's parts are never a selection's (_spec/behaviors.md "Input"): the `headers` behavior's (by name: a viewer
    // without it bundles none of it); without it a state listed as an entry with the layers it is about runs that
    // entry's command over them (the "n filtered" chip clears its layers' filters), the other states are facts
    const t = chip?.target;
    if (chip && (t === 'header-state' || t === 'header-slot' || t === 'header-label' || t === 'section-header')) {
      const headers = this.viewer.behaviors.get('headers');
      if (headers) headers.click(x, y, this.probe.touch);
      else if (t === 'header-state') {
        const command = this.viewer.registry.find(
          (r): r is HeaderActionEntry =>
            r.kind === 'header-action' && (r as HeaderActionEntry).entry.name === chip.state,
        )?.entry.command;
        const st = this.viewer.frame?.layout.sections
          .flatMap((s) => s.tracks)
          .find((x) => x.track.address === chip.layer)
          ?.header?.states.find((s) => s.name === chip.state);
        if (command && st?.addresses) void this.viewer.execute(command, { addresses: st.addresses });
      }
      return true;
    }
    // a section's chevron: its bound command (a folded line's ▸ opens the section by default, an open header line's ▾
    // folds it), never a selection's
    if (chip && t === 'section-fold') {
      const action = this.viewer.bindings.resolve('click', this.modifiers.of(e), 'section-fold');
      const folded = !this.viewer.view.isSectionFolded(chip.layer);
      if (action !== undefined) void this.viewer.execute(action, { section: chip.layer, folded });
      return true;
    }
    // a group of tracks' header: its bound command (folds or opens the group by default), never a selection's
    if (chip && t === 'group-header') {
      const action = this.viewer.bindings.resolve('click', this.modifiers.of(e), 'group-header');
      if (action !== undefined) void this.viewer.execute(action, { address: chip.layer });
      return true;
    }
    // a binding scoped to the hit's layer type (an extension's) wins there: run with the hit
    const section = this.probe.sectionAt(y);
    if (section !== undefined && this._scoped('click', section, x, y, this.modifiers.of(e))) return true;
    // the rest is a selection's (none without the select behavior)
    const select = this.selectBehavior;
    if (!select) return false;
    // a tree node's click: its bound command (toggles the clade's fold by default), unless it is a selection's
    if (chip?.target === 'tree-node' && chip.element) {
      const action = this.viewer.bindings.resolve('click', this.modifiers.of(e), 'tree-node');
      if (action !== undefined && !action.startsWith('selection.')) {
        void this.viewer.execute(action, { track: trackOfLayer(chip.layer), clade: chip.element.key });
        return true;
      }
    }
    const hit = this.probe.hitAt(x, y);
    const sel = this.viewer.selection;
    const before = sel.value.value;
    const anchor = sel.anchor;
    // the behavior keeps nothing of the reused record but what it copies
    this.clicking = section;
    let taken: boolean;
    try {
      taken = select.click(
        section,
        hit ? { ...hit, ...(section !== undefined ? { section } : {}) } : undefined,
        this.modifiers.of(e),
      );
    } finally {
      this.clicking = undefined;
    }
    // a click that cleared the selection may be a double-click's first: kept until the next click says; so is a
    // Shift+click's extend (a Shift+double-click zooms out and selects nothing)
    const after = sel.value.value;
    if ((!isNothing(before) && isNothing(after)) || (e.shiftKey && after !== before))
      this._cleared = { value: before, anchor, changes: this._selectionChanges };
    return taken;
  }

  /** The last click was a double-click's second: its `dblclick` comes next. */
  private _secondClick = false;

  /** A double-click's second click (or its `dblclick`) gives back what its first click changed, while it stands. */
  private _restoreCleared(): void {
    const c = this._cleared;
    this._cleared = undefined;
    if (c && this._selectionChanges === c.changes) this.viewer.selection.set(c.value, c.anchor);
  }

  /** A double-click: the bound command, with the element or position under the pointer as what to focus. */
  doubleClick(x: number, y: number, e: KeyState = {}): boolean {
    if (this.viewer.retired) return false;
    // a jump's motion stops where it is drawn: the input reads one picture; but its own second click stopped what ran, so
    // one that runs now is what that click began (a host's focus)
    if (!this._secondClick) this.viewer.stopMotion();
    this._secondClick = false;
    this._restoreCleared();
    const section = this.probe.sectionAt(y);
    if (section === undefined) return false;
    const mods = this.modifiers.of(e);
    const hit = this.probe.hitAt(x, y);
    // on a rows rail: its window resets the rows' zoom; outside it nothing (its first click centred, or not)
    if (hit?.target === 'window' && upright(hit.navigator)) {
      if (hit.navigator === RowsRail && hit.part !== 'outside' && hit.layer !== undefined)
        this.press.rowsRailGesture?.resetZoom(hit.layer);
      return true;
    }
    // on a ruler rail: the navigator's double-click (fit, or fitted a window `navigator.zoomPx` px wide there)
    const rail = hit?.target === 'window' && hit.navigator === 'rail' ? this.probe.railOf(section) : undefined;
    const nav = this.navigatorBehavior;
    if (rail && nav)
      return nav.doubleClick(
        section,
        railUnitAt(rail, x),
        (this.viewer.config.navigator.zoomPx / Math.max(1e-9, rail.width)) * rail.total,
      );
    // over a plot every point is a cell's, a gap between blocks too: it zooms as a cell does, never fits
    const p = this.viewer.placementOf(section);
    const inPlot = this.probe.overPlot(section, x, y);
    const target = inPlot ? 'cell' : hitTarget(hit);
    // a binding scoped to the hit's layer type (an extension's) wins there: run with the hit
    if (hit && this._runScoped('double-click', section, hit, mods, target)) return true;
    const action = this.viewer.bindings.resolve('double-click', mods, target);
    if (action === undefined) return false;
    // an idle ring's chromosome (its label, its arc) opens as its zoom in does; a ribbon or a stem (an extension's
    // layer, a pairs layer) keeps its meaning, as a double-click bound to something but the focus or the fit does
    if (
      (action === 'view.focus' || action === 'view.fit') &&
      !(hit?.layer !== undefined && this.probe.isLink(section, hit.layer)) &&
      this.wheel.ringCut.open(section, x, y)
    )
      return true;
    // a clade's command on a summary row (its element the clade): the clade it names
    if (hit?.target === 'summary-row' && hit.element && hit.layer !== undefined && CladeActions.includes(action)) {
      void this.viewer.execute(action, { track: trackOfLayer(hit.layer), clade: hit.element.key });
      return true;
    }
    // a step zoom is about the pointer (the unit the placement has under it), by the double-click's own factor
    const pt = p && this.probe.placed(p, x, y);
    const at = p && pt && (pt.kind === 'data' || pt.kind === 'gap') ? p.offsetAt(x, y) : -1;
    // a grid's cell (or a gap in its plot): its focus zooms a step about the pointer on both axes (`cell`), never a
    // jump to its two residues; on a grid whose y follows x the point keeps its place on x, y following
    const cell = inPlot && at >= 0;
    const atY = cell ? this.probe.offsetYAt(section, x, y) : undefined;
    // on a block with nothing under the point (its label, its band's ground) or only a position (a ruler, letters, a
    // value: no item to focus): fit it, and from that fit the whole (`navigator.doubleClick: toggle-fit`, one level
    // deeper; never a zoom to one base of a chromosome)
    const positional = !!hit && !hit.element && !hit.extent && !hit.hull;
    const hull = hit ? focusOf(this.viewer, section, hit) : undefined;
    const block =
      !cell && ((!hull && action === 'view.fit') || positional)
        ? blockFit(this.viewer, this.probe, section, p, x, y)
        : undefined;
    if (block === 'whole' && positional) {
      this.viewer.runCommand('view.fit', { section });
      return true;
    }
    if (block && block !== 'whole') {
      this.viewer.runCommand('view.focus', { section, focus: block });
      return true;
    }
    // a position alone (a ruler's) where a unit is under a pixel: one zoom step about the pointer, never the closest
    // zoom to a base (chr17 at the fit to 20 bases); a unit that is drawn (a letter) still focuses
    const shown = this.viewer.frame?.layout.sections.find((x) => x.section.address === section);
    const scale = shown?.layout.name === 'tracks' ? Math.abs(shown.axis?.scale ?? 1) : 1;
    if (positional && !cell && !block && at >= 0 && scale < 1 && action === 'view.focus') {
      this.viewer.runCommand('view.zoom-in', {
        section,
        at,
        step: this.viewer.config.navigate.doubleClickZoomStep,
      });
      return true;
    }
    const focus = hull ?? (cell ? { start: Math.floor(at), end: Math.floor(at) + 1 } : undefined);
    const location = hull && hit ? locationOf(this.viewer, hit) : undefined;
    this.viewer.runCommand(action, {
      section,
      ...(focus ? { focus } : {}),
      ...(location ? { location } : {}),
      ...(at >= 0 ? { at } : {}),
      ...(cell ? { cell: true } : {}),
      ...(atY !== undefined ? { atY } : {}),
      step: this.viewer.config.navigate.doubleClickZoomStep,
    });
    return true;
  }
}
