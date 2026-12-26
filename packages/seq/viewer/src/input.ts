/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import type { Hit as RenderHit } from '@molstar/seq-core/render';
import { type PartCursor, partCursor } from './part-cursor.js';
import { FingerHold } from './finger-hold.js';
import { upright } from './input-geometry.js';
import { hitTarget } from '@molstar/seq-viewer/models';
import type { SeqViewer } from './viewer.js';
import { type KeyState, type ClickState, DragSlop, type WheelState } from './input-types.js';
import { ModifierKeys } from './input-modifiers.js';
import { FrameProbe } from './input-probe.js';
import { PointerHover } from './input-hover.js';
import { PressDrag } from './input-press.js';
import { WheelInput } from './input-wheel.js';
import { ClickInput } from './input-click.js';
import { KeyInput } from './input-keys.js';

// The viewer's input (_spec/behaviors.md "Input"): pointer, wheel and key events in canvas coordinates (CSS px from the
// canvas's top left), DOM-free, so the mounted UI only translates events and a test drives the same calls. Every
// gesture goes through the binding table: what a drag, a wheel or a pinch does is the table's, the behaviors do it.
// Per pointer move nothing is allocated: one hit record and one modifiers record are reused.

export { type ClickState, DragSlop, type KeyState, type WheelState } from './input-types.js';

export class ViewerInput {
  /** A finger held still (the lenses'): its slide a hover. */
  readonly hold = new FingerHold();

  private readonly _modifiers = new ModifierKeys();
  private readonly _probe: FrameProbe;
  private readonly _hover: PointerHover;
  private readonly _press: PressDrag;
  private readonly _wheel: WheelInput;
  private readonly _click: ClickInput;
  private readonly _keys: KeyInput;

  constructor(private readonly viewer: SeqViewer) {
    this._probe = new FrameProbe(viewer);
    this._hover = new PointerHover(viewer, this._probe, this._modifiers);
    this._press = new PressDrag(viewer, this._probe, this._hover, this._modifiers);
    this._wheel = new WheelInput(viewer, this._probe, this._hover, this._modifiers);
    this._keys = new KeyInput(viewer, this._probe, this._hover, this._press, this._modifiers);
    this._click = new ClickInput(viewer, this._probe, this._press, this._wheel, this._modifiers);
  }

  /** Cmd is `mod` on macOS, Ctrl elsewhere. */
  get mac(): boolean {
    return this._modifiers.mac;
  }
  set mac(mac: boolean) {
    this._modifiers.mac = mac;
  }

  get inert(): PointerHover['inert'] {
    return this._hover.inert;
  }

  get inertMoved(): State<number> {
    return this._hover.inertMoved;
  }

  /** The window part under the pointer, lit (a rail's, a ring's); undefined elsewhere. */
  get windowHit(): RenderHit | undefined {
    return this._hover.windowHit;
  }

  /** The window being dragged (a rail's grows while its drag runs). */
  get dragHit(): RenderHit | undefined {
    return this._press.dragHit;
  }

  /**
   * The cursor over the canvas by the part (`partCursor`): a rail's grip resizes along the rail, its body grabs
   * (`grabbing` while dragged), outside it a click centres; a ring's window grabs.
   */
  get cursor(): PartCursor | undefined {
    const h = this._press.dragHit ?? this._hover.windowHit;
    if (!h?.part) return undefined;
    if (h.navigator !== 'rail' && !upright(h.navigator)) return h === this._press.dragHit ? 'grabbing' : 'grab';
    return partCursor(h.part, h.navigator === 'rail' ? 'positions' : 'rows', h === this._press.dragHit);
  }

  /** Where the pointer is on the canvas, px; NaN: off it. */
  get pointerX(): number {
    return this._hover.x;
  }
  get pointerY(): number {
    return this._hover.y;
  }

  /** Whether the pointer is over the canvas. */
  get resting(): boolean {
    return this._hover.resting;
  }

  /** The section of the layout at a y (a pointer over its label, its tracks or the gaps within), by address. */
  sectionAt(y: number): string | undefined {
    return this._probe.sectionAt(y);
  }

  /**
   * The display unit under a page point on a section, from its placement in the last frame (_spec/behaviors.md "Input":
   * the layout's inverse, never the input's arithmetic): the nearest when between lines or in a gutter.
   */
  offsetAt(section: string, x: number, y: number): number | undefined {
    return this._probe.offsetAt(section, x, y);
  }

  /** The display unit down a grid's y under a page point (its plot's second axis), undefined elsewhere. */
  offsetYAt(section: string, x: number, y: number): number | undefined {
    return this._probe.offsetYAt(section, x, y);
  }

  /**
   * A drag-select's moves since the last frame, applied once (_spec/models.md "SelectionModel and HighlightModel",
   * Drags): the hit under the pointer's last place, the selection written to it, the scroll past the box's edge. What
   * the viewer's frame calls before it reads the emphasis, and what the release calls before it ends the drag.
   */
  applyDrag(): void {
    this._press.applyDrag();
  }

  /** The pointer moved to (x, y): a drag pans, and the hover follows through the bindings. */
  move(x: number, y: number, e: KeyState = {}): void {
    if (this.viewer.retired) return;
    this._hover.x = x;
    this._hover.y = y;
    this._probe.touch = e.pointerType === 'touch';
    this.hold.moved(x, y);
    const mods = this._modifiers.of(e);
    const d = this._press.drag;
    if (d && !d.moved && Math.max(Math.abs(x - d.x0), Math.abs(y - d.y0)) >= DragSlop) {
      d.moved = true;
      // a drag-select hovers nothing while it runs (its hover goes now, comes back on release)
      if (d.select) this._hover.unhover();
    }
    if (d?.select && d.moved) {
      this._press.selectMove(d, x, y);
      const card = this._hover.card;
      if (card) {
        this._hover.pointerAt[0] = x;
        this._hover.pointerAt[1] = y;
        card.pointer(this._hover.pointerAt, true);
      }
      return;
    }
    const hit = this._probe.hitAt(x, y);
    this._hover.windowHover(this._probe.renderHit);
    if (d) this._press.dragTo(x, y, mods);
    this._hover.follow(hit);
    // the card is told where the pointer is (two numbers): it shows on rest, hides while a drag runs
    // in an array: two fractional numbers passed to a call that is not inlined are boxed (a move allocates nothing)
    const card = this._hover.card;
    if (card) {
      this._hover.pointerAt[0] = x;
      this._hover.pointerAt[1] = y;
      card.pointer(this._hover.pointerAt, d !== undefined && d.moved);
    }
  }

  /** The focus left the canvas. */
  blur(): void {
    this.setSpace(false);
    this.leave();
    this._hover.interrupt();
  }

  /** A finger was held where it went down: its press ends with no effect, and it hovers from there. */
  private _held(x: number, y: number): boolean {
    const d = this._press.drag;
    if (this.viewer.retired || d?.window) return false;
    this._press.abandon();
    this.hold.held = true;
    this.move(x, y, { pointerType: 'touch' });
    return true;
  }

  /** The pointer left the canvas: the hover it owned goes, and no re-hit follows. */
  leave(): void {
    this._hover.x = this._hover.y = Number.NaN;
    // a rail never stays lit (grown) without a pointer over it or its drag running
    this._hover.windowHover(undefined);
    this._hover.unhover();
    this._hover.card?.leave();
  }

  /**
   * A resting pointer hit again (EC-143): the view moved under it, so what it is over is not what it was. Once a frame
   * (the viewer's draw asks after a layout); true when the hover changed.
   */
  rehit(): boolean {
    if (this.viewer.retired || !this.resting || this._press.drag) return false;
    const before = this.viewer.hover.version.value;
    this._hover.follow(this._probe.hitAt(this._hover.x, this._hover.y));
    return this.viewer.hover.version.value !== before;
  }

  /** The primary button went down at (x, y): a drag begins when the bindings give one here. */
  down(x: number, y: number, e: KeyState = {}): boolean {
    if (this.viewer.retired) return false;
    // a jump's motion stops where it is drawn: the input reads one picture
    this.viewer.stopMotion();
    // a press may begin a drag: the card goes until the hover rests again
    this._hover.interrupt();
    this._press.reset();
    this._probe.touch = e.pointerType === 'touch';
    if (this._probe.touch) this.hold.start(x, y, () => this._held(x, y));
    else this.hold.stop();
    const inSection = this._probe.sectionAt(y);
    const section = inSection ?? this._probe.bandAt(y);
    if (section === undefined) return false;
    const mods = this._modifiers.of(e);
    // a section's wheel still pending lands first: the press reads the model
    this._wheel.applyPending();
    return this._press.begin(x, y, section, inSection, mods);
  }

  /**
   * The button went up (or the gesture was cancelled). The platform calls it more than once for one press (`pointerup`,
   * then `lostpointercapture`): only the call that ends a drag touches what follows it.
   */
  up(): void {
    // a held finger lifted: what it was over goes with it, and it is no click
    if (this.hold.lift()) return this.leave();
    this._press.up();
  }

  /** When the last click came (`DomHost.now`): what a double click may still take back is not said yet. */
  get clickedAt(): number {
    return this._click.clickedAt;
  }

  /**
   * A click at (x, y) through the bindings (select, extend, toggle, clear): what was hit is the granularity. The click
   * that ends a drag, and the second click of a double-click, are not clicks. True when a binding took it.
   */
  click(x: number, y: number, e: ClickState = {}): boolean {
    return this._click.click(x, y, e);
  }

  get dragging(): boolean {
    return this._press.drag !== undefined;
  }

  /** The section a drag-select or a click is selecting in, while it does (a linked reveal leaves it be). */
  get selectingIn(): string | undefined {
    return this._press.drag?.select ? this._press.drag.section : this._click.clicking;
  }

  /**
   * A wheel at (x, y). A trackpad's pinch arrives as a wheel with Ctrl held and small pixel deltas: it is the `pinch`
   * gesture (`pointer.pinchFromCtrlWheel`), its zoom factor `exp(-deltaY · pinchSpeed)`; any other wheel is the `wheel`
   * gesture. True when a binding took it, and always over a plot's box (the wheel over a plot is the plot's: at an
   * axis's end it stops there and the page does not scroll); elsewhere the page should not scroll when true.
   */
  wheel(x: number, y: number, e: WheelState): boolean {
    return this._wheel.wheel(x, y, e);
  }

  /** A double-click: the bound command, with the element or position under the pointer as what to focus. */
  doubleClick(x: number, y: number, e: KeyState = {}): boolean {
    return this._click.doubleClick(x, y, e);
  }

  /**
   * A mouse's side button (back or forward) at (x, y): the bound command (`view.back`, `view.forward` by default). True
   * when one ran, so the page does not go back in its own history.
   */
  sideButton(which: 'back' | 'forward', x: number, y: number, e: KeyState = {}): boolean {
    if (this.viewer.retired) return false;
    this._sideTaken = undefined;
    const section = this._probe.sectionAt(y) ?? this.viewer.view.resolved.value?.sections[0]?.address;
    const action = this.viewer.bindings.resolve(
      `${which}-button`,
      this._modifiers.of(e),
      hitTarget(this._probe.hitAt(x, y)),
    );
    if (action === undefined) return false;
    // only a command that can act takes the button: with no step to go, the page keeps its own Back
    const ctx = { section };
    const can = this.viewer.commands.find((c) => c.id === action)?.when?.(ctx as never);
    if (can !== undefined && can !== true) return false;
    this._sideTaken = which;
    this.viewer.runCommand(action, ctx);
    return true;
  }

  /** Whether the side button's press was taken (its release is then not the page's), once. */
  sideButtonTaken(which: 'back' | 'forward'): boolean {
    const taken = this._sideTaken === which;
    this._sideTaken = undefined;
    return taken;
  }

  private _sideTaken: 'back' | 'forward' | undefined;

  /** Whether a binding takes Space as a modifier: the page's own Space (a scroll) is then the viewer's while it has focus. */
  get spaceIsModifier(): boolean {
    return this.viewer.bindings.bindings.some((b) => Array.isArray(b.modifiers) && b.modifiers.includes('space'));
  }

  /** The Space key, held for a drag that pans on any target. */
  setSpace(held: boolean): void {
    if (held && !this._modifiers.space) this._modifiers.spaceUsed = false;
    this._modifiers.space = held;
  }

  /**
   * Space released: a tap (no drag began while it was held) is the Space key's command (the cursor's toggle); a hold
   * that panned is not. True when a command ran.
   */
  spaceUp(e: KeyState = {}): boolean {
    const tap = this._modifiers.space && !this._modifiers.spaceUsed;
    this.setSpace(false);
    return tap
      ? this.key({ key: ' ', shiftKey: !!e.shiftKey, altKey: !!e.altKey, metaKey: !!e.metaKey, ctrlKey: !!e.ctrlKey })
      : false;
  }

  /**
   * A key: the first command whose shortcut it is and that can run now (Esc cancels a gesture's preview first, then
   * clears the selection), on the section under the pointer (else the first). True when one ran. Keys go to the
   * commands' shortcuts; the keymap of `@molstar/ui` replaces this when the commands join a manager.
   */
  key(e: KeyState & { key: string }): boolean {
    return this._keys.run(e);
  }
}
