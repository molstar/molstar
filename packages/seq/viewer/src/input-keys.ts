/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type KeyChord, matchesChord, parseChord } from '@molstar/seq-viewer/bindings';
import { changeKindOf } from './commands.js';
import type { KeysPanelBehavior } from '@molstar/seq-viewer/behaviors';
import type { SeqViewer } from './viewer.js';
import type { KeyState } from './input-types.js';
import type { ModifierKeys } from './input-modifiers.js';
import type { FrameProbe } from './input-probe.js';
import type { PointerHover } from './input-hover.js';
import type { PressDrag } from './input-press.js';

/**
 * A key to a command's shortcut or its configured keys (`view.keys`), after Esc's own: a card hidden, a drag cancelled,
 * the keys panel closed.
 */
export class KeyInput {
  /** The configured keys of commands (`view.keys`), parsed once: a command listed there answers these alone. */
  private readonly _keys: ReadonlyMap<string, readonly KeyChord[]>;

  constructor(
    private readonly viewer: SeqViewer,
    private readonly probe: FrameProbe,
    private readonly hover: PointerHover,
    private readonly press: PressDrag,
    private readonly modifiers: ModifierKeys,
  ) {
    const keys = new Map<string, KeyChord[]>();
    for (const [id, chords] of Object.entries(viewer.config.view.keys))
      keys.set(
        id,
        chords.map(parseChord).filter((c): c is KeyChord => c !== undefined),
      );
    this._keys = keys;
  }

  /** The keys panel, by name and only when listed (no issue when not: it is no gesture's). */
  private get keysPanel(): KeysPanelBehavior | undefined {
    return this.viewer.behaviors.get('keysPanel');
  }

  /**
   * A key: the first command whose shortcut it is and that can run now (Esc cancels a gesture's preview first, then
   * clears the selection), on the section under the pointer (else the first). True when one ran. Keys go to the
   * commands' shortcuts; the keymap of `@molstar/ui` replaces this when the commands join a manager.
   */
  run(e: KeyState & { key: string }): boolean {
    if (this.viewer.retired) return false;
    // Esc hides the card (whatever else it does)
    if (e.key === 'Escape') this.hover.interrupt();
    if (e.key === 'Escape' && this.press.cancel()) return true;
    // a running drag's Esc is its cancel (above); then an open keys panel's: it closes, and does nothing else
    if (e.key === 'Escape' && this.keysPanel?.close()) return true;
    const section =
      (this.hover.resting ? this.probe.sectionAt(this.hover.y) : undefined) ??
      this.viewer.view.resolved.value?.sections[0]?.address;
    // the layer under the pointer: the lanes band a page key scrolls
    const ctx = {
      section,
      layer: this.hover.resting ? this.probe.hitAt(this.hover.x, this.hover.y)?.layer : undefined,
    };
    let matched = false;
    // a gesture in progress first (a preview's command), then the rest in the spec's order
    for (const previews of [true, false])
      for (const c of this.viewer.commands) {
        if ((changeKindOf(c.id) === 'preview') !== previews) continue;
        // a command's configured keys (`view.keys`), else its shortcut
        const keys = this._keys.get(c.id);
        if (
          keys
            ? !keys.some((k) => matchesChord(k, e, this.modifiers.mac))
            : !c.shortcut || !shortcutIs(c.shortcut, e, this.modifiers.mac)
        )
          continue;
        const can = c.when?.(ctx as never);
        // the history's keys are the page's Back and Forward when the view has no step to go
        if (can !== undefined && can !== true) {
          if (!YieldWhenIdle.has(c.id)) matched = true;
          continue;
        }
        matched = true;
        this.viewer.runCommand(c.id, ctx);
        // a key that moved the keyboard cursor: the card shows at its cell, after the frame that revealed it
        if (c.id.startsWith('cursor.')) this.hover.card?.cursorMoved();
        return true;
      }
    // a shortcut with modifiers is the viewer's even when nothing can run now, but the history's (Alt+Left is the
    // browser's Back when the view has no step back); a plain key nothing takes (Esc with nothing to cancel) stays the
    // host's
    return matched && !!(e.altKey || e.shiftKey || e.metaKey || e.ctrlKey);
  }
}

/**
 * Commands whose keys and buttons are the page's when they cannot run: the view's history (the browser's Back), the
 * cursor's first and last row with no cursor on rows (Cmd+↑ ↓ scroll the page to its ends), a search's steps with no
 * hits (Mod+g is the browser's find next).
 */
const YieldWhenIdle: ReadonlySet<string> = new Set([
  'view.back',
  'view.forward',
  'cursor.first-row',
  'cursor.last-row',
  'search.next',
  'search.previous',
]);

/** Whether a key event is a command's shortcut exactly (its key and every modifier). */
function shortcutIs(k: KeyChord, e: KeyState & { readonly key: string }, mac: boolean): boolean {
  return (
    k.key === e.key &&
    !!k.alt === !!e.altKey &&
    !!k.shift === !!e.shiftKey &&
    !!k.mod === (mac ? !!e.metaKey : !!e.ctrlKey)
  );
}
