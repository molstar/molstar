/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stories' shell binds the shell's commands to their keys as a host does (docking L2, Undo): ⌥⌘Z undoes the
// person's last layout step, with the event macOS sends (⌥Z types "Ω": the key code says which key it was).

import { afterEach, describe, expect, it } from 'vitest';
import { KeyPlatform } from '../../commands/keys.js';
import { flush, render } from '../../dom/index.js';
import { findView } from '../layout.js';
import type { ShellModel } from '../shell-model.js';
import { DemoShell } from '../_stories/demo.js';
import { key, microtasks } from './fixture.js';

let cleanup: (() => void) | undefined;
const mac = KeyPlatform.mac;
afterEach(() => {
  cleanup?.();
  cleanup = undefined;
  KeyPlatform.mac = mac;
});

function mount() {
  let shell!: ShellModel;
  const container = document.createElement('div');
  container.className = 'msui-root';
  document.body.append(container);
  const dispose = render(
    () => (
      <DemoShell
        options={{
          setup: (s) => {
            shell = s;
            s.show('home');
            s.float('inspect', undefined, { by: 'person' });
            s.move('layers', { kind: 'edge', home: 'left' }, { by: 'person' });
          },
        }}
      />
    ),
    container,
  );
  flush();
  cleanup = () => {
    dispose();
    container.remove();
  };
  return { shell, root: container.firstElementChild as HTMLElement };
}

describe('the stories’ undo key', () => {
  it('⌥⌘Z (macOS: key Ω, code KeyZ) takes the person’s last move back', async () => {
    KeyPlatform.mac = true;
    const m = mount();
    const before = m.shell.layout.value;
    expect(m.shell.canUndoLayout.value).toBe(true);
    const e = key(m.root, 'Ω', { code: 'KeyZ', metaKey: true, altKey: true });
    await microtasks();
    expect(e.defaultPrevented).toBe(true);
    // the layers move was the last step: taken back, Inspect's float stays one step to undo
    expect(m.shell.layout.value).not.toBe(before);
    expect(findView(m.shell.layout.value, 'inspect')?.window).toBeTruthy();
    expect(m.shell.canUndoLayout.value).toBe(true);
  });

  it('Ctrl+Alt+Z elsewhere, a step a press until none is left', async () => {
    KeyPlatform.mac = false;
    const m = mount();
    let presses = 0;
    while (m.shell.canUndoLayout.value && presses < 10) {
      key(m.root, 'z', { code: 'KeyZ', ctrlKey: true, altKey: true });
      presses++;
      await microtasks();
    }
    expect(presses).toBe(2);
  });
});
