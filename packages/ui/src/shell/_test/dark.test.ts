// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';
import { StandInBackground } from '../../_stories/support.js';
import { StageModel } from '../../stage/stage-model.js';

// Dark chrome (shell §3.10, the drop preview; stage §2, the ink): the wash and the stand-in canvas are made of the
// theme's tokens, so each follows the theme.

const css = (file: string) => readFileSync(path.resolve(import.meta.dirname, '..', '..', file), 'utf8');
const rule = (text: string, selector: string) => {
  const at = text.indexOf(`${selector} {`);
  return at < 0 ? '' : text.slice(at, text.indexOf('\n}', at));
};

describe('dark chrome', () => {
  it('the drop preview’s wash is the accent at low alpha (a tint the canvas shows through), not a chrome colour', () => {
    const preview = rule(css('shell/_generated/dock.module.css.ts'), '.msui-shell-dock-preview');
    const wash = /background: color-mix\(in srgb, var\(--msui-accent\) (\d+)%, transparent\)/.exec(preview);
    expect(wash).not.toBeNull();
    expect(Number(wash![1])).toBeLessThanOrEqual(20);
    expect(preview).not.toContain('--msui-accent-muted');
    expect(preview).toContain('border: 2px solid var(--msui-accent)');
  });

  it('the stories’ stand-in canvas is a theme token, not the stage’s white default', () => {
    expect(StandInBackground).toBe('var(--msui-surface-sunken)');
    const stage = new StageModel({ background: StandInBackground });
    expect(stage.background.value).toBe('var(--msui-surface-sunken)');
    // the model cannot read a `var()`: the view resolves its ink through the CSS engine (stage §2)
    expect(stage.ink.value.resolved).toBe(false);
    expect(new StageModel().background.value).toBe('#ffffff');
    stage.dispose();
  });
});
