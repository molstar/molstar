/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../dom/index.js';
import { type StageTool, ToolChip } from '../stage.js';

// The active tool's chip (stage §3.3): one for every tool, its name, what to click, the picks so far, Esc and Done.

function mount(tool: State<StageTool | undefined>) {
  const onDone = vi.fn();
  const container = document.createElement('div');
  document.body.append(container);
  render(() => <ToolChip tool={tool} onDone={onDone} />, container);
  flush();
  const chip = () => container.querySelector<HTMLElement>('[data-tool-chip]');
  return { container, chip, onDone };
}

describe('ToolChip', () => {
  it('shows only while a tool is on: its name, what to click, Esc, Done; a polite live region', () => {
    const tool = new State<StageTool | undefined>(undefined);
    const { chip, onDone } = mount(tool);
    expect(chip()).toBeNull();
    tool.set({ title: 'Measure', hint: 'Click two grains for a distance' });
    flush();
    // its words alone are the live region: never the strip's radios nor Done
    expect(chip()!.hasAttribute('aria-live')).toBe(false);
    const live = [...chip()!.querySelectorAll('[aria-live]')];
    expect(live).toHaveLength(1);
    expect(live[0].getAttribute('role')).toBe('status');
    expect(live[0].getAttribute('aria-live')).toBe('polite');
    expect(live[0].querySelector('button, [role=radio]')).toBeNull();
    expect(live[0].textContent).toContain('Click two grains for a distance');
    expect(chip()!.querySelector('strong')!.textContent).toBe('Measure');
    expect(chip()!.textContent).toContain('Click two grains for a distance');
    expect(chip()!.querySelector('kbd')!.textContent).toBe('Esc');
    const done = [...chip()!.querySelectorAll('button')].find((b) => b.textContent === 'Done')!;
    done.click();
    expect(onDone).toHaveBeenCalledTimes(1);
    tool.set(undefined);
    flush();
    expect(chip()).toBeNull();
  });

  it('tells the picks so far as they change, and another tool in place', () => {
    const status = new State<string | undefined>(undefined);
    const tool = new State<StageTool | undefined>({ title: 'Measure', hint: 'Click two grains', status });
    const { chip } = mount(tool);
    expect(chip()!.textContent).not.toContain('picked');
    status.set('1 of 2 picked');
    flush();
    expect(chip()!.textContent).toContain('· 1 of 2 picked');
    tool.set({ title: 'Clip', hint: 'Drag a handle to move the cut' });
    flush();
    expect(chip()!.querySelector('strong')!.textContent).toBe('Clip');
    expect(chip()!.textContent).not.toContain('picked');
  });

  it('its modes as a strip: the one on pressed, another chosen told', () => {
    const tool = new State<StageTool | undefined>({
      title: 'Measure',
      hint: 'Click three grains for an angle',
      modes: {
        options: [
          { value: 'distance', label: 'Distance' },
          { value: 'angle', label: 'Angle' },
        ],
        value: 'angle',
      },
    });
    const onMode = vi.fn();
    const container = document.createElement('div');
    document.body.append(container);
    render(() => <ToolChip tool={tool} onDone={() => {}} onMode={onMode} />, container);
    flush();
    const strip = container.querySelector('[aria-label="Measure mode"]')!;
    const radios = [...strip.querySelectorAll<HTMLElement>('[role=radio]')];
    expect(radios.map((r) => r.textContent)).toEqual(['Distance', 'Angle']);
    expect(radios[1].getAttribute('aria-checked')).toBe('true');
    radios[0].click();
    expect(onMode).toHaveBeenCalledWith('distance');
  });

  it('stays as its tool’s mode changes: an arrow key keeps the focus on the mode chosen, its words followed', () => {
    const at = (value: string, status?: State<string | undefined>): StageTool => ({
      title: 'Measure',
      hint: `Click for: ${value}`,
      status,
      // new arrays each time, as an app derives them
      modes: { options: ['distance', 'angle', 'dihedral'].map((v) => ({ value: v, label: v })), value },
    });
    const tool = new State<StageTool | undefined>(at('distance', new State<string | undefined>('1 picked')));
    const container = document.createElement('div');
    document.body.append(container);
    render(
      () => (
        <ToolChip tool={tool} onDone={() => {}} onMode={(v) => tool.set(at(v, new State<string | undefined>(v)))} />
      ),
      container,
    );
    flush();
    const chip = container.querySelector<HTMLElement>('[data-tool-chip]')!;
    const live = chip.querySelector('[aria-live]')!;
    const radios = [...chip.querySelectorAll<HTMLElement>('[role=radio]')];
    radios[0].focus();
    for (const i of [1, 2, 0]) {
      document.activeElement!.dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowRight', bubbles: true }));
      flush();
      expect(container.querySelector('[data-tool-chip]')).toBe(chip);
      expect(document.activeElement).toBe(radios[i]);
      expect(radios.map((r) => r.getAttribute('aria-checked'))).toEqual([0, 1, 2].map((j) => String(i === j)));
      expect(radios.map((r) => r.tabIndex)).toEqual([0, 1, 2].map((j) => (i === j ? 0 : -1)));
      expect(chip.querySelector('[aria-live]')).toBe(live);
      const mode = radios[i].textContent;
      expect(live.textContent).toBe(`Measure Click for: ${mode} · ${mode}`);
    }
    // another tool: its own modes, or none
    tool.set({ title: 'Clip', hint: 'Drag', modes: { options: [{ value: 'box', label: 'Box' }], value: 'box' } });
    flush();
    expect(chip.querySelector('[aria-label="Clip mode"]')!.textContent).toBe('Box');
    expect([...chip.querySelectorAll('button')].at(-1)!.getAttribute('data-tip')).toBe('End clip (Escape)');
    expect(live.textContent).toBe('Clip Drag');
    tool.set({ title: 'Move', hint: 'Drag it' });
    flush();
    expect(chip.querySelector('[role=radiogroup]')).toBeNull();
    expect(live.textContent).toBe('Move Drag it');
  });

  it('is one row of buttons on one surface: the modes bare, Done their size, the same over the canvas and on a line', async () => {
    const { readFileSync } = await import('node:fs');
    const path = await import('node:path');
    const modes = { options: [{ value: 'a', label: 'A' }], value: 'a' };
    const { chip } = mount(new State<StageTool | undefined>({ title: 'Measure', hint: 'Click', modes } as StageTool));
    expect(chip()!.querySelector('[data-strip]')!.hasAttribute('data-bare')).toBe(true);
    const css = readFileSync(path.resolve(import.meta.dirname, '../_generated/stage.module.css.ts'), 'utf8');
    const rule = (selector: string) => css.slice(css.indexOf(selector), css.indexOf('}', css.indexOf(selector)));
    expect(rule('.msui-stage-hint {')).toMatch(/padding: var\(--msui-surface-pad\);/);
    expect(rule('&& > button {')).toMatch(/--msui-button-height: var\(--msui-stage-chip-button\)/);
    expect(rule('.msui-stage-hint {')).toMatch(/--msui-segmented-bare-height: var\(--msui-stage-chip-button\)/);
    // what a line changes is its place alone
    const line = css.slice(
      css.indexOf('.msui-stage-hint[data-placement="line"]'),
      css.indexOf('.msui-stage-hintModes'),
    );
    expect(line).not.toMatch(/radio|button|padding|background/);
  });

  it('keeps its modes’ strip on one line: the strip does not shrink with the chip (never a select)', async () => {
    const { readFileSync } = await import('node:fs');
    const path = await import('node:path');
    const tool = new State<StageTool | undefined>({
      title: 'Measure',
      hint: 'Click',
      modes: {
        options: [
          { value: 'a', label: 'A' },
          { value: 'b', label: 'B' },
        ],
        value: 'a',
      },
    } as StageTool);
    const { chip } = mount(tool);
    const strip = chip()!.querySelector<HTMLElement>('[data-strip]')!;
    expect(strip.classList.contains('msui-stage-hintModes')).toBe(true);
    const css = readFileSync(path.resolve(import.meta.dirname, '../_generated/stage.module.css.ts'), 'utf8');
    const at = css.indexOf('.msui-stage-hintModes {');
    expect(at).toBeGreaterThanOrEqual(0);
    expect(css.slice(at, css.indexOf('}', at))).toContain('flex: none');
  });

  it('draws its modes as a strip with no narrow fallback: a narrow well never loads or builds a select', async () => {
    const { selectLoader } = await import('../../components/segmented/select-load.js');
    selectLoader.reset();
    const callbacks: ResizeObserverCallback[] = [];
    vi.stubGlobal(
      'ResizeObserver',
      class {
        constructor(fn: ResizeObserverCallback) {
          callbacks.push(fn);
        }
        observe() {}
        unobserve() {}
        disconnect() {}
      },
    );
    const tool = new State<StageTool | undefined>({
      title: 'Measure',
      hint: 'Click',
      modes: {
        options: [
          { value: 'a', label: 'A' },
          { value: 'b', label: 'B' },
        ],
        value: 'a',
      },
    } as StageTool);
    const { chip } = mount(tool);
    const strip = chip()!.querySelector<HTMLElement>('[data-strip]')!;
    const well = strip.querySelector<HTMLElement>('[role=radiogroup]')!;
    for (const c of well.querySelectorAll<HTMLElement>('[role=radio] > span'))
      c.getBoundingClientRect = () => ({ width: 80 }) as DOMRect;
    Object.defineProperty(well, 'clientWidth', { configurable: true, value: 50 });
    for (const fn of callbacks) fn([], {} as ResizeObserver);
    await new Promise((r) => setTimeout(r, 50));
    expect(strip.hasAttribute('data-narrow')).toBe(false);
    expect(strip.querySelector('[aria-haspopup]')).toBeNull();
    expect(selectLoader.loads).toBe(0);
  });
});
