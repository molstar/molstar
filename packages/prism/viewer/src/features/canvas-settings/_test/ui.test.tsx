/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/prism-ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * Developed in collaboration with Anyfold <https://anyfold.ai/>
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Canvas3DParams, type Canvas3DProps, type PartialCanvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import { ShellModel } from '@molstar/prism-ui/shell/shell';
import { afterEach, describe, expect, it } from 'vitest';
import { expectOk, until } from '../../../_test/harness.js';
import { DefaultPrismViewerSpec } from '../../../default-spec.js';
import { createPrismViewerHeadless } from '../../../headless.js';
import type { PrismViewer } from '../../../viewer.js';
import type { ScreenEffect } from '@molstar/graphics/canvas3d/effects/effect';
import { canvasSettingsUI } from '../ui.js';
import { Scope } from '@molstar/prism-ui/dom/scope';

/** An effect not built in, as an extension's */
const Glow: ScreenEffect = {
  id: 'glow',
  param: PD.MappedStatic(
    'off',
    { on: PD.Group({ strength: PD.Numeric(1, { min: 0, max: 5, step: 0.1 }) }), off: PD.Group({}) },
    { label: 'Glow effect' },
  ),
  stage: 'look',
  order: 0,
  reads: [],
  programs: [],
  isEnabled: (p) => p.name === 'on',
  create: () => ({ plan() {}, setSize() {}, getByteCount: () => 0, dispose() {} }),
};

// The Canvas card's sections over a stand-in canvas: an edit is debounced into one step, and the form keeps what the
// person is editing while the canvas reports older values (a drag is not pulled back).

let open: PrismViewer | undefined;
afterEach(async () => {
  document.body.innerHTML = '';
  await open?.dispose();
  open = undefined;
});

async function withCanvas() {
  const v = await createPrismViewerHeadless({ spec: DefaultPrismViewerSpec(), modules: ['canvas', 'files'] });
  open = v;
  const props = structuredClone(PD.getDefaultValues(Canvas3DParams)) as Canvas3DProps;
  Object.defineProperty(v.plugin, 'canvas3d', {
    value: {
      get props() {
        return structuredClone(props);
      },
      setProps: () => {},
      dispose() {},
    },
    configurable: true,
  });
  v.plugin.setCanvas3DProps = (change: PartialCanvas3DProps) => {
    if (change.transparentBackground !== undefined) props.transparentBackground = change.transparentBackground;
    v.plugin.events.canvas3d.settingsUpdated.next(void 0);
  };
  // The canvas source reads once the canvas is there.
  (v.plugin.behaviors.canvas3d.initialized as unknown as { next(v: boolean): void }).next(true);
  return { v, props };
}

describe('the Canvas card', () => {
  it('sends an edit after its debounce as one step, and keeps the form while the edit is on its way', async () => {
    const { v, props } = await withCanvas();
    // what the card sends: the fields edited only (the others may be older than the canvas's)
    const api = v.api.as({ kind: 'person' });
    const sent: unknown[] = [];
    const run = api.run.bind(api);
    api.run = ((id: string, args: unknown, ...rest: unknown[]) => {
      sent.push(args);
      return (run as (...a: unknown[]) => unknown)(id, args, ...rest);
    }) as typeof api.run;
    const ui = canvasSettingsUI({ api, sources: v.sources, managers: v.managers });
    const host = document.createElement('div');
    document.body.append(host);
    ui.sections![0].render.mount(host, { shell: new ShellModel() } as never, undefined as never);
    const toggle = () => host.querySelector('[role=switch]') as HTMLButtonElement;
    expect(toggle().getAttribute('aria-checked')).toBe('false');

    toggle().click();
    expect(toggle().getAttribute('aria-checked')).toBe('true');
    // The canvas reports an older value while the edit waits: the form keeps the person's.
    v.plugin.events.canvas3d.settingsUpdated.next(void 0);
    expect(props.transparentBackground).toBe(false);
    expect(toggle().getAttribute('aria-checked')).toBe('true');

    await until(() => props.transparentBackground === true);
    await until(() => v.managers.history.running.value === 0);
    expect(v.managers.history.steps.value).toHaveLength(1);
    expect(v.managers.history.steps.value[0].label).toMatch(/Transparent background on/);
    expect(sent).toEqual([{ section: 'background', values: { transparent: true } }]);

    // Landed: the form follows the canvas again (Undo, a command).
    props.transparentBackground = false;
    v.plugin.events.canvas3d.settingsUpdated.next(void 0);
    await until(() => toggle().getAttribute('aria-checked') === 'false');
    expectOk(await v.api.canvas.lighting!({ illumination: { name: 'on' } }));
  });

  it('keeps its form across a fold: paused and resumed, not made again', async () => {
    const { v } = await withCanvas();
    const ui = canvasSettingsUI({ api: v.api.as({ kind: 'person' }), sources: v.sources, managers: v.managers });
    const host = document.createElement('div');
    document.body.append(host);
    const scope = new Scope();
    ui.sections![0].render.mount(host, { shell: new ShellModel() } as never, scope);
    const toggle = host.querySelector('[role=switch]');
    expect(toggle).not.toBeNull();
    scope.setActive(false);
    scope.setActive(true);
    expect(host.querySelector('[role=switch]')).toBe(toggle);
    scope.dispose();
  });

  it('hides the effects the canvas does not draw, made again when they change', async () => {
    const { v } = await withCanvas();
    const ui = canvasSettingsUI({ api: v.api.as({ kind: 'person' }), sources: v.sources, managers: v.managers });
    const host = document.createElement('div');
    document.body.append(host);
    const lighting = ui.sections!.find((s) => s.id === 'canvas-settings.section.lighting')!;
    lighting.render.mount(host, { shell: new ShellModel() } as never, undefined as never);
    expect(host.textContent).toContain('Shadow');
    const effects = v.plugin.canvas3dEffects;
    const shadow = effects.get('shadow')!;
    effects.remove('shadow');
    try {
      await until(() => !host.textContent!.includes('Shadow'));
      expect(host.textContent).toContain('Outline');
    } finally {
      effects.add(shadow);
    }
    await until(() => host.textContent!.includes('Shadow'));
  });

  it('shows an Effects section where the canvas draws effects not built in, following their values', async () => {
    const { v, props } = await withCanvas();
    const ui = canvasSettingsUI({ api: v.api.as({ kind: 'person' }), sources: v.sources, managers: v.managers });
    const section = ui.sections!.find((s) => s.id === 'canvas-settings.section.effects')!;
    // the section's condition reads the canvas's sources, not the view's context
    const shown = () => section.when!({} as never);
    expect(shown()).toBe(false);
    const effects = v.plugin.canvas3dEffects;
    effects.add(Glow);
    try {
      await until(() => shown());
      expect(v.sources.canvas.value!.outsideEffects.glow).toBe(Glow.param);
      const host = document.createElement('div');
      document.body.append(host);
      section.render.mount(host, { shell: new ShellModel() } as never, undefined as never);
      expect(host.textContent).toContain('Glow effect');
      // set elsewhere (a command, Undo): the canvas's state follows, its value compared with the listed effects'
      (props.postprocessing as Record<string, unknown>).glow = { name: 'on', params: { strength: 3 } };
      v.plugin.events.canvas3d.settingsUpdated.next(void 0);
      await until(
        () => (v.sources.canvas.value!.props.postprocessing as Record<string, any>).glow?.params.strength === 3,
      );
    } finally {
      effects.remove(Glow);
    }
    await until(() => !shown());
  });

  it("shows an underlay in the Background section, and where it fails its code's errors by line", async () => {
    const { v, props } = await withCanvas();
    // the stand-in canvas with a graphics context to ask the effects' statuses on
    const canvas = v.plugin.canvas3d as unknown as { props: Canvas3DProps };
    Object.defineProperty(v.plugin, 'canvas3d', {
      value: {
        get props() {
          return canvas.props;
        },
        setProps: () => {},
        dispose() {},
        graphics: { capabilities: { backend: 'webgl' }, isProgramSupported: () => true },
      },
      configurable: true,
    });
    const Sky: ScreenEffect = {
      ...Glow,
      id: 'sky',
      param: PD.MappedStatic(
        'off',
        { on: PD.Group({ code: PD.Text('', { multiline: true }) }), off: PD.Group({}) },
        { label: 'Shader sky' },
      ),
      stage: 'optics',
      underlay: true,
      status: (_graphics, p) =>
        p.name === 'on'
          ? {
              state: 'error',
              message: 'The WGSL code does not compile.',
              errors: [{ message: "unresolved value 'missing'", line: 2, column: 5 }],
            }
          : undefined,
    };
    const effects = v.plugin.canvas3dEffects;
    effects.add(Sky);
    try {
      await until(() => !!v.sources.canvas.value?.underlays.sky);
      const ui = canvasSettingsUI({ api: v.api.as({ kind: 'person' }), sources: v.sources, managers: v.managers });
      const section = ui.sections!.find((s) => s.id === 'canvas-settings.section.background')!;
      const host = document.createElement('div');
      document.body.append(host);
      section.render.mount(host, { shell: new ShellModel() } as never, undefined as never);
      expect(host.textContent).toContain('Shader sky');
      expect(host.querySelector('[role="status"]')).toBeNull();
      // turned on: its status after the next frame (here the settings' change)
      (props.postprocessing as Record<string, unknown>).sky = { name: 'on', params: { code: 'x' } };
      v.plugin.events.canvas3d.settingsUpdated.next(void 0);
      await until(() => host.querySelector('[role="status"]') !== null);
      const status = host.querySelector('[role="status"]')!;
      expect(status.textContent).toContain('Shader sky: The WGSL code does not compile.');
      expect(status.textContent).toContain("Line 2:5: unresolved value 'missing'");
      // off: nothing said
      (props.postprocessing as Record<string, unknown>).sky = { name: 'off', params: {} };
      v.plugin.events.canvas3d.settingsUpdated.next(void 0);
      await until(() => host.querySelector('[role="status"]') === null);
    } finally {
      effects.remove(Sky);
    }
  });

  it("hides the passes the context does not compose, shows what the device can't draw disabled", async () => {
    const { v } = await withCanvas();
    const ui = canvasSettingsUI({ api: v.api.as({ kind: 'person' }), sources: v.sources, managers: v.managers });
    const host = document.createElement('div');
    document.body.append(host);
    const advanced = ui.sections!.find((s) => s.id === 'canvas-settings.section.advanced')!;
    advanced.render.mount(host, { shell: new ShellModel() } as never, undefined as never);
    const label = 'Illumination';
    expect(host.textContent).toContain(label);
    expect(host.querySelectorAll('[inert]').length).toBe(0);
    // the device without what tracing needs: the field disabled, its reason shown
    Object.assign(v.plugin.canvas3d!, {
      graphics: { capabilities: { backend: 'webgl' }, isProgramSupported: () => true },
    });
    v.plugin.events.canvas3d.settingsUpdated.next(void 0);
    await until(() => host.querySelectorAll('[inert]').length === 1);
    expect(host.querySelector('[inert]')!.textContent).toContain(label);
    expect(host.textContent).toContain('Not supported by this device');
    // the context without the pass: not shown
    const passes = v.plugin.canvas3dPasses;
    const illumination = passes.get('illumination')!;
    passes.remove({ illumination });
    try {
      await until(() => !host.textContent!.includes(label));
    } finally {
      passes.add({ illumination });
    }
    await until(() => host.textContent!.includes(label));
  });
});
