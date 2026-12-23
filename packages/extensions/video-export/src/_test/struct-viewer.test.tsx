// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import type { StructFile, StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { manualClock, testStructPlugin } from '@molstar/struct-plugin/testing';
import { fakeImagePass, standInCanvasHost, withImagePass } from '@molstar/struct-plugin/testing-canvas';
import { createStructViewer, DefaultStructViewerSpec, type StructViewer } from '@molstar/struct-viewer';
import { flush } from '@molstar/ui/dom';
import { until } from '@molstar/test-harness/wait';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import type { VideoRendererBackend } from '../backend.js';
import { AnimationModel, outputLine, VideoPresets } from '../struct/animation-model.js';
import { AnimationOutputId, type VideoPlan, videoExport } from '../struct-plugin.js';
import { VideoExportViews } from '../struct-viewer.js';

// Export › Animation (the package's `_spec`, Viewer part; viewer › Export, Outputs) in jsdom, composed as the app
// composes it (the default plugin and viewer specs with the extension's two parts), the stand-in view and a recording
// encoder: the switch, the shared frame, the form, the footer's states, the task in the busy overlay's model.

const example = (name: string) => readFileSync(resolve(import.meta.dirname, '../../../../../data/examples', name));

let gate: ((frame: number) => void) | undefined;
const frames: number[] = [];
const backend: VideoRendererBackend = {
  name: 'Recording',
  dimensionAlignment: 1,
  getParams: async () => ({}),
  validate: async () => undefined,
  async create() {
    return {
      addFrame() {
        frames.push(frames.length);
        gate?.(frames.length);
      },
      finalize: () => ({ data: new Uint8Array(4_200_000), mimeType: 'video/mp4', extension: 'mp4' }),
      dispose: () => {},
    };
  },
};

let plugin: StructPlugin;
let viewer: StructViewer;
let el: HTMLElement;
const saved: StructFile[] = [];
const ports = { save: (f: StructFile) => void saved.push(f) };

const settle = async () => {
  for (let i = 0; i < 20; i++) {
    await new Promise((r) => setTimeout(r, 0));
    flush();
  }
};

beforeAll(async () => {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    extensions: [videoExport({ backend })],
    clock: manualClock(),
  });
  el = document.createElement('div');
  document.body.append(el);
  viewer = await createStructViewer(plugin, el, {
    ...DefaultStructViewerSpec(),
    extensions: [...(DefaultStructViewerSpec().extensions ?? []), VideoExportViews],
  });
  const r = await plugin.api.data.loadData(
    { data: new Uint8Array(example('1cbs_updated.cif')), format: 'mmcif' } as never,
    { origin: 'host' },
  );
  if (!r.ok) throw new Error(r.message);
  await plugin.settle();
  // the stand-in view after the load (before it, the stand-in's scene derives nothing: a test quirk)
  await plugin.attachCanvas(withImagePass(standInCanvasHost([64, 48]), fakeImagePass()).host);
  await import('../struct/viewer.js');
});
afterAll(async () => {
  await viewer.dispose();
  await plugin.dispose();
  el.remove();
});

const image = () => el.querySelector<HTMLElement>('[data-section="image"]')!;

// One story in order: the stub first, then the side shown loads the extension the later tests use (kept in order under
// `--sequence.shuffle`)
describe('Export › Animation (Struct* viewer part)', { shuffle: false }, () => {
  it('the stub adds the output only: the extension stays a stub until the Animation side is shown', () => {
    expect(plugin.extensions.list.value.find((e) => e.id === 'video-export')?.state).toBe('stub');
    expect(viewer.shell.sections('export-output').value.map((s) => [s.id, s.title])).toEqual([
      [AnimationOutputId, 'Animation'],
    ]);
  });

  it('"Export a video…": view.export picks Animation under the shared frame; the form and the footer’s line', async () => {
    expect((await plugin.commands.run('view.export' as never, { output: AnimationOutputId } as never)).ok).toBe(true);
    // the side shown loads the extension (its chunk, then the plugin part)
    expect(await plugin.extensions.load('video-export')).toEqual({ ok: true });
    await settle();
    expect(image().textContent).toContain('Image & animation');
    const switchOf = image().querySelector('[aria-label="Output"]')!;
    expect([...switchOf.querySelectorAll('[role="radio"], button')].map((b) => b.textContent?.trim())).toEqual([
      'Image',
      'Animation',
    ]);
    // the shared frame: the preview and its rows; the Animation side's own rows; no image Format nor Download
    expect(image().querySelector('[data-export-preview]')).not.toBeNull();
    const text = image().textContent ?? '';
    for (const row of ['Resolution', 'Axes', 'Scale', 'Legend', 'Animation', 'Turns', 'Length (s)', 'Frame rate'])
      expect(text).toContain(row);
    for (const row of ['Quality', 'Encoding', 'Name', 'Render']) expect(text).toContain(row);
    expect(text).not.toContain('Download');
    expect(plugin.extensions.list.value.find((e) => e.id === 'video-export')?.state).toBe('loaded');
    expect(text).toContain('64 × 48 · 120 frames · 4.0 s');
  });

  it("the animation select: those that cannot play are listed greyed with their reason, not in the label, and can't be picked", async () => {
    const field = [...image().querySelectorAll<HTMLButtonElement>('button[aria-haspopup=listbox]')].find(
      (b) =>
        document.getElementById(b.getAttribute('aria-labelledby')?.split(' ')[0] ?? '')?.textContent === 'Animation',
    )!;
    expect(field.textContent).toBe('Spin');
    field.click();
    await settle();
    const options = [...document.querySelectorAll<HTMLButtonElement>('[role=listbox] [role=option]')];
    const story = options.find((o) => o.textContent?.startsWith('Story'))!;
    const label = (o: Element) => document.getElementById(o.getAttribute('aria-labelledby') ?? '')?.textContent;
    const reason = (o: Element) => document.getElementById(o.getAttribute('aria-describedby') ?? '')?.textContent;
    expect(story.getAttribute('aria-disabled')).toBe('true');
    expect([label(story), reason(story)]).toEqual(['Story', 'No story: add a step in Snapshots']);
    const traj = options.find((o) => o.textContent?.startsWith('Trajectory'))!;
    expect([label(traj), reason(traj)]).toEqual(['Trajectory', 'No structure has more than one frame']);
    // no label carries a reason in parentheses; Spin and Rock can be picked
    expect(options.some((o) => /\(/.test(label(o) ?? o.textContent ?? ''))).toBe(false);
    expect(options.filter((o) => !o.hasAttribute('aria-disabled')).map((o) => o.textContent)).toContain('Rock');
    story.click();
    await settle();
    expect(field.textContent).toBe('Spin');
    document.activeElement?.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    await settle();
    expect(document.querySelector('[role=listbox]')).toBeNull();
  });

  it('the footer: checking, greyed with its reason, Render; the task holds the app ("Rendering frame 2 of 12", Cancel)', async () => {
    const m = new AnimationModel(plugin, ports);
    try {
      expect(m.footer.value.kind).toBe('checking');
      expect(m.reason.value).toBe('Checking the encoder…');
      await settle();
      expect(m.footer.value.kind).toBe('ready');
      // greyed with the dry run's refusal (past maxFrames: 10 min at 30 fps)
      m.form.set('length', 601);
      await settle();
      expect(m.footer.value.kind).toBe('refused');
      expect(m.reason.value).toMatch(/past the bound of 18000/);
      m.form.set('length', 0.4);
      await settle();
      expect(m.info.value).toBe('64 × 48 · 12 frames · 0.4 s');
      // Render: the task holds the app with its frames; Cancel (the overlay's) aborts it: nothing saved
      const seen: string[] = [];
      gate = (n) => {
        const task = plugin.models.tasks.list.value.find((t) => t.holds);
        const p = task?.progress;
        if (p && p !== 'indeterminate' && p.label) seen.push(p.label);
        if (n === 2 && task) plugin.models.tasks.cancel(task.id);
      };
      // the status line says a person's run: the view has nothing to add
      expect(await m.render()).toBe('');
      expect(seen).toEqual(['Rendering frame 1 of 12', 'Rendering frame 2 of 12']);
      expect(m.info.value).toBe('Cancelled · nothing saved');
      expect(saved).toHaveLength(0);
      // again, to the end: saved with Save again and ✕ (EC-400)
      gate = undefined;
      expect(await m.render()).toBe('Saved 1cbs_spin.mp4 · 4.2 MB');
      expect(saved.map((f) => f.name)).toEqual(['1cbs_spin.mp4']);
      expect(m.info.value).toBe('Saved 1cbs_spin.mp4 · 4.2 MB');
      expect(await m.saveAgain()).toBe('Saved 1cbs_spin.mp4');
      expect(saved).toHaveLength(2);
      m.clear();
      await settle();
      expect(m.footer.value.kind).toBe('ready');
    } finally {
      gate = undefined;
      m.dispose();
    }
  });

  it('a run that fails or is cancelled is said once, by the status line (ui’s commands §4.10)', async () => {
    const m = new AnimationModel(plugin, ports);
    const lines: string[] = [];
    const sub = viewer.status.current.subscribe((x) => x && lines.push(x.text));
    const create = backend.create;
    try {
      m.form.set('length', 0.2);
      await settle();
      for (const way of ['cancelled', 'failed'] as const) {
        if (way === 'failed') {
          backend.create = async () => {
            throw new Error('no encoder');
          };
        } else {
          gate = () => {
            const task = plugin.models.tasks.list.value.find((t) => t.holds);
            if (task) plugin.models.tasks.cancel(task.id);
          };
        }
        lines.length = 0;
        const text = await m.render();
        await settle();
        gate = undefined;
        expect([text, new Set(lines).size], `${way}: ${lines.join(' | ')}`).toEqual(['', 1]);
      }
    } finally {
      sub.unsubscribe();
      backend.create = create;
      gate = undefined;
      m.dispose();
    }
  });

  it('the region encoded written for the preview: the last plan’s, then the run’s; cleared when refused, cancelled, failed or the model goes', async () => {
    const exp = plugin.models.export;
    const before = exp.request.value.crop;
    exp.edit({ crop: { x: 0.125, y: 0.125, width: 0.75, height: 0.75 } });
    const m = new AnimationModel(plugin, ports);
    const region = () => exp.region.value;
    try {
      m.form.set('length', 0.2);
      await settle();
      expect(m.footer.value.kind).toBe('ready');
      expect(region()).toEqual({ x: 0.125, y: 0.125, width: 0.75, height: 0.75 });
      // cancelled: none
      gate = () => {
        const task = plugin.models.tasks.list.value.find((t) => t.holds);
        if (task) plugin.models.tasks.cancel(task.id);
      };
      // the status line says a person's run: the view has nothing to add
      expect(await m.render()).toBe('');
      expect(region()).toBeUndefined();
      // a run to the end: the run's region
      gate = undefined;
      await m.render();
      expect(m.footer.value.kind).toBe('saved');
      expect(region()).toEqual({ x: 0.125, y: 0.125, width: 0.75, height: 0.75 });
      // refused: none; checked again: the plan's
      m.clear();
      m.form.set('length', 601);
      await settle();
      expect(m.footer.value.kind).toBe('refused');
      expect(region()).toBeUndefined();
      m.form.set('length', 0.2);
      await settle();
      expect(region()).toBeDefined();
      // failed: none
      const create = backend.create;
      backend.create = async () => {
        throw new Error('no encoder');
      };
      try {
        await m.render();
      } finally {
        backend.create = create;
      }
      expect(m.footer.value.kind).toBe('failed');
      expect(region()).toBeUndefined();
      m.clear();
      await settle();
      expect(region()).toBeDefined();
    } finally {
      gate = undefined;
      m.dispose();
      exp.edit({ crop: before });
    }
    // the model gone (the panel closed): none
    expect(region()).toBeUndefined();
  });

  it('the region is the current request’s: a crop changed after a run, and a view opened on a kept file, never the earlier run’s', async () => {
    const exp = plugin.models.export;
    const before = exp.request.value.crop;
    const a = { x: 0.125, y: 0.125, width: 0.75, height: 0.75 };
    const b = { x: 0, y: 0, width: 0.75, height: 0.75 };
    exp.edit({ crop: a });
    let m = new AnimationModel(plugin, ports);
    try {
      m.form.set('length', 0.2);
      await settle();
      await m.render();
      expect(m.footer.value.kind).toBe('saved');
      expect(exp.region.value).toEqual(a);
      // the crop moved while the file is kept: the earlier region gone at once, then the new plan's
      exp.edit({ crop: b });
      expect(exp.region.value).toBeUndefined();
      await settle();
      expect(m.footer.value.kind).toBe('saved');
      expect(exp.region.value).toEqual(b);
      // a view opened again on the kept file (`video.last`, made with `a`): the request's region, `b`
      m.dispose();
      expect(exp.region.value).toBeUndefined();
      m = new AnimationModel(plugin, ports);
      expect(m.footer.value.kind).toBe('saved');
      expect(exp.region.value).toBeUndefined();
      await settle();
      expect(exp.region.value).toEqual(b);
    } finally {
      m.clear();
      m.dispose();
      exp.edit({ crop: before });
    }
  });

  it('each task’s form; v5’s presets set the frame rate and the quality; the line’s rounding and narration (EC-394, EC-401)', async () => {
    const m = new AnimationModel(plugin, ports);
    try {
      m.form.set('animation', 'rock');
      expect(m.args()).toMatchObject({ animation: 'rock', params: { angle: 10, swings: 1, axis: 'up' }, length: 4 });
      m.form.set('animation', 'spin');
      expect(m.args()).toMatchObject({
        animation: 'spin',
        params: { turns: 1, axis: 'up', direction: 'ccw' },
        length: 4,
      });
      m.form.set('animation', 'trajectory');
      expect(m.args()).toMatchObject({ params: { pacing: 'frame', mode: 'once', direction: 'forward' } });
      expect(m.args().length).toBeUndefined();
      m.form.set('animation', 'story');
      expect(m.args()).toMatchObject({ params: { steps: 'all' } });
      m.form.set('encoding', { ...m.form.values.value.encoding, preset: 'smooth' });
      expect(m.args()).toMatchObject({ fps: VideoPresets.smooth.fps, quality: 'high' });
      m.form.set('encoding', { ...m.form.values.value.encoding, preset: 'preview' });
      expect(m.args()).toMatchObject({ fps: 15, quality: 'medium' });
      const plan = { width: 1288, height: 720, frames: 120, seconds: 4, rounded: { width: 1290, height: 720 } };
      expect(outputLine({ ...plan, codec: 'avc' } as VideoPlan)).toBe(
        '1288 × 720 · 120 frames · 4.0 s · 1290 → 1288 px for H.264',
      );
      expect(outputLine({ ...plan, rounded: undefined, codec: 'vp9', silent: true } as VideoPlan)).toBe(
        '1288 × 720 · 120 frames · 4.0 s · Narration is not recorded',
      );
      // a story's Auto-crop, sampled when the run starts: the whole frame's size at most
      expect(outputLine({ ...plan, rounded: undefined, codec: 'vp9', crop: 'auto', upTo: true } as VideoPlan)).toBe(
        'up to 1288 × 720 · 120 frames · 4.0 s',
      );
    } finally {
      m.dispose();
    }
  });

  it('Render in the view: the file saved on the footer’s row: its info line, its x, Save again (no block)', async () => {
    const urls = { create: vi.fn(() => 'blob:x'), revoke: vi.fn() };
    vi.stubGlobal('URL', Object.assign(URL, { createObjectURL: urls.create, revokeObjectURL: urls.revoke }));
    const click = vi.spyOn(HTMLAnchorElement.prototype, 'click').mockImplementation(() => {});
    const render = [...image().querySelectorAll<HTMLButtonElement>('button')].find(
      (b) => b.textContent?.trim() === 'Render',
    )!;
    expect(render).toBeDefined();
    render.click();
    const footer = () => render.parentElement!;
    const names = () =>
      [...footer().querySelectorAll('button')].map((b) => b.getAttribute('aria-label') ?? b.textContent?.trim());
    await until(async () => {
      await settle();
      return footer().textContent!.includes('Saved 1cbs_spin.mp4');
    });
    expect(click).toHaveBeenCalled();
    expect(image().querySelector('[data-video-saved]')).toBeNull();
    // the info line says the file, its x ends it, then Save again (the footer's lesser action), then Render
    expect(names()).toEqual(['Clear the file', 'Save again', 'Render']);
    const clear = footer().querySelector<HTMLButtonElement>('[aria-label="Clear the file"]')!;
    expect(clear.previousElementSibling?.textContent).toBe('Saved 1cbs_spin.mp4 · 4.2 MB');
    expect(clear.querySelector('svg')).not.toBeNull();
    [...footer().querySelectorAll('button')].find((b) => b.textContent?.trim() === 'Save again')!.click();
    await settle();
    expect(click).toHaveBeenCalledTimes(2);
    clear.click();
    await settle();
    expect(names()).toEqual(['Render']);
    expect(footer().textContent).not.toContain('Saved');
  });
});
