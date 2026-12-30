/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Gaussian splats two ways, side by side: covering each other, sorted back to front, and adding their light, for a
// volume fitted as a sum of Gaussians. The volumes are made up here.

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { OrderedSet } from '@molstar/core/data/int';
import { ShapeGroup } from '@molstar/model/model/shape/shape';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { Color } from '@molstar/core/util/color';
import { Canvas3D, Canvas3DContext, DefaultCanvas3DParams } from '@molstar/graphics/canvas3d/canvas3d';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { DefaultPasses } from '@molstar/graphics/canvas3d/passes/default-passes';
import { WebGL2Backend } from '@molstar/graphics/gl/contexts/webgl';
import { WebGPUBackend } from '@molstar/graphics/gl/contexts/webgpu';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { MeshBuilder } from '@molstar/graphics/geo/geometry/mesh/mesh-builder';
import * as Shape from '@molstar/graphics/geo/shape/shape';
import { ShapeRepresentation } from '@molstar/graphics/repr/shape/representation';
import { GaussianSplats } from '@molstar/graphics/geo/geometry/gaussian-splats/gaussian-splats';
import { makeVolume, type Volume, type VolumeKind, Volumes } from './splat-volumes.js';

interface Settings {
  /** which of the two are there */
  shown: 'both' | 'sorted' | 'light';
  volume: VolumeKind;
  count: number;
  windows: [number, number][];
  colors: Color[];
  surface: boolean;
  surfaceAt: number;
  clip: boolean;
  orthographic: boolean;
  turn: boolean;
  backend: 'webgl2' | 'webgpu';
}

const Defaults: Settings = {
  shown: 'both',
  volume: 'cell',
  count: 16000,
  windows: [
    [0, 0.6],
    [0, 1],
    [0, 0.8],
  ],
  colors: [Color(0x35e0a0), Color(0x5a78ff), Color(0xff8a30)],
  surface: false,
  surfaceAt: 0,
  clip: false,
  orthographic: false,
  turn: false,
  backend: 'webgl2',
};

const Off = { name: 'off' as const, params: {} };

/** One of the two canvases: the volume with splats that cover (`light` false) or add light */
class Pane {
  readonly el = document.createElement('div');
  readonly note = document.createElement('div');
  canvas3d: Canvas3D | undefined;
  private context: Canvas3DContext | undefined;
  private disposed = false;
  private observer: ResizeObserver | undefined;
  private readonly splats;
  private readonly wall;
  private volume: Volume | undefined;
  private colors = '';
  private frames = 0;
  private since = 0;

  constructor(
    private readonly light: boolean,
    title: string,
  ) {
    this.el.className = 'sl-pane';
    const head = document.createElement('header');
    head.append(title, this.note);
    this.el.append(head);
    this.splats = ShapeRepresentation(
      (_ctx, data: { volume: Volume; colors: Color[] }, _props, prev) =>
        Shape.create(
          'splats',
          data,
          data.volume.createSplats(prev?.geometry),
          (g) => data.colors[data.volume.groups[g].channel],
          () => 1,
          (g) => data.volume.groups[g].name,
        ),
      GaussianSplats.Utils,
    );
    this.wall = ShapeRepresentation(
      (_ctx, { z }: { z: number }, _props, prev) =>
        Shape.create(
          'surface',
          z,
          wallMesh(prev?.geometry),
          () => Color(0x808890),
          () => 1,
          () => 'the surface',
          [Mat4.fromTranslation(Mat4(), Vec3.create(0, 0, z))],
        ),
      Mesh.Utils,
    );
  }

  async start(backend: Settings['backend']) {
    const canvas = document.createElement('canvas');
    const host = document.createElement('div');
    host.className = 'sl-canvas';
    host.append(canvas);
    this.el.append(host);
    const resize = () => {
      const { clientWidth, clientHeight } = host;
      canvas.width = Math.max(1, Math.round(clientWidth * devicePixelRatio));
      canvas.height = Math.max(1, Math.round(clientHeight * devicePixelRatio));
      this.canvas3d?.requestResize();
    };
    resize();
    const context = await Canvas3DContext.create(
      canvas,
      new DefaultAssetManager(),
      backend === 'webgpu' ? [WebGPUBackend, WebGL2Backend] : [WebGL2Backend],
      { passes: DefaultPasses },
    );
    if (this.disposed) {
      context.dispose();
      return;
    }
    this.context = context;
    const canvas3d = (this.canvas3d = Canvas3D.create(context, {
      renderer: { ...DefaultCanvas3DParams.renderer, backgroundColor: Color(0x000000) },
      camera: { ...DefaultCanvas3DParams.camera, helper: { axes: Off, scale: Off } },
      cameraFog: Off,
      multiSample: { ...DefaultCanvas3DParams.multiSample, mode: 'off' },
    }));
    canvas3d.didDraw.subscribe(() => this.frames++);
    canvas3d.interaction.hover.subscribe(({ current }) => {
      const { loci } = current;
      this.note.textContent = ShapeGroup.isLoci(loci) ? loci.shape.getLabel(OrderedSet.min(loci.groups[0].ids), 0) : '';
    });
    this.observer = new ResizeObserver(resize);
    this.observer.observe(host);
    canvas3d.animate();
  }

  async show(s: Settings, resetCamera: boolean) {
    const { canvas3d } = this;
    if (!canvas3d) return;
    const volume = makeVolume(s.volume, s.count);
    const colors = `${s.colors}`;
    // moving a window makes no splats again
    const data = volume !== this.volume || colors !== this.colors ? { volume, colors: [...s.colors] } : undefined;
    const clip = {
      variant: 'pixel' as const,
      objects: s.clip
        ? [
            {
              type: 'plane' as const,
              invert: false,
              position: Vec3.create(s.surfaceAt, 0, 0),
              rotation: { axis: Vec3.create(0, 0, 1), angle: 90 },
              scale: Vec3.create(1, 1, 1),
              transform: Mat4.identity(),
            },
          ]
        : [],
    };
    const channels = s.windows.map((window, i) => ({ window, color: s.colors[i] }));
    await this.splats
      .createOrUpdate(
        { light: this.light ? { name: 'on', params: { channels } } : { name: 'off', params: {} }, clip },
        data,
      )
      .run();
    this.volume = volume;
    this.colors = colors;
    canvas3d.add(this.splats);
    if (s.surface) {
      await this.wall.createOrUpdate({ doubleSided: true }, { z: s.surfaceAt }).run();
      canvas3d.add(this.wall);
    } else {
      canvas3d.remove(this.wall);
    }
    canvas3d.setProps({
      camera: { ...canvas3d.props.camera, mode: s.orthographic ? 'orthographic' : 'perspective' },
      trackball: {
        ...canvas3d.props.trackball,
        animate: s.turn
          ? { name: 'spin', params: { speed: 0.1, axis: Vec3.create(0, -1, 0) } }
          : { name: 'off', params: {} },
      },
    });
    canvas3d.commit(true);
    if (resetCamera) canvas3d.requestCameraReset({ durationMs: 0 });
    canvas3d.requestDraw();
  }

  /** The frames a second since it was last asked */
  rate() {
    const now = performance.now();
    const rate = (this.frames * 1000) / (now - this.since);
    this.frames = 0;
    this.since = now;
    return rate;
  }

  dispose() {
    this.disposed = true;
    this.observer?.disconnect();
    this.canvas3d?.dispose();
    this.context?.dispose();
    this.canvas3d = this.context = undefined;
    this.splats.destroy();
    this.wall.destroy();
  }
}

/** A square across the volume in the plane z = 0 */
function wallMesh(prev?: Mesh) {
  const builder = MeshBuilder.createState(8, 8, prev);
  builder.currentGroup = 0;
  const at = (x: number, y: number) => Vec3.create(x * 9, y * 9, 0);
  MeshBuilder.addTriangle(builder, at(-1, -1), at(1, -1), at(1, 1));
  MeshBuilder.addTriangle(builder, at(1, 1), at(-1, 1), at(-1, -1));
  return MeshBuilder.getMesh(builder);
}

const Styles = `
.sl { display: grid; grid-template-columns: 1fr 1fr 20rem; height: 100vh; background: #111; color: #ddd;
  font: 13px/1.4 system-ui, sans-serif; gap: 1px; }
.sl-pane { position: relative; display: flex; flex-direction: column; min-width: 0; background: #000; }
.sl-pane header { display: flex; justify-content: space-between; padding: .5rem .75rem; background: #1b1b1b; }
.sl-pane header div { color: #fff; }
.sl-canvas { flex: 1; min-height: 0; position: relative; }
.sl-canvas canvas { position: absolute; inset: 0; width: 100%; height: 100%; }
.sl-form { padding: .75rem; background: #1b1b1b; display: flex; flex-direction: column; gap: .6rem; overflow: auto; }
.sl-form label { display: grid; grid-template-columns: 6.5rem 1fr 3.2rem; align-items: center; gap: .3rem; }
.sl-form input[type=range], .sl-form select { min-width: 0; }
.sl-form output { text-align: right; }
.sl-form label.check { display: flex; gap: .4rem; }
.sl-form fieldset { border: 1px solid #444; display: flex; flex-direction: column; gap: .3rem; padding: .4rem .6rem; }
.sl-form output { color: #aaa; }
@media (max-width: 760px) {
  .sl { grid-template-columns: 1fr 1fr; grid-template-rows: 1fr minmax(8rem, 40%); }
  .sl-form { grid-column: 1 / -1; }
}
.sl.light .sl-pane:nth-child(1), .sl.sorted .sl-pane:nth-child(2), .sl.sorted .sl-light { display: none; }
.sl.light, .sl.sorted { grid-template-columns: 1fr 20rem; }
@media (max-width: 760px) { .sl.light, .sl.sorted { grid-template-columns: 1fr; } }
`;

class SplatsPage extends HTMLElement {
  private readonly s: Settings = structuredClone(Defaults);
  private panes: Pane[] = [];
  private stage: HTMLElement[] = [];
  private busy = false;
  private again: { reset: boolean } | undefined;
  private timer: ReturnType<typeof setInterval> | undefined;
  private readonly rates = document.createElement('output');

  connectedCallback() {
    this.arrange();
    const style = document.createElement('style');
    style.textContent = Styles;
    document.head.append(style);
    this.append(this.form());
    void this.open();
    this.timer = setInterval(() => {
      const [covers, adds] = this.panes.map((p) => p.rate().toFixed(0));
      this.rates.textContent = this.s.turn ? `Frames a second: ${covers} covering, ${adds} adding` : '';
    }, 1000);
  }

  disconnectedCallback() {
    clearInterval(this.timer);
    for (const p of this.panes) p.dispose();
    this.replaceChildren();
  }

  private async open() {
    for (const p of this.panes) p.dispose();
    for (const el of this.stage) el.remove();
    this.panes = [new Pane(false, 'Covering, sorted (as today)'), new Pane(true, 'Adding light')];
    this.stage = this.panes.map((p) => p.el);
    this.prepend(...this.stage);
    await Promise.all(this.panes.map((p) => p.start(this.s.backend)));
    this.link();
    this.update(true);
  }

  /** The canvases shown beside the settings; one not shown keeps its view */
  private arrange() {
    this.className = `sl ${this.s.shown}`;
  }

  /** Both seen from one place */
  private link() {
    const [a, b] = this.panes.map((p) => p.canvas3d);
    if (!a || !b) return;
    // the view both have: a drawn frame of another one is where the user moved it (the controls tell nobody else)
    const shared = a.camera.getSnapshot();
    for (const [one, other] of [
      [a, b],
      [b, a],
    ]) {
      one.didDraw.subscribe(() => {
        if (Camera.areSnapshotsEqual(shared, one.camera.state)) return;
        Camera.copySnapshot(shared, one.camera.state);
        Camera.copySnapshot(other.camera.state, shared);
        other.requestDraw();
      });
    }
  }

  private async update(reset = false) {
    if (this.busy) {
      this.again = { reset: reset || !!this.again?.reset };
      return;
    }
    this.busy = true;
    try {
      for (const p of this.panes) await p.show(this.s, reset);
    } finally {
      this.busy = false;
    }
    const { again } = this;
    this.again = undefined;
    if (again) void this.update(again.reset);
  }

  private form() {
    const form = document.createElement('div');
    form.className = 'sl-form';
    const { s } = this;

    const select = <T extends string>(name: string, options: Record<T, string>, value: T, set: (v: T) => void) => {
      const el = document.createElement('select');
      for (const [k, text] of Object.entries<string>(options)) el.add(new Option(text, k, false, k === value));
      el.addEventListener('change', () => set(el.value as T));
      return labelled(name, el);
    };
    const slider = (
      name: string,
      [min, max, step]: [number, number, number],
      value: number,
      set: (v: number) => void,
      show = (v: number) => `${v}`,
    ) => {
      const el = document.createElement('input');
      Object.assign(el, { type: 'range', min, max, step, value });
      const out = document.createElement('output');
      out.textContent = show(value);
      el.addEventListener('input', () => {
        out.textContent = show(el.valueAsNumber);
        set(el.valueAsNumber);
      });
      return labelled(name, el, out);
    };
    const check = (name: string, value: boolean, set: (v: boolean) => void) => {
      const el = document.createElement('input');
      Object.assign(el, { type: 'checkbox', checked: value });
      el.addEventListener('change', () => set(el.checked));
      const label = document.createElement('label');
      label.className = 'check';
      label.append(el, name);
      return label;
    };

    form.append(
      select('Splats', { both: 'Side by side', sorted: 'Sorted', light: 'Adding light' }, s.shown, (v) => {
        s.shown = v;
        this.arrange();
      }),
      select('Volume', Volumes, s.volume, (v) => {
        s.volume = v;
        void this.update(true);
      }),
      slider(
        'Count',
        [2, 5.5, 0.05],
        Math.log10(s.count),
        (v) => {
          s.count = Math.round(10 ** v);
          void this.update();
        },
        (v) => Math.round(10 ** v).toLocaleString('en'),
      ),
      ...s.windows.map((w, i) => {
        const set = document.createElement('fieldset');
        const legend = document.createElement('legend');
        legend.textContent = ['Filaments', 'Nucleus', 'Vesicles'][i];
        const color = document.createElement('input');
        Object.assign(color, { type: 'color', value: Color.toHexStyle(s.colors[i]) });
        color.addEventListener('input', () => {
          s.colors[i] = Color(parseInt(color.value.slice(1), 16));
          void this.update();
        });
        set.append(
          legend,
          ofLight(
            slider('Black at', [0, 1, 0.005], w[0], (v) => {
              w[0] = v;
              void this.update();
            }),
          ),
          ofLight(
            slider('Full color at', [0.005, 2, 0.005], w[1], (v) => {
              w[1] = v;
              void this.update();
            }),
          ),
          labelled('Color', color),
        );
        return set;
      }),
      check('A surface through it', s.surface, (v) => {
        s.surface = v;
        void this.update();
      }),
      check('Cut by a clip plane', s.clip, (v) => {
        s.clip = v;
        void this.update();
      }),
      slider('Surface and plane at', [-8, 8, 0.1], s.surfaceAt, (v) => {
        s.surfaceAt = v;
        void this.update();
      }),
      check('Orthographic', s.orthographic, (v) => {
        s.orthographic = v;
        void this.update();
      }),
      check('Turning', s.turn, (v) => {
        s.turn = v;
        void this.update();
      }),
      this.rates,
      select('Drawn with', { webgl2: 'WebGL2', webgpu: 'WebGPU' }, s.backend, (v) => {
        s.backend = v;
        void this.open();
      }),
    );
    return form;
  }
}

function labelled(name: string, ...content: HTMLElement[]) {
  const label = document.createElement('label');
  label.append(name, ...content);
  return label;
}

/** A setting of the light alone */
function ofLight(el: HTMLElement) {
  el.classList.add('sl-light');
  return el;
}

if (!customElements.get('gaussian-splats')) customElements.define('gaussian-splats', SplatsPage);

const meta: Meta = {
  title: 'Graphics/Gaussian splats',
  parameters: { layout: 'fullscreen' },
};
export default meta;

export const Splats: StoryObj = {
  name: 'Gaussian splats',
  render: () => document.createElement('gaussian-splats'),
};
