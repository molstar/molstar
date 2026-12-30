/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What `@molstar/graphics` draws, at a glance: a picture and a sentence each, drawn here one after another on one
// canvas (a browser has only so many). A picture leads to the page to try it on.

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { addStyles, select } from './page.js';
import {
  clipScene,
  clipSettings,
  type EffectName,
  Effects,
  effectScene,
  effectSettings,
  geometryScene,
  markScene,
  markSettings,
  Transparencies,
  type TransparencyMode,
  transparencyScene,
  transparencySettings,
} from './pages.js';
import { Geometries, type GeometryKind, type GeometryName } from './scenes.js';
import { type Backend, Backends, type Scene, Stage } from './stage.js';

interface Picture {
  name: string;
  text: string;
  scene: (stage: Stage) => Promise<Scene>;
  /** the story to try it on, where not its section's */
  story?: string;
}

const Sections: { name: string; story: string; pictures: Picture[] }[] = [
  {
    name: 'Geometries',
    story: 'graphics-geometries--geometries',
    pictures: (Object.keys(Geometries) as GeometryName[]).map((kind) => {
      const { name, text, size }: GeometryKind = Geometries[kind];
      const at = size ? (size[2] - size[0]) / (size[1] - size[0]) : 0;
      return {
        name,
        text,
        scene: (stage) => geometryScene({ kind, size: at, alpha: 1 }, stage.graphics!),
        story: kind === 'splats' || kind === 'light' ? 'graphics-gaussian-splats--splats' : undefined,
      };
    }),
  },
  {
    name: 'Transparency',
    story: 'graphics-transparency--transparency',
    pictures: (Object.keys(Transparencies) as TransparencyMode[]).map((mode) => ({
      ...Transparencies[mode],
      scene: () => transparencyScene(transparencySettings(mode)),
    })),
  },
  {
    name: 'Light and effects',
    story: 'graphics-light-and-effects--effects',
    pictures: [
      { name: 'None', text: 'The scene as it is, lit and shaded.', scene: () => effectScene(effectSettings()) },
      ...(Object.keys(Effects) as EffectName[]).map((effect) => ({
        ...Effects[effect],
        scene: () => effectScene(effectSettings(effect)),
      })),
    ],
  },
  {
    name: 'Clipping',
    story: 'graphics-clipping--clipping',
    pictures: [
      {
        name: 'Clip objects',
        text: 'A plane, sphere, cube, cylinder or cone cuts the scene open.',
        scene: () => clipScene(clipSettings()),
      },
      {
        name: 'From inside out',
        text: 'The other side kept, here of a sphere.',
        scene: () => clipScene(clipSettings({ type: 'sphere', invert: true, x: 1.5 })),
      },
      {
        name: 'Ghost',
        text: 'What was cut away left as a faint shape.',
        scene: () => clipScene(clipSettings({ ghost: true })),
      },
    ],
  },
  {
    name: 'Marking and picking',
    story: 'graphics-marking-and-picking--marking',
    pictures: [
      {
        name: 'Highlight',
        text: 'What the pointer is on.',
        scene: () => markScene(markSettings(), new Map([[1, MarkerAction.Highlight]])),
      },
      {
        name: 'Selection',
        text: 'What was picked, its edges drawn also where it is hidden.',
        scene: () => markScene(markSettings(), new Map([[2, MarkerAction.Select]])),
      },
    ],
  },
];

const Styles = `
graphics-overview { display: block; }
.go { min-height: 100vh; box-sizing: border-box; padding: 1.5rem; background: #f6f6f4; color: #222;
  font: 14px/1.45 system-ui, sans-serif; }
.go header { display: flex; flex-wrap: wrap; gap: .5rem 2rem; align-items: end; justify-content: space-between; }
.go h1 { font-size: 1.6rem; margin: 0; }
.go h2 { font-size: 1.1rem; margin: 2rem 0 .75rem; }
.go header p { margin: .25rem 0 0; color: #555; max-width: 40rem; }
.go header label { display: flex; gap: .5rem; align-items: center; }
.go-grid { display: grid; grid-template-columns: repeat(auto-fill, minmax(13rem, 1fr)); gap: 1rem; }
.go-grid a { display: block; background: #fff; border: 1px solid #ddd; border-radius: 8px; overflow: hidden;
  color: inherit; text-decoration: none; }
.go-grid a:hover, .go-grid a:focus-visible { border-color: #3b7dd8; box-shadow: 0 2px 10px #0002; }
.go-grid canvas { display: block; width: 100%; aspect-ratio: 4 / 3; background: #ececea; }
.go-grid b { display: block; padding: .6rem .75rem 0; }
.go-grid span { display: block; padding: .1rem .75rem .7rem; color: #555; font-size: 13px; }
.go .gs-stage { position: fixed; left: -500px; width: 400px; height: 300px; }
.go .error { color: #b00020; }
`;

const Width = 520;
const Height = 390;

class GraphicsOverview extends HTMLElement {
  private stage: Stage | undefined;
  private readonly tiles: { picture: Picture; canvas: HTMLCanvasElement; text: HTMLElement }[] = [];

  connectedCallback() {
    addStyles('go-styles', Styles);
    this.className = 'go';
    this.tiles.length = 0;
    const head = document.createElement('header');
    const title = document.createElement('div');
    const h1 = document.createElement('h1');
    h1.textContent = 'What the graphics can draw';
    const intro = document.createElement('p');
    intro.textContent = 'Every picture is drawn here, by your browser, as the page opens. Click one to try it.';
    title.append(h1, intro);
    head.append(
      title,
      select<Backend>('Drawn with', Backends, 'webgl2', (v) => void this.draw(v)),
    );
    this.append(head);
    for (const section of Sections) {
      const h2 = document.createElement('h2');
      h2.textContent = section.name;
      const grid = document.createElement('div');
      grid.className = 'go-grid';
      for (const picture of section.pictures) {
        const link = document.createElement('a');
        link.href = `./?path=/story/${picture.story ?? section.story}`;
        link.target = '_top';
        const canvas = document.createElement('canvas');
        Object.assign(canvas, { width: Width, height: Height });
        const name = document.createElement('b');
        name.textContent = picture.name;
        const text = document.createElement('span');
        text.textContent = picture.text;
        link.append(canvas, name, text);
        grid.append(link);
        this.tiles.push({ picture, canvas, text });
      }
      this.append(h2, grid);
    }
    void this.draw('webgl2');
  }

  disconnectedCallback() {
    this.stage?.dispose();
    this.stage = undefined;
    this.replaceChildren();
  }

  private async draw(backend: Backend) {
    this.stage?.dispose();
    this.stage?.el.remove();
    const stage = (this.stage = new Stage());
    this.append(stage.el);
    if (!(await stage.start(backend))) return;
    for (const { picture, canvas, text } of this.tiles) {
      try {
        const scene = await picture.scene(stage);
        if (this.stage !== stage) {
          for (const o of scene.objects) o.destroy();
          return;
        }
        stage.show(scene, true);
        const image = await stage.image(Width, Height);
        if (this.stage !== stage) return;
        canvas.getContext('2d')!.putImageData(image, 0, 0);
        text.className = '';
        text.textContent = picture.text;
      } catch (e) {
        if (this.stage !== stage) return;
        console.error(e);
        text.className = 'error';
        text.textContent = `Not drawn: ${e instanceof Error ? e.message : e}`;
      }
    }
    // the pictures stay, their canvas and its memory do not
    stage.dispose();
    stage.el.remove();
  }
}

if (!customElements.get('graphics-overview')) customElements.define('graphics-overview', GraphicsOverview);

const meta: Meta = { title: 'Graphics/Overview', parameters: { layout: 'fullscreen' } };
export default meta;

export const Overview: StoryObj = { name: 'Overview', render: () => document.createElement('graphics-overview') };
