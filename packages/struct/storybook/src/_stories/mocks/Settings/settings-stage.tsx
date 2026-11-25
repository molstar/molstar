/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Settings mock's stage: a fake canvas drawing the look (a picture, in its own data colors: the background, the
// chains, the effects), the stage's status line for toasts, and the mock's own controls (what makes the edge cases
// happen: Undo and Redo, a change from elsewhere, no store). The canvas is the plugin's in the product.

import { derive } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { watch } from '@molstar/ui/dom';
import { StatusLine } from '@molstar/ui/status/status-line';
import type { Look } from './settings-params.js';
import type { SettingsMock } from './settings-model.js';

const chainA = '#4e79a7';
const chainB = '#f28e2b';
const ligand = '#59a14f';
const ink = '#1b1b1b';

const hex = (c: number) => `#${(c >>> 0).toString(16).padStart(6, '0')}`;

/** The scene as one SVG: the look's background, lighting and effects drawn crudely, so an edit is seen on the canvas. */
export function sceneSvg(look: Look): string {
  const { background: bg, lighting: l, camera: cam } = look;
  const W = 1000;
  const H = 620;
  const fog = l.fog.name === 'on' ? (l.fog.params.far as number) : 0;
  const bright = 0.5 + l.ambient * 0.5 + l.key * 0.5;
  const scale = cam.projection === 'orthographic' ? 0.92 : Math.min(1.5, Math.max(0.6, 45 / (cam.fov as number)));
  const paths = (width: number, stroke: (c: string) => string) =>
    `<path d="M8 62 C 20 8, 42 8, 50 40 S 80 74, 92 22" stroke="${stroke(chainA)}" stroke-width="${width + 2}"/>
     <g ${l.depthOfField ? 'filter="url(#dof)"' : ''}><path d="M10 22 q 7 -14 14 0 t 14 0 t 14 0 t 14 0 t 14 0" stroke="${stroke(chainB)}" stroke-width="${width}"/>
     <circle cx="48" cy="60" r="${width * 0.65}" fill="${stroke(ligand)}" stroke="none"/><circle cx="57" cy="66" r="${width * 0.5}" fill="${stroke(ligand)}" stroke="none"/></g>`;
  const defs = `<defs>
    <pattern id="chk" width="40" height="40" patternUnits="userSpaceOnUse"><rect width="40" height="40" fill="#e6e6e6"/><rect width="20" height="20" fill="#fff"/><rect x="20" y="20" width="20" height="20" fill="#fff"/></pattern>
    <filter id="occ" x="-20%" y="-20%" width="140%" height="140%"><feDropShadow dx="0" dy="0" stdDeviation="2.2" flood-color="#000" flood-opacity=".55"/></filter>
    <filter id="blm" x="-30%" y="-30%" width="160%" height="160%"><feGaussianBlur stdDeviation="3" result="b"/><feMerge><feMergeNode in="b"/><feMergeNode in="SourceGraphic"/></feMerge></filter>
    <filter id="dof"><feGaussianBlur stdDeviation="1.6"/></filter>
    <linearGradient id="fog" x1="0" x2="1"><stop offset="0.35" stop-color="${hex(bg.color)}" stop-opacity="0"/><stop offset="1" stop-color="${hex(bg.color)}" stop-opacity="${(fog * 0.85).toFixed(2)}"/></linearGradient>
    <radialGradient id="ill" cx=".35" cy=".3" r=".7"><stop offset="0" stop-color="#fff" stop-opacity=".35"/><stop offset="1" stop-color="#fff" stop-opacity="0"/></radialGradient>
  </defs>`;
  const back = bg.transparent
    ? `<rect width="${W}" height="${H}" fill="url(#chk)"/>`
    : `<rect width="${W}" height="${H}" fill="${hex(bg.color)}"/>`;
  const filter = [l.occlusion ? 'url(#occ)' : '', l.bloom ? 'url(#blm)' : ''].filter(Boolean);
  const structure = `<g transform="translate(${W / 2} ${H / 2}) scale(${(5.2 * scale).toFixed(2)}) translate(-50 -42)" fill="none" stroke-linecap="round" stroke-linejoin="round" style="filter: brightness(${bright.toFixed(2)})">
    ${l.shadow ? '<ellipse cx="50" cy="86" rx="36" ry="4.5" fill="#000" opacity=".22" stroke="none"/>' : ''}
    <g ${filter.length ? `style="filter: ${filter.join(' ')}"` : ''}>
      ${l.outline ? paths(7, () => ink) : ''}
      ${paths(l.outline ? 4.4 : 7, (c) => c)}
    </g>
  </g>`;
  const over = `${fog ? `<rect width="${W}" height="${H}" fill="url(#fog)"/>` : ''}${l.illumination.name === 'on' ? `<rect width="${W}" height="${H}" fill="url(#ill)"/>` : ''}`;
  return `${defs}${back}${structure}${over}`;
}

function FakeCanvas(props: { mock: SettingsMock }) {
  const { mock } = props;
  const svg = (
    <svg
      style="position: absolute; inset: 0; width: 100%; height: 100%; display: block;"
      viewBox="0 0 1000 620"
      preserveAspectRatio="xMidYMid slice"
      role="img"
      aria-label="The scene, drawn with the canvas look"
    />
  ) as unknown as SVGElement;
  watch([mock.look], () => {
    svg.innerHTML = sceneSvg(mock.look.value);
  });
  return svg as unknown as HTMLElement;
}

const rowStyle = 'display: flex; align-items: center; gap: var(--msui-space-2); flex-wrap: wrap;';

/** The canvas side: the fake canvas with the stage's status line, and the mock's controls under it. */
export function Stage(props: { mock: SettingsMock; controls?: boolean }) {
  const { mock } = props;
  const renderer = derive(mock.prefs, (p) => p.renderer);
  const device = derive(renderer, (r) => {
    const backend =
      r.backend === 'auto' ? 'WebGL 2' : ({ webgpu: 'WebGPU', webgl2: 'WebGL 2', webgl1: 'WebGL 1' } as any)[r.backend];
    return `device: pixel scale ${(r.pixelScale as number).toFixed(2)}× · ${backend} · XR ${r.xr}`;
  });
  let background = 0;
  const elsewhere = [0x1b2330, 0xfcfbf9, 0xf4e3d3];
  return (
    <div style="flex: 1; min-width: 0; display: grid; grid-template-rows: 1fr auto; background: var(--msui-surface-sunken);">
      <div style="position: relative; min-height: 0; overflow: hidden;">
        <FakeCanvas mock={mock} />
        {/* The stage's status line, bottom left: a finished action is a toast here, not a row in the panel. */}
        <div style="position: absolute; left: var(--msui-space-3); bottom: var(--msui-space-3);" data-mock="status">
          <StatusLine status={mock.status} />
        </div>
      </div>
      {props.controls === false ? null : (
        <div
          style={`${rowStyle} padding: var(--msui-space-2) var(--msui-space-3); font-size: var(--msui-text-xs);`}
          data-mock="controls"
        >
          <strong>Mock controls</strong>
          <Button
            size="xs"
            pressed={derive(mock.panel, (p) => p === 'settings')}
            onClick={() => mock.plugin.commands.run('view.open', { view: 'settings' })}
          >
            Settings
          </Button>
          <Button
            size="xs"
            pressed={derive(mock.panel, (p) => p === 'canvas')}
            onClick={() => mock.plugin.commands.run('view.open', { view: 'canvas' })}
          >
            Canvas settings
          </Button>
          <Button
            size="xs"
            disabled={derive(mock.past, (p) => p.length === 0)}
            onClick={() => mock.plugin.commands.run('history.undo')}
          >
            Undo
          </Button>
          <Button
            size="xs"
            disabled={derive(mock.future, (p) => p.length === 0)}
            onClick={() => mock.plugin.commands.run('history.redo')}
          >
            Redo
          </Button>
          <Button
            size="xs"
            title="A command from elsewhere changes the background: the open form follows it, unless it is being edited"
            onClick={() => {
              background = (background + 1) % elsewhere.length;
              mock.plugin.commands.run('canvas.set', {
                view: 'main',
                look: { background: { color: elsewhere[background], transparent: false } },
              });
            }}
          >
            Change the background elsewhere
          </Button>
          <Button
            size="xs"
            pressed={derive(mock.hasStore, (h) => !h)}
            onClick={() => mock.hasStore.set(!mock.hasStore.value)}
          >
            No store passed
          </Button>
          <span>{device}</span>
          <span>{derive(mock.past, (p) => `undo steps: ${p.length}`)}</span>
        </div>
      )}
    </div>
  );
}
