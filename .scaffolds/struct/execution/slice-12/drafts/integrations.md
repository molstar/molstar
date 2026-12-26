# Ten integrations, as written against the API of 2026-12-24

The audit's scratch code, kept as the drafts of the examples: what each scenario takes today, or where it stops. The letters are
[embed.md](../../slice-10/audit/embed.md)'s, section 2. Typechecked then; not maintained.

## a1.ts

```ts
// a. naive: canvas alone, minimal spec, click
import { createStructPlugin, MinimalStructPluginSpec } from '@molstar/struct-plugin';
import { domCanvasHost, domPorts } from '@molstar/struct-viewer';

export async function a(div: HTMLElement) {
  const plugin = await createStructPlugin(MinimalStructPluginSpec(), domPorts());
  await plugin.attachCanvas(domCanvasHost(div));
  await plugin.api.data.loadEntry({ source: 'pdb', ids: ['1cbs'] });
  plugin.on('click', (e) => console.log(e.label, e.target), { surface: 'canvas' });
  return plugin;
}

```

## a2.ts

```ts
// a. imports avoiding the viewer root
import { createStructPlugin, MinimalStructPluginSpec } from '@molstar/struct-plugin';
import { domCanvasHost } from '@molstar/struct-viewer/dom-canvas-host';
import { domPorts } from '@molstar/struct-viewer/ports';
export async function a(div: HTMLElement) {
  const plugin = await createStructPlugin(MinimalStructPluginSpec(), domPorts());
  await plugin.attachCanvas(domCanvasHost(div));
  // without /default imported: are the focus/selection typed?
  await plugin.api.focus.set({ target: 'ligand' });
  await plugin.commands.run('focus.set', { target: 'ligand' });
}

```

## a3.ts

```ts
// a. default spec: hover, focus
import { createStructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { domCanvasHost, domPorts } from '@molstar/struct-viewer';
export async function a(div: HTMLElement, label: HTMLElement) {
  const plugin = await createStructPlugin(DefaultStructPluginSpec(), domPorts());
  await plugin.attachCanvas(domCanvasHost(div));
  const r = await plugin.api.data.loadEntry({ source: 'pdb', ids: ['1cbs'] });
  if (!r.ok) throw new Error(r.message);
  plugin.models.hover.current.subscribe((h) => (label.textContent = h?.label ?? ''));
  plugin.on('click', (e) => { console.log(e.label, e.target); });
  return () => plugin.dispose();
}

```

## b.ts

```ts
// b. canvas and sequence band
import { createStructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { domCanvasHost, domPorts, mountSequenceBand, sequenceBandShown } from '@molstar/struct-viewer';
export async function b(canvas: HTMLElement, band: HTMLElement) {
  const plugin = await createStructPlugin(DefaultStructPluginSpec(), domPorts());
  await plugin.attachCanvas(domCanvasHost(canvas));
  const seq = mountSequenceBand(plugin, band);
  sequenceBandShown(plugin).subscribe((on) => (band.hidden = !on));
  await plugin.api.data.loadEntry({ source: 'pdb', ids: ['1cbs'] });
  return async () => { seq.dispose(); await plugin.dispose(); };
}
// the band with my own tracks and height
export function tracks(p: Awaited<ReturnType<typeof createStructPlugin>>) {
  return p.commands.run('sequence.set-style', { style: 'none' });
}

```

## c.tsx

```tsx
/** @jsxImportSource react */
// c. canvas + my own React panel
import { useEffect, useRef, useState } from 'react';
import { createStructPlugin, type SceneNode, type StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { domCanvasHost, domPorts } from '@molstar/struct-viewer';
import { useReactive } from '@molstar/ui/react';

export function MyViewer(props: { pdb: string }) {
  const host = useRef<HTMLDivElement>(null);
  const [plugin, setPlugin] = useState<StructPlugin>();
  useEffect(() => {
    let gone = false;
    let made: StructPlugin | undefined;
    void (async () => {
      const p = await createStructPlugin(DefaultStructPluginSpec(), domPorts());
      if (gone) return p.dispose();
      made = p;
      await p.attachCanvas(domCanvasHost(host.current!));
      if (gone) return;
      setPlugin(p);
      await p.api.data.loadEntry({ source: 'pdb', ids: [props.pdb] });
    })();
    return () => { gone = true; void made?.dispose(); };
  }, [props.pdb]);
  return (
    <div style={{ display: 'flex' }}>
      <div ref={host} style={{ position: 'relative', width: 600, height: 400 }} />
      {plugin ? <Components plugin={plugin} /> : null}
    </div>
  );
}
function Components({ plugin }: { plugin: StructPlugin }) {
  const roots = useReactive(plugin.models.scene.roots);
  return <ul>{roots.filter((n) => n.kind === 'structure').map((s) => <Structure key={s.id} plugin={plugin} node={s} />)}</ul>;
}
function Structure({ plugin, node }: { plugin: StructPlugin; node: SceneNode }) {
  const components = useReactive(plugin.models.scene.children(node.id));
  return (
    <li>{node.label}
      <ul>{components.filter((c) => c.kind === 'component').map((c) => (
        <li key={c.id}>
          <input type="checkbox" checked={c.visible} onChange={() => void plugin.commands.run('scene.set-visibility', { node: c.id, visible: !c.visible })} />
          {c.label}
          <input type="color" onChange={(e) => void plugin.commands.run('representation.color', { target: `@${c.id}`, color: e.target.value })} />
        </li>))}
      </ul>
    </li>
  );
}

```

## d.ts

```ts
// d. the full viewer minus Export, Snapshots and Home, with a tab of my own (plain DOM)
import { DefaultStructViewerSpec } from '@molstar/struct-viewer';
import { createStructViewerHost } from '@molstar/struct-viewer/host';
import { domView } from '@molstar/ui/dom';
export async function d(el: HTMLElement) {
  const base = DefaultStructViewerSpec();
  return createStructViewerHost(el, {
    viewerSpec: {
      ...base,
      overrides: { 'core.tab.export': null, 'core.tab.snapshots': null, 'core.tab.home': null, 'core.toolbar.export': null },
      places: [...base.places, {
        place: 'rail-tab', id: 'my.tab.notes', label: 'Notes', icon: 'pencil',
        view: { mount: (host, ctx) => { host.textContent = 'Hello'; return () => {}; } },
      }],
    },
    loads: [{ kind: 'entry', source: 'pdb', ids: ['1cbs'] }],
  });
}
// a typo in an id: does it compile?
export const typo = { ...DefaultStructViewerSpec(), overrides: { 'core.tab.exprot': null, 'core.tab.scene': { lable: 'Mine' } } };
void domView;

```

## e.ts

```ts
// e. replace small parts
import { DefaultStructViewerSpec, type StructViewerSpec } from '@molstar/struct-viewer';
import { createStructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
const base = DefaultStructViewerSpec();
// 1. the reset button's icon/label/what it does
export const reset: StructViewerSpec = { ...base, overrides: {
  'core.toolbar.camera': { label: 'Fit', icon: 'focus', command: undefined, menu: undefined, run: (v: import('@molstar/struct-viewer').StructViewer) => void v.run('camera.frame') },
}};
// 2. hover label: only the lines (plugin) or its place
export const label: StructViewerSpec = { ...base, hoverLabel: 'cursor' };
export const plugin = () => createStructPlugin({ ...DefaultStructPluginSpec(), extensions: [{ id: 'my', title: 'My', labels: [{ id: 'my.label.a', priority: 1, line: () => ({ text: 'mine' }) }] }] });
// 3. splash
export const splash: StructViewerSpec = { ...base, splash: false };
// 4. a menu row: remove 'Rename'
export const menu: StructViewerSpec = { ...base, overrides: { 'core.node-menu.rename': null } };
// 5. inspector: add only
export const insp: StructViewerSpec = { ...base, places: [...base.places, { place: 'inspector-section', id: 'my.inspector.a', label: 'Mine', view: { mount: () => () => {} }, when: ({ subject }) => (subject as { kind: string }).kind === 'component' }] };

```

## f.ts

```ts
// f. one view alone
import { SceneView } from '@molstar/struct-viewer/views/scene/scene-view';
import { DefaultParts } from '@molstar/struct-viewer';
export const scene = DefaultParts().find((p) => p.id === 'core.tab.scene');
void SceneView;

```

## g.ts

```ts
import { createStructViewerHost } from '@molstar/struct-viewer/host';
import { DefaultStructViewerSpec } from '@molstar/struct-viewer';
// own theme object: is there one?
export const themed = (el: HTMLElement) =>
  createStructViewerHost(el, { options: { theme: 'my-brand' }, viewerSpec: DefaultStructViewerSpec() });

```

## h.ts

```ts
// h. own source, own format
import type { StructFormat, LoadAction, StructExtension } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
export const fmt: StructFormat = {} as any;
export const act: LoadAction = {} as any;
export const spec = { ...DefaultStructPluginSpec(), config: { data: { providers: { pdb: 'https://my/{id}' } } } };

```

## h2.ts

```ts
import type { StructExtension } from '@molstar/struct-plugin';
import { createStructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { DataFormatProvider } from '@molstar/engine/state/formats/provider';
import { StateObjectRef } from '@molstar/core/state';
const Csv = DataFormatProvider({
  name: 'mycsv', label: 'My CSV', description: 'x,y,z,element', category: 'Structure', stringExtensions: ['mycsv'],
  parse: async (plugin, data) => {
    const cell = StateObjectRef.resolveAndCheck(plugin.state.data, data)!;
    const text = String(cell.obj!.data);
    const pdb = text.trim().split('\n').map((l, i) => { const [x, y, z, e] = l.split(','); return `HETATM${String(i + 1).padStart(5)}  ${e.padEnd(3)} LIG A   1    ${(+x).toFixed(3).padStart(8)}${(+y).toFixed(3).padStart(8)}${(+z).toFixed(3).padStart(8)}  1.00  0.00          ${e.padStart(2)}`; }).join('\n');
    const raw = await plugin.builders.data.rawData({ data: pdb });
    return { trajectory: await plugin.builders.structure.parseTrajectory(raw, 'pdb') };
  },
});
export const MyFormat: StructExtension = {
  id: 'my-format', title: 'My format',
  formats: [{ id: 'mycsv', label: 'My CSV', category: 'structure', extensions: ['mycsv'], binary: false }],
  loadActions: [{ command: 'my.load', title: 'My data', description: 'From my server', order: 5 }],
  commands: () => [] as any,
  engineHook: ({ registrar }) => { registrar.registryEntry({ formats: [Csv] }); },
};
export async function go(ports: any) {
  const spec = DefaultStructPluginSpec();
  return createStructPlugin({ ...spec, extensions: [...(spec.extensions ?? []), MyFormat],
    config: { security: { base: location.href }, data: { entries: { mydb: { label: 'My DB', url: '/{id}.bcif', format: 'mmcif', binary: true } } } } }, ports);
}

```

## j.tsx

```tsx
import { useEffect, useRef } from 'react';
import { createRoot } from 'react-dom/client';
import { createStructViewerHost, type StructViewerHost } from '@molstar/struct-viewer/host';
import { DefaultStructViewerSpec, type RailTabPart, type StructViewContext } from '@molstar/struct-viewer';
import { reactView } from '@molstar/ui/react';
export function StructViewer(props: { pdb: string }) {
  const el = useRef<HTMLDivElement>(null);
  useEffect(() => {
    let gone = false; let host: StructViewerHost | undefined;
    const p = createStructViewerHost(el.current!, { loads: [{ kind: 'entry', source: 'pdb', ids: [props.pdb] }] });
    p.then((h) => { host = h; if (gone) void h.dispose(); });
    return () => { gone = true; void host?.dispose(); };
  }, [props.pdb]);
  return <div ref={el} style={{ position: 'relative', height: 500 }} />;
}
function Panel({ ctx }: { ctx: StructViewContext }) { return <p>{ctx.plugin.models.scene.roots.value.length} loaded</p>; }
export const MyTab: RailTabPart = { place: 'rail-tab', id: 'my.tab', title: 'Mine', icon: 'box', view: reactView(Panel, { createRoot }) } as RailTabPart;
export const spec = () => { const s = DefaultStructViewerSpec(); return { ...s, places: [...s.places, MyTab] }; };

```
