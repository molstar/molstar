/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The MolViewSpec example stories (`examples/mvs-stories`) offline, for the parity and click tests: each story's own
// `buildStory`, every structure it downloads read from one fixture (1CBS: a selector that names another entry's chain
// selects nothing, the same on both sides), on Struct*'s default spec and on a reference engine composed as Prism is
// (`DefaultPluginSpec` and the `MolViewSpec` behavior), each with a stand-in canvas whose props the runtime and the
// look read and write (no GL).

import { BehaviorSubject, State, Subject } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import type { Canvas3D, Canvas3DContext, Canvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import { Canvas3DParams } from '@molstar/graphics/canvas3d/canvas3d';
import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { MVSData } from '@molstar/mvs';
import { MolViewSpecBehavior } from '@molstar/mvs/behavior';
import { loadMVS } from '@molstar/mvs/load';
import { Stories } from '@molstar/mvs-stories-example/stories';
import { PluginContext } from '@molstar/plugin/context';
import { DefaultPluginSpec } from '@molstar/plugin/default-spec';
import type { CanvasHost } from '../../../engine/canvas-host.js';
import type { StructPluginInternals } from '../../../plugin.js';
import { DefaultStructPluginSpec } from '../../../spec-default.js';
import { fixtureAssets, testStructPlugin } from '../../../testing.js';

export type StoryId = (typeof Stories)[number]['id'];
export const StoryIds = Stories.map((s) => s.id);

const Fixture = '1cbs_full.bcif';
const Remote = /https:\/\/www\.ebi\.ac\.uk\/pdbe\/entry-files\/download\/[0-9a-z]+\.bcif/g;

/** A story's document as JSON, its structures read from the fixture. */
export function offlineStory(id: StoryId): string {
  const story = Stories.find((s) => s.id === id)!;
  return JSON.stringify(story.buildStory()).replace(Remote, `fixture:${Fixture}`);
}

/** Labels are drawn into a font atlas, which Node has no canvas for: a stand-in context that draws nothing. */
export function standInFonts(): () => void {
  const context = {
    measureText: () => ({ width: 8 }),
    clearRect() {},
    fillText() {},
    getImageData: (_x: number, _y: number, w: number, h: number) => ({ data: new Uint8ClampedArray(w * h * 4) }),
  };
  setCanvasModule({ createCanvas: () => ({ getContext: () => context }) } as never);
  return () => {
    setCanvasModule(undefined as never);
    clearFontAtlasCache();
  };
}

const isGroup = (v: unknown) => !!v && typeof v === 'object' && !Array.isArray(v) && !('name' in v);

/** A canvas without GL: its props as Canvas3D keeps them (a group merged by item), the rest does nothing. */
export function standInCanvas(): Canvas3D {
  const subject = () => new Subject<never>();
  const resize = { pipe: () => ({ subscribe: () => ({ unsubscribe() {} }) }) };
  let props = PD.getDefaultValues(Canvas3DParams) as Canvas3DProps;
  const noop = () => {};
  return {
    interaction: { click: subject(), drag: subject(), hover: subject() },
    input: { resize, keyDown: subject(), keyUp: subject() },
    xr: { isPresenting: new BehaviorSubject(false), requestFailed: subject() },
    contextChanged: subject(),
    outOfMemory: subject(),
    representationFailed: subject(),
    wake: subject(),
    didDraw: new BehaviorSubject(0),
    isIdle: true,
    camera: new Camera(),
    get props() {
      return props;
    },
    setProps(p: Partial<Canvas3DProps>) {
      const next: Record<string, unknown> = { ...props };
      for (const [k, v] of Object.entries(p)) {
        const now = (props as unknown as Record<string, unknown>)[k];
        next[k] = isGroup(v) && isGroup(now) ? { ...(now as object), ...(v as object) } : v;
      }
      props = next as unknown as Canvas3DProps;
    },
    add: noop,
    remove: noop,
    update: noop,
    commit: noop,
    tick: noop,
    mark: noop,
    precompile: noop,
    syncVisibility: noop,
    requestDraw: noop,
    requestCameraReset: noop,
    cancelAnimationFrame: noop,
    dispose: noop,
  } as unknown as Canvas3D;
}

const standInContext = () => ({ dispose() {}, setProps() {} }) as unknown as Canvas3DContext;

/** The stand-in canvas as a view's host. */
export function standInHost(): CanvasHost {
  return {
    kind: 'headless',
    size: new State<readonly [number, number]>([64, 64]).asReadonly,
    async create() {
      return { canvas3d: standInCanvas(), context: standInContext(), dispose() {} };
    },
  };
}

/** Struct*'s default spec with a stand-in view, the story loaded through `data.load-mvs` (its camera kept). */
export async function structOn(id: StoryId): Promise<StructPluginInternals> {
  const q = (await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    fixtures: [Fixture],
  })) as StructPluginInternals;
  // as a viewer does: the view attached, the load started at once
  await q.attachCanvas(standInHost());
  const r = await q.api.data.loadMvs({ data: offlineStory(id), camera: 'keep' });
  if (!r.ok) throw new Error(r.message);
  await q.settle();
  return q;
}

/** The reference: an engine composed as Prism is, a stand-in canvas, the story loaded by the runtime (camera kept). */
export async function referenceOn(id: StoryId): Promise<PluginContext> {
  const spec = DefaultPluginSpec();
  const ref = new PluginContext({
    ...spec,
    behaviors: [...(spec.behaviors ?? []), MolViewSpecBehavior],
    assetManager: fixtureAssets(Fixture),
  });
  await ref.init();
  ref.attachCanvas3d(standInCanvas(), standInContext());
  await loadMVS(ref, MVSData.fromMVSJ(offlineStory(id)), { keepCamera: true, doNotReportErrors: true });
  return ref;
}
