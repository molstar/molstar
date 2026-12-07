/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The MolViewSpec example stories (`examples/mvs-stories`) offline, for the parity and click tests: each story's own
// `buildStory`, every structure it downloads read from one fixture (1CBS: a selector that names another entry's chain
// selects nothing, the same on both sides), on Struct*'s default spec and on a reference engine
// (`DefaultPluginSpec` and the `MolViewSpec` behavior), each with the canvas tests' stand-in canvas, whose props the
// runtime and the look read and write (no GL).

import { DefaultCanvasEffects } from '@molstar/graphics/canvas3d/effects/default';
import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { MVSData } from '@molstar/mvs';
import { MolViewSpecBehavior } from '@molstar/mvs/behavior';
import { loadMVS } from '@molstar/mvs/load';
import { Stories } from '@molstar/mvs-stories-example/stories';
import { PluginContext } from '@molstar/plugin/context';
import { DefaultPluginSpec } from '@molstar/plugin/default-spec';
import type { StructPluginInternals } from '../../../plugin.js';
import { DefaultStructPluginSpec } from '../../../spec-default.js';
import { fixtureAssets, testStructPlugin } from '../../../testing.js';
import { standInCanvasHost } from '../../canvas/_test/stand-in.js';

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

/** Struct*'s default spec with a stand-in view, the story loaded through `data.load-mvs` (its camera kept). */
export async function structOn(id: StoryId): Promise<StructPluginInternals> {
  const q = (await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    fixtures: [Fixture],
  })) as StructPluginInternals;
  // as a viewer does: the view attached (its canvas listing the built-in effects, as the page's and the headless
  // hosts compose them), the load started at once
  await q.attachCanvas(standInCanvasHost(undefined, { effects: DefaultCanvasEffects }).host);
  const r = await q.api.data.loadMvs({ data: offlineStory(id), camera: 'keep' });
  if (!r.ok) throw new Error(r.message);
  await q.settle();
  return q;
}

/** The reference: the default engine with the MolViewSpec behavior, a stand-in canvas, the story loaded by the runtime (camera kept). */
export async function referenceOn(id: StoryId): Promise<PluginContext> {
  const spec = DefaultPluginSpec();
  const ref = new PluginContext({
    ...spec,
    behaviors: [...(spec.behaviors ?? []), MolViewSpecBehavior],
    assetManager: fixtureAssets(Fixture),
  });
  await ref.init();
  const standIn = standInCanvasHost();
  const { canvas3d, context } = await standIn.host.create();
  ref.attachCanvas3d(canvas3d, context);
  await loadMVS(ref, MVSData.fromMVSJ(offlineStory(id)), { keepCamera: true, doNotReportErrors: true });
  return ref;
}
