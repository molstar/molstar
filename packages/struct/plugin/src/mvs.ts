/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/struct-plugin/mvs`: MolViewSpec as a page's scene (plugin › Loading › A scene in a page), a few lines over
// `data.load-mvs` with a `document`. Its runtime and its schemas load with the first scene.

import type { MVSData } from '@molstar/mvs';
import { type StructResult, unrecorded } from './commands/types.js';
import { Canvas } from './features/canvas/index.js';
import { SceneCanvasParts } from './features/canvas/parts/scene.js';
import { Focus } from './features/focus/index.js';
import { Hover } from './features/hover/index.js';
import { Mvs } from './features/mvs/index.js';
import { Selection } from './features/selection/index.js';
import { Snapshots } from './features/snapshots/index.js';
import type { LoadMvsArgs, LoadMvsResult } from './load/types.js';
import { MinimalStructPluginSpec } from './spec-minimal.js';
import type { StructPluginSpec } from './spec.js';
import type { Scene, SceneHost, SceneSpec, ViewIssue, ViewResult } from './scene-spec.js';

// here, not in `/extension`: a mount takes it at its start, and that entry brings much more with it
export { drawnFrame, holdFrames } from './engine/hold-frames.js';
export type {
  ReadAs,
  Scene,
  SceneHost,
  SceneSpec,
  ShowWhen,
  Tooltip,
  TooltipEvent,
  ViewIssue,
  ViewResult,
} from './scene-spec.js';

/** What any scene in a page is made of: the minimal plugin with every canvas part, and a pointer's acts. */
export function ScenePluginSpec(): StructPluginSpec {
  const canvas = Canvas.with({ parts: SceneCanvasParts });
  const minimal = MinimalStructPluginSpec().features.map((f) => (f.id === canvas.id ? canvas : f));
  return { features: [...minimal, Selection, Focus, Hover] };
}

/** What a scene written as MolViewSpec is loaded with, for a further `SceneSpec` that writes one. */
export const MvsFeatures: StructPluginSpec['features'] = [Snapshots, Mvs];

const Source = Symbol.for('molstar.mvs-source');

/** A document by its address, or its bytes (`.mvsj` text, `.mvsx`). */
export interface MvsSource {
  readonly [Source]: { readonly url: string } | { readonly data: string | Uint8Array };
}

/** The builder (`createMVSBuilder()`), told by what it answers to. */
interface Builder {
  getState(): MVSData;
}

export type MvsScene = MVSData | Builder | MvsSource | `${string}.mvsj` | `${string}.mvsx` | (string & {});

/** A document that a value alone does not say: an address with no ending, a file's bytes. */
export const mvs = (from: { readonly url: string } | { readonly data: string | Uint8Array }): MvsSource => ({
  [Source]: from,
});

const isObject = (v: unknown): v is Record<PropertyKey, unknown> => typeof v === 'object' && v !== null;
const isBuilder = (v: unknown): v is Builder => isObject(v) && typeof v.getState === 'function' && 'download' in v;
const isAddress = (v: unknown): v is string => typeof v === 'string' && /\.mvs[jx](?:[?#]|$)/i.test(v);

/** The name its cells have in the scene (`mvsDocumentPrefix`). */
const Document = 'page';

/** The command's source of a scene, read now: what the page changes in it later is another update. */
function sourceOf(scene: MvsScene): Pick<LoadMvsArgs, 'url' | 'data'> {
  if (typeof scene === 'string') return { url: scene };
  if (Source in scene) return scene[Source];
  const data = isBuilder(scene) ? scene.getState() : (scene as MVSData);
  // when it was written is no difference: a page that builds it at each render says the same scene
  const metadata = { ...data.metadata, timestamp: '' };
  return { data: JSON.stringify({ ...data, metadata }) };
}

export const MolViewSpec: SceneSpec<MvsScene> = {
  id: 'mvs',
  is: (v): v is MvsScene =>
    isAddress(v) ||
    (isObject(v) &&
      (Source in v || isBuilder(v) || (isObject(v.root) && v.root.kind === 'root') || Array.isArray(v.snapshots))),
  example: "a MolViewSpec document: createMVSBuilder()'s, its JSON, 'scene.mvsj' or mvs({ url })",
  areas: async () => (await import('@molstar/mvs/nodes-in-words')).nodesInWords(),
  open(host: SceneHost): Scene<MvsScene> {
    return {
      async show(values, { retry, readAs }) {
        let source: ReturnType<typeof sourceOf>;
        try {
          source = sourceOf(values[0]);
        } catch (e) {
          return {
            ok: false,
            issues: [{ code: 'struct.mvs.invalid', message: `Not a MolViewSpec: ${(e as Error).message}` }],
          };
        }
        const plugin = await host.plugin({ features: MvsFeatures });
        const args = {
          ...source,
          document: Document,
          // (a builder's is this page's; an address, a file or its JSON may be a published one, as it was made)
          ...(isBuilder(values[0]) ? { structuresApart: true } : {}),
          ...(readAs ? { readAs } : {}),
          ...(retry ? { retry } : {}),
        } as LoadMvsArgs;
        // no step: the mount says it again after a person's undo and redo
        return resultOf(await plugin.commands.run('data.load-mvs', args, unrecorded({ origin: host.origin })));
      },
    };
  },
};

const StoryCode = 'struct.mvs.document-story';
/** A story is not a page's scene: how to show it, or one of its scenes. */
function storyIssue(count: number | undefined): ViewIssue {
  const code = StoryCode;
  const first = '{ root: story.snapshots[0].root, metadata: story.metadata }';
  if (count === 1)
    return { code, message: 'This is a story, if of one scene, and a mount shows a scene', hint: `Show it: ${first}` };
  return {
    code,
    message: `This is a story of ${count ?? 'several'} scenes, and a mount shows one`,
    hint: `One of them: ${first}. All: 'data.load-mvs' on \`await view.plugin\`, the steps' bar over it \`@molstar/struct-viewer/story\`'s; or a viewer (\`@molstar/struct-viewer\`)`,
  };
}

/** The issues that say that something of the scene is not there as said; the others are beside a whole picture. */
const Failures: ReadonlySet<string> = new Set(['struct.mvs.node-failed', 'struct.mvs.selector-field']);

function resultOf(r: StructResult<LoadMvsResult>): ViewResult {
  if (!r.ok) {
    const code = r.detail?.code ?? 'struct.data.load-failed';
    if (code === StoryCode)
      return { ok: false, issues: [storyIssue((r.detail?.data as { count?: number } | undefined)?.count)] };
    return { ok: false, issues: [{ code, message: r.message, ...(r.hint ? { hint: r.hint } : {}) }] };
  }
  if (r.value?.overtaken) return { ok: true, issues: [], overtaken: true };
  const issues = (r.value?.issues ?? []).map(({ code, message, hint }) => ({
    code,
    message,
    ...(hint ? { hint } : {}),
    ...(Failures.has(code) ? {} : { isHint: true as const }),
  }));
  return { ok: !issues.some((i) => !i.isHint), issues };
}
