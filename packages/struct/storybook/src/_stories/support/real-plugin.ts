/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The real Struct* plugin in a story, beside its headless twin: `createStructPlugin` over the default spec with the
// story's ports: a fixture asset manager over the repository's files (`data/examples`, served with the Storybook), a
// DOM canvas attached to the stage, a clock on animation frames, an `HTMLAudioElement` media port. The same surface the
// fake plugin gives the mocks where the plugin has it (`surface`), and the members it lacks listed in `FakePluginGaps`.
// The twin runs `createRealPlugin` headless: the same composition, its ports the tests' (`testStructPlugin`'s fixture
// assets, a manual clock, no stage, no media). The DOM ports are the viewer's (slice 2): until it lands, the canvas
// host and the media port are made here.

import { State, type ReadonlyState } from '@molstar/core/reactive';
import { Asset, type AssetManager, DefaultAssetManager } from '@molstar/core/util/assets';
import { Task } from '@molstar/core/task';
import type { DataType } from '@molstar/core/util/data-source';
import { Canvas3D, Canvas3DContext } from '@molstar/graphics/canvas3d/canvas3d';
import { resizeCanvas } from '@molstar/graphics/canvas3d/util';
import { getDefaultGraphicsBackends } from '@molstar/graphics/gl/backends/default';
import {
  createStructPlugin,
  DefaultStructPluginSpec,
  type StructPlugin,
  type StructPluginConfigPatch,
  type StructPluginSpec,
  type StructView,
} from '@molstar/struct-plugin';
import type { CanvasHost } from '@molstar/struct-plugin/engine/canvas-host';
import { readLink } from '@molstar/struct-plugin/features/snapshots/index';
import type { AssetManagerProvider, StructClock, StructMediaPort } from '@molstar/struct-plugin/engine/ports';
import { type StructSecurityPolicy, testSecurityDefaults } from '@molstar/struct-plugin/security/policy';

// --- The fixture set (the repository's files) ---

/**
 * The files the stories and mocks show, from `data/examples`: 1CBS (the mocks' structure, mmCIF and BinaryCIF), crambin,
 * the p53-DNA complex (several chains, nucleic acids) and gramicidin (a short peptide with D-residues) and a tiny CCP4 map.
 */
export const FixtureNames = [
  '1cbs_full.bcif',
  '1cbs_updated.cif',
  '1crn.cif',
  '1tup.bcif',
  '1grm_updated.cif',
  'volume-blob.ccp4',
] as const;
export type FixtureName = (typeof FixtureNames)[number];

/** What each shows (the story's own words). */
export const FixtureNotes: Readonly<Record<FixtureName, string>> = {
  '1cbs_full.bcif': '1CBS as BinaryCIF: protein, retinoic acid, waters',
  '1cbs_updated.cif': '1CBS as mmCIF',
  '1crn.cif': '1CRN: crambin',
  '1tup.bcif': '1TUP: the p53 core domain bound to DNA (BinaryCIF)',
  '1grm_updated.cif': '1GRM: gramicidin',
  'volume-blob.ccp4': "A 9 x 9 x 9 Gaussian blob (CCP4): the volume mocks' map",
};

/** Where the Storybook serves a fixture (a Vite `import.meta.url`: the file's own URL in the dev server). */
export function fixtureUrl(name: FixtureName): string {
  return new URL(`../../../../../../data/examples/${name}`, import.meta.url).href;
}

const isFixture = (name: string): name is FixtureName => (FixtureNames as readonly string[]).includes(name);

/** `fixture:<name>`: the location the story names; the manager below maps it to where the Storybook serves it. */
export const fixtureLocation = (name: FixtureName) => `fixture:${name}`;

/**
 * The browser's fixture assets: a `fixture:<name>` location is read from where the Storybook serves the file; any other
 * location goes on as it is (the read policy, wrapped around this manager, judged it first).
 */
export class ServedFixtureAssets extends DefaultAssetManager {
  override resolve<T extends DataType>(
    asset: Asset,
    type: T,
    options?: boolean | AssetManager.ResolveOptions,
  ): Task<Asset.Wrapper<T>> {
    if (Asset.isUrl(asset) && asset.url.startsWith('fixture:')) {
      const name = asset.url.slice('fixture:'.length);
      if (isFixture(name)) return super.resolve(Asset.Url(fixtureUrl(name)), type, options);
      // the read policy lets any `fixture:` location by (it names no host): only the set above is read, never a path
      return Task.create(`Read ${asset.url}`, async () => {
        throw new Error(`Not a fixture: ${asset.url}`);
      });
    }
    return super.resolve(asset, type, options);
  }
}

/** The browser's assets port: fixtures served, and the network only where the read policy lets it. */
export const servedAssets: AssetManagerProvider = () => ({ manager: new ServedFixtureAssets() });

// --- The ports ---

/** A clock on animation frames (the DOM clock port). */
export const frameClock: StructClock = {
  now: () => performance.now(),
  requestFrame(fn) {
    const id = requestAnimationFrame(fn);
    return () => cancelAnimationFrame(id);
  },
};

/**
 * A canvas host on a DOM element: a canvas filling `container`, the graphics context made on the first of the default
 * backends, resized with the container.
 */
export function domCanvasHost(container: HTMLElement): CanvasHost {
  const size = new State<readonly [number, number]>([container.clientWidth, container.clientHeight]);
  return {
    kind: 'dom',
    size: size.asReadonly,
    async create() {
      const canvas = document.createElement('canvas');
      canvas.style.cssText = 'position: absolute; inset: 0; width: 100%; height: 100%; display: block;';
      container.append(canvas);
      let canvas3d: Canvas3D | undefined;
      const resize = () => {
        if (!canvas3d) return;
        resizeCanvas(canvas, container, context.pixelScale);
        context.syncPixelScale();
        size.set([container.clientWidth, container.clientHeight]);
        canvas3d.requestResize();
      };
      let context: Canvas3DContext;
      try {
        // The context's own manager reads only the graphics layer's internal files (its shaders and lookup data), never a
        // location a story or a file names: those go through the plugin's assets port and its read policy.
        context = await Canvas3DContext.create(
          canvas,
          new DefaultAssetManager(),
          getDefaultGraphicsBackends(),
          { handleResize: resize },
          {},
        );
      } catch (e) {
        canvas.remove();
        throw e;
      }
      canvas3d = Canvas3D.create(context);
      const observer = new ResizeObserver(resize);
      observer.observe(container);
      // A change of the device pixel ratio (a window moved to another screen, the page zoomed) resizes nothing in the
      // container: a media query on the current ratio fires once when it changes, then is made again for the new one.
      let ratio: MediaQueryList | undefined;
      const onRatio = () => {
        ratio?.removeEventListener('change', onRatio);
        resize();
        listenRatio();
      };
      const listenRatio = () => {
        ratio = window.matchMedia(`(resolution: ${window.devicePixelRatio}dppx)`);
        ratio.addEventListener('change', onRatio);
      };
      listenRatio();
      resize();
      return {
        canvas3d,
        context,
        dispose() {
          observer.disconnect();
          ratio?.removeEventListener('change', onRatio);
          canvas3d?.dispose();
          context.dispose();
          canvas.remove();
        },
      };
    },
  };
}

/**
 * The media port on the DOM: each source an `HTMLAudioElement` on a Blob URL of the bytes the plugin read through its
 * policy, its time, length, end and errors reported as they change; disposed with its URL revoked.
 */
export function domMediaPort(): StructMediaPort {
  return {
    open(source) {
      const blob = new Blob([source.bytes as Uint8Array<ArrayBuffer>], source.type ? { type: source.type } : {});
      const url = URL.createObjectURL(blob);
      const el = document.createElement('audio');
      el.preload = 'auto';
      el.src = url;
      const listeners = new Set<Parameters<ReturnType<StructMediaPort['open']>['onState']>[0]>();
      const emit = (error?: string) => {
        const state = {
          time: el.currentTime,
          duration: Number.isFinite(el.duration) ? el.duration : 0,
          ended: el.ended,
          ...(error !== undefined ? { error } : {}),
        };
        for (const l of listeners) l(state);
      };
      const onChange = () => emit();
      const onError = () => emit(el.error?.message || 'The audio could not be decoded');
      const events = ['timeupdate', 'durationchange', 'loadedmetadata', 'ended'] as const;
      for (const e of events) el.addEventListener(e, onChange);
      el.addEventListener('error', onError);
      return {
        play: () => el.play(),
        pause: () => el.pause(),
        seek: (time) => {
          el.currentTime = time;
        },
        onState(listener) {
          listeners.add(listener);
          return () => listeners.delete(listener);
        },
        dispose() {
          listeners.clear();
          for (const e of events) el.removeEventListener(e, onChange);
          el.removeEventListener('error', onError);
          el.pause();
          el.removeAttribute('src');
          el.load();
          URL.revokeObjectURL(url);
        },
      };
    },
  };
}

// --- The read policy ---

/**
 * The stories' read policy (`config.security`), the same for every origin (the host's own loads and what a MolViewSpec
 * file names): the schemes `fixture:`, `https:` and `data:` only, `https:` of the listed hosts only, redirects refused
 * (as the tests' defaults: a listed host redirecting elsewhere is not followed). `data:` for a story's inline audio (the
 * Audio story's narration), within the policy's `dataUrlMaxBytes`; no `blob:`. The one place the Storybook reaches the
 * network is the MolViewSpec stories (their hosts listed with them).
 */
export function storyPolicyDefaults(hosts: readonly string[] = []) {
  const base = testSecurityDefaults({ hosts });
  return Object.fromEntries(
    Object.entries(base).map(([origin, p]) => [
      origin,
      { ...p, schemes: ['https:', 'fixture:', 'data:'], redirect: 'error' } satisfies StructSecurityPolicy,
    ]),
  ) as unknown as typeof base;
}

export function storySecurity(hosts: readonly string[] = []): StructPluginConfigPatch {
  return { security: { host: 'embedded', embedded: storyPolicyDefaults(hosts) } };
}

// --- The plugin ---

export interface RealPluginOptions {
  /** The stage the canvas fills; none: no view (the headless twin). */
  readonly stage?: HTMLElement;
  /** The hosts the plugin may read over the network (the MolViewSpec stories'); none: fixtures only. */
  readonly hosts?: readonly string[];
  /** The ports a twin swaps: the tests' fixture assets and manual clock. */
  readonly assets?: AssetManagerProvider;
  readonly clock?: StructClock;
  /** The media port; default: the DOM's with a stage, none without (the twin: `audio.*` unsupported). */
  readonly media?: StructMediaPort;
  /** Edits the default spec (a story that leaves a feature out). */
  readonly spec?: (base: StructPluginSpec) => StructPluginSpec;
}

/** One command run, as `plugin.events.command` reported it. */
export interface RealRun {
  readonly seq: number;
  readonly id: string;
  readonly args: unknown;
  readonly origin: string;
  readonly ok: boolean;
  /** `ok`, or the failure's code and message. */
  readonly summary: string;
}

/**
 * The fake plugin's surface where the real one has it: `commands.run` (async: a `RunOutcome`, never a throw),
 * `commands.has`, and `runs` (every run, newest last, from `plugin.events.command`). The other members are in
 * `FakePluginGaps`.
 */
export interface RealSurface {
  readonly commands: {
    run(id: string, args?: object, origin?: 'person' | 'host'): ReturnType<StructPlugin['commands']['run']>;
    has(id: string): boolean;
  };
  readonly runs: ReadonlyState<readonly RealRun[]>;
}

/** `plugin.commands.run` by an id a story holds as text (the typed table is for the ids it knows). */
interface UntypedRun {
  run(id: string, args: object, options: { origin: 'person' | 'host' }): ReturnType<StructPlugin['commands']['run']>;
}

export interface RealPlugin {
  readonly plugin: StructPlugin;
  readonly surface: RealSurface;
  /** The attached view (none without a stage). */
  readonly view: StructView | undefined;
  /** Loads a fixture as a structure (`data.load-url` on `fixture:<name>`, origin `host`). */
  loadFixture(name: FixtureName): Promise<{ ok: boolean; message?: string }>;
  dispose(): Promise<void>;
}

const MaxRuns = 100;

export async function createRealPlugin(options: RealPluginOptions = {}): Promise<RealPlugin> {
  const base = DefaultStructPluginSpec();
  const spec: StructPluginSpec = {
    ...(options.spec ? options.spec(base) : base),
    config: storySecurity(options.hosts),
  };
  const plugin = await createStructPlugin(spec, {
    assets: options.assets ?? servedAssets,
    clock: options.clock ?? frameClock,
    ...(options.media || options.stage ? { media: options.media ?? domMediaPort() } : {}),
  });
  const runs = new State<readonly RealRun[]>([]);
  let seq = 0;
  const heard = plugin.events.command.subscribe((e) => {
    const r = e.result;
    runs.set(
      [
        ...runs.value,
        {
          seq: ++seq,
          id: e.id,
          args: e.args,
          origin: e.origin,
          ok: r.ok,
          summary: r.ok ? 'ok' : `${r.code}: ${r.message}`,
        },
      ].slice(-MaxRuns),
    );
  });
  let view: StructView | undefined;
  try {
    if (options.stage) view = await plugin.attachCanvas(domCanvasHost(options.stage));
  } catch (e) {
    heard.unsubscribe();
    await plugin.dispose();
    throw e;
  }
  const surface: RealSurface = {
    commands: {
      run: (id, args = {}, origin = 'person') => (plugin.commands as unknown as UntypedRun).run(id, args, { origin }),
      has: (id) => plugin.commands.get(id) !== undefined,
    },
    runs: runs.asReadonly,
  };
  return {
    plugin,
    surface,
    view,
    loadFixture: async (name) => {
      const r = await plugin.api.data.loadUrl({ url: fixtureLocation(name) }, { origin: 'host' });
      return r.ok ? { ok: true } : { ok: false, message: r.message };
    },
    async dispose() {
      heard.unsubscribe();
      await plugin.dispose();
    },
  };
}

// --- A step's links ---

/** What following a link of a step's markdown did. */
export type FollowedLink =
  | { readonly kind: 'step' | 'command'; readonly ran: readonly string[] }
  | { readonly kind: 'web' | 'none' }
  | { readonly kind: 'blocked'; readonly reason: string };

/**
 * A step's link followed, as the viewer's markdown host will (slice 2): read by the plugin's `readLink` (its link table
 * and the `safe` rule, `config.security.linkCommands`), `#key` a step, `!…` its click commands, run with origin `link`.
 * Hover (a link's enter and leave) waits for that host: the markdown component reports clicks only.
 */
export async function followLink(plugin: StructPlugin, href: string): Promise<FollowedLink> {
  const read = readLink(href, { commands: plugin.commands, linkCommands: plugin.config.security.linkCommands });
  const run = (id: string, args: object) =>
    (plugin.commands as unknown as UntypedLinkRun).run(id, args, { origin: 'link' });
  if (read.kind === 'snapshot') {
    await run('snapshot.apply', { key: read.key });
    return { kind: 'step', ran: ['snapshot.apply'] };
  }
  if (read.kind === 'command') {
    const ran: string[] = [];
    for (const c of read.events.click ?? []) {
      await run(c.id, c.args);
      ran.push(c.id);
    }
    return { kind: 'command', ran };
  }
  if (read.kind === 'blocked') return { kind: 'blocked', reason: read.reason };
  return { kind: read.kind === 'web' ? 'web' : 'none' };
}

/** `plugin.commands.run` by an id a link names, as origin `link`. */
interface UntypedLinkRun {
  run(id: string, args: object, options: { origin: 'link' }): ReturnType<StructPlugin['commands']['run']>;
}

// --- The gaps ---

/** What a fake-plugin member needs that the real plugin does not give as it is (a drift note each, in the lane's report). */
export interface Gap {
  readonly member: string;
  readonly gap: string;
}

/**
 * Every member of `FakeStructPlugin` the real plugin lacks or gives differently (item 3), found by `real-plugin.test.ts`
 * against both objects: a member that appears there and not here fails the test, so the list stays true.
 */
export const FakePluginGaps: readonly Gap[] = [
  {
    member: 'commands.run',
    gap: 'the real run is async and returns a `RunOutcome` (`ok`, `value`, `code`, `message`), not a sync `CommandResult` (`changed`, `class`); the surface adapts the call, not the result.',
  },
  {
    member: 'models.scene',
    gap: "the real scene is a `SceneModel` of keyed states (`roots`, `node(id)`, `children(id, group)`), not one list of nodes; its nodes have no `facts`, `repr`, `target` or `lazy` (facts are `facts(id)`, the rest the kinds' own).",
  },
  {
    member: 'children(id), node(id)',
    gap: "the fake plugin's helpers read its list; the real ones are `models.scene.children(id)` and `.node(id)`, each a state.",
  },
  {
    member: 'models.selection (+ history)',
    gap: "the real selection model is the plugin's (`StructSelectionModel`: entries, named selections), not a `SelectionSummary` with a label and a history list.",
  },
  {
    member: 'models.focus, models.hover',
    gap: 'the real models are `StructFocusModel` and `StructHoverModel` (per surface and view), not one target / one label.',
  },
  {
    member: 'models.picked',
    gap: "not a plugin model (the default UI's view state): a story that picks keeps it itself.",
  },
  {
    member: 'models.runs',
    gap: 'not a model: the surface keeps it from `plugin.events.command` (a bounded list, oldest dropped).',
  },
  {
    member: 'commands: scene.pick',
    gap: "the real one picks what is under a point or a ray (`{ point | ray, granularity? }` → a target and its label); the fake's `{ node }` is the default UI's picked row, its view state.",
  },
  {
    member: "commands: the fake's arguments",
    gap: 'the nine ids the real plugin has take other arguments: `representation.update` `{ ref, path, value }` (not `{ node, params }`), `representation.set` `{ target, type, params }`, `representation.color-by` `{ target, theme }`, `selection.set` and `focus.set` a `TargetInput` (not a `SelectionSummary`), `hover.set` `{ target, surface }`, `snapshot.apply`/`retake`/`remove` a `key` (not an `id`), `snapshot.move` `{ key, to }` (not `{ id, index }`).',
  },
];
