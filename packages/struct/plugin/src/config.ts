/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The plugin spec's configuration (plugin › Configuration): every `config.<area>.<item>`, its default here. Each area
// owns its part: its type joins `StructPluginConfig`'s intersection and its defaults `DefaultStructPluginConfig()`, at the
// area's merge (`SecurityConfig`, `PersistConfig`, …). A spec carries a patch, every item optional at any depth.

import { isProductionMode } from '@molstar/core/util/debug';
import { type PersistenceConfig, PersistenceConfigDefaults } from './persistence/stores.js';
import { type SecurityConfig, SecurityConfigDefaults } from './security/config.js';
import { DefaultSceneConfig, type SceneConfig } from './models/scene-config.js';
import { DefaultLookConfig, type LookConfig } from './models/look-config.js';
import { DefaultSelectionConfig, type SelectionConfig } from './selection/config.js';
import { type SessionConfig, SessionConfigDefaults } from './session/types.js';
import { type CanvasConfig, DefaultCanvasConfig } from './features/canvas/config.js';
import { type DataConfig, DataConfigDefaults } from './load/config.js';
import { type InteractionConfig, InteractionConfigDefaults } from './events/config.js';
import { type VolumeConfig, VolumeConfigDefaults } from './features/volume/config.js';
import { type ParticlesConfig, ParticlesConfigDefaults } from './features/particles/config.js';
import { type SequenceConfig, SequenceConfigDefaults } from './features/sequence/config.js';
import { type ClippingConfig, ClippingConfigDefaults } from './features/clipping/config.js';
import { type SuperpositionConfig, SuperpositionConfigDefaults } from './features/superposition/config.js';

/** A host's patch over the defaults: every item optional, at any depth; lists and functions replaced whole. */
export type ConfigPatch<T> = {
  [K in keyof T]?: T[K] extends readonly unknown[]
    ? T[K]
    : T[K] extends (...args: never[]) => unknown
      ? T[K]
      : T[K] extends object
        ? ConfigPatch<T[K]>
        : T[K];
};

/** The core's areas: settle, views, the engine, history, previews, keys, commands, behaviors, reporting. */
/** How much of the described pictures is held at once: how many, their files' bytes, their pixels once decoded. */
export interface DescribedImagesBound {
  readonly count: number;
  readonly bytes: number;
  readonly pixels: number;
}

export interface CoreConfig {
  settle: {
    /** 30,000; `Infinity` waits for ever. */
    timeoutMs: number;
    /** true: a settled view has drawn what it asked for. */
    frames: boolean;
    /** 4: how often the sources with no change signal are read again while something is pending. */
    pollMs: number;
    /** 1000 / 60: the frame a manual clock is stepped by when settle asks for a frame. */
    frameMs: number;
  };
  views: {
    /** 1: the engine has one Canvas3D. */
    max: number;
    /** 'main'. */
    defaultId: string;
  };
  history: {
    /** 10 steps keep their checkpoint; an older step is "Too old to undo" (EC-131). 0: no undo. */
    limit: number;
    /** 200 MB in all, estimated as retained heap (not JSON); past it the oldest checkpoints go, said once (EC-132). */
    maxCheckpointBytes: number;
    /** 500: an undo that takes longer is said; undo stays on. */
    applyBudgetMs: number;
  };
  preview: {
    /** 500,000: past it, no preview, only the result on release. */
    maxAtoms: number;
  };
  commands: {
    /** A `view`, `transient`, `read` or `output` run checked against what it changed (`struct.command.effect`). */
    checkEffects: boolean;
  };
  behaviors: {
    /** 8: a chain of behaviors' runs stops this deep from one occurrence (EC-387). */
    maxDepth: number;
  };
  settings: {
    /**
     * A host's values of the settings areas for this run, by area (`{ device: { pixelScale: 2 } }`: a link's
     * `?pixel-scale=`): over the person's kept values, under what the person sets in the run, never kept; checked as a
     * `settings.set` (an invalid one fails creation); an area the composition lacks is ignored. None by default.
     */
    overrides: Readonly<Record<string, Readonly<Record<string, unknown>>>>;
  };
  /** The descriptions' items (plugin › Markdown), whichever feature reads them. */
  markdown: {
    /** 32 MB: the largest audio a description's link plays, read whole through the policy (plugin › Models › Audio). */
    maxAudioBytes: number;
    /** 32 MB: the largest picture a description shows that is read through the policy (plugin › Session › Snapshots). */
    maxImageBytes: number;
    /**
     * 40,000,000: the most pixels of a picture a description shows, by its file's own word (four bytes each once decoded:
     * a file of 27 kB can be a gigabyte).
     */
    maxImagePixels: number;
    /** What a description's pictures take together, a text (freed with it) and all texts shown at once. */
    images: {
      /** 100 pictures, 128 MB, 200,000,000 pixels. */
      perText: DescribedImagesBound;
      /** 300 pictures, 256 MB, 400,000,000 pixels. */
      perPage: DescribedImagesBound;
    };
  };
  reporting: {
    tasks: {
      /** 500. */
      showAfterMs: number;
    };
    log: {
      /** 1,000 entries. */
      max: number;
      /** false. */
      debug: boolean;
      /** 'per-run'. */
      mergeRepeats: 'per-run' | 'off';
    };
  };
}

/**
 * The extensions' areas (plugin › Configuration, Extensions' areas): an extension adds its own by `declare module` on
 * this interface, every item optional, its defaults its own (read where used); a host patches it as any area.
 */
export interface ExtensionConfigs {}

/** Every `config.<area>.<item>`: the areas' parts (`CoreConfig & SecurityConfig & …`), and the extensions' (optional). */
export type StructPluginConfig = CoreConfig &
  Partial<ExtensionConfigs> &
  SecurityConfig &
  PersistenceConfig &
  SceneConfig &
  SelectionConfig &
  SessionConfig &
  LookConfig &
  CanvasConfig &
  DataConfig &
  InteractionConfig &
  VolumeConfig &
  ParticlesConfig &
  SequenceConfig &
  ClippingConfig &
  SuperpositionConfig;

/** What a spec carries: a patch over `DefaultStructPluginConfig()`. */
export type StructPluginConfigPatch = ConfigPatch<StructPluginConfig>;

export function CoreConfigDefaults(): CoreConfig {
  return {
    settle: { timeoutMs: 30_000, frames: true, pollMs: 4, frameMs: 1000 / 60 },
    views: { max: 1, defaultId: 'main' },
    history: { limit: 10, maxCheckpointBytes: 200_000_000, applyBudgetMs: 500 },
    preview: { maxAtoms: 500_000 },
    commands: { checkEffects: !isProductionMode },
    behaviors: { maxDepth: 8 },
    settings: { overrides: {} },
    markdown: {
      maxAudioBytes: 32 * 1024 * 1024,
      maxImageBytes: 32 * 1024 * 1024,
      maxImagePixels: 40_000_000,
      images: {
        perText: { count: 100, bytes: 128 * 1024 * 1024, pixels: 200_000_000 },
        perPage: { count: 300, bytes: 256 * 1024 * 1024, pixels: 400_000_000 },
      },
    },
    reporting: {
      tasks: { showAfterMs: 500 },
      log: { max: 1000, debug: false, mergeRepeats: 'per-run' },
    },
  };
}

/** Every item at its default, a fresh value a host edits. */
export function DefaultStructPluginConfig(): StructPluginConfig {
  const selection = DefaultSelectionConfig();
  const interaction = InteractionConfigDefaults();
  const data = DataConfigDefaults();
  const volume = VolumeConfigDefaults();
  return {
    ...CoreConfigDefaults(),
    ...SecurityConfigDefaults(),
    ...PersistenceConfigDefaults(),
    ...DefaultSceneConfig(),
    ...selection,
    ...SessionConfigDefaults(),
    ...DefaultLookConfig(),
    ...DefaultCanvasConfig(),
    ...data,
    // `config.data`: the loads' items and the volumes' (`config.data.volume`), one area
    data: { ...data.data, ...volume.data },
    volume: volume.volume,
    ...ParticlesConfigDefaults(),
    ...SequenceConfigDefaults(),
    ...ClippingConfigDefaults(),
    ...SuperpositionConfigDefaults(),
    // `config.interaction`: the selection's items (click mode, select granularity) and the interaction's, one area
    events: interaction.events,
    interaction: {
      ...selection.interaction,
      ...interaction.interaction,
      granularity: { ...selection.interaction.granularity, ...interaction.interaction.granularity },
    },
  };
}

const isPlain = (v: unknown): v is Record<string, unknown> =>
  typeof v === 'object' && v !== null && !Array.isArray(v) && Object.getPrototypeOf(v) === Object.prototype;

/** `base` with `patch` over it, by item at any depth; lists, functions and `undefined` items as given or kept. */
export function applyConfigPatch<T extends object>(base: T, patch: ConfigPatch<T> | undefined): T {
  if (!patch) return base;
  const out: Record<string, unknown> = { ...(base as Record<string, unknown>) };
  for (const [key, value] of Object.entries(patch)) {
    if (value === undefined) continue;
    const inner = out[key];
    out[key] = isPlain(value) && isPlain(inner) ? applyConfigPatch(inner, value as ConfigPatch<object>) : value;
  }
  return out as T;
}
