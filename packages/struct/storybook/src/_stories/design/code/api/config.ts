/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The plugin spec's configuration: every `config.<area>.<item>` row of the drafts' Configuration tables, its default in
// the doc comment. Follows the drafts' tables: the plugin-context design, the commands design, the composition design, the events design,
// the interaction design, the selection design, the scene-model design, the themes design, the presets design, the session design, the formats design, the canvas design,
// the reporting design, the security design, the persistence design, the markdown design, the views design (its `config.*` rows), the ux-principles design.

import type { HostSecurityDefaults } from './security.js';
import type { Granularity, QueryLanguage } from './target.js';

type ColorValue = string | number;

/** A host's patch over the defaults: every item optional, at any depth. */
export type ConfigPatch<T> = {
  [K in keyof T]?: T[K] extends readonly unknown[]
    ? T[K]
    : T[K] extends (...args: never[]) => unknown
      ? T[K]
      : T[K] extends object
        ? ConfigPatch<T[K]>
        : T[K];
};

/** The gesture bindings: `<surface>.<gesture>[+<modifiers>][@<mode>]` → a command id, `null` to do nothing. */
export type Bindings = Readonly<Record<string, string | null>>;

export interface StructPluginConfig {
  settle: {
    /** 30,000; `Infinity` waits for ever. */
    timeoutMs: number;
    /** true: a settled view has drawn what it asked for. */
    frames: boolean;
  };
  views: {
    /** 1: the engine has one Canvas3D. */
    max: number;
    /** 'main'. */
    defaultId: string;
  };
  engine: {
    /** The dynamic behaviors the spec's features list. Alternative: the engine's default behaviors. */
    behaviors: 'features' | 'engine-defaults';
  };
  history: {
    /** 10 steps (confirmed by slice 0's measurement): binds before the bytes do. */
    limit: number;
    /** 200 MB in all, counted as retained heap (not JSON). */
    maxCheckpointBytes: number;
    /** 500: a step that takes longer is said, undo stays on. */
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
  /** The host's key layer over the commands' defaults; `null` removes a key. Default none. */
  keybindings: Readonly<Record<string, string | readonly string[] | null>>;
  /** The interaction matrix (the ux-principles design), keyed by surface, gesture, modifiers and click mode. */
  bindings: Bindings;
  events: {
    /** 'immediate': each click runs at once, then the double. */
    doubleClick: 'immediate' | 'wait';
    /** 'sync', after the plugin's own reaction (a shape, not a choice). */
    delivery: 'sync';
    /** true: one hover event per frame from the canvas. */
    hoverPerFrame: boolean;
    /** 'observed': driven only while observed. */
    frame: 'observed' | 'always';
  };
  targets: {
    /** 'auth'. */
    numbering: 'auth' | 'label';
    /** MolScript; PyMOL, VMD, Jmol in the default composition. */
    languages: readonly QueryLanguage[];
    /** 'pymol' (default composition), 'molscript' (minimal). */
    defaultLanguage: QueryLanguage;
    /** 'ask': a row per structure in the completion; at run time `invalid` on `target`, naming them. */
    ambiguous: 'ask' | 'all';
    cache: {
      /** 256 resolved targets. */
      size: number;
    };
  };
  selection: {
    /** 10; 0 turns it off. */
    historySize: number;
    additions: {
      /** 64. */
      limit: number;
    };
    saveNamed: {
      /** 'replace' (undoable). */
      onExisting: 'replace' | 'suffix';
    };
    /** 'additions': atoms in the order added. */
    measureFrom: 'additions' | 'additions-or-range';
  };
  focus: {
    history: {
      /** 10. */
      limit: number;
    };
    /** 5 Å. */
    radius: number;
    /** true. */
    frame: boolean;
  };
  interaction: {
    /** 'interact': a click focuses. */
    clickMode: 'interact' | 'select';
    /** ['interact', 'select']. */
    modes: readonly ('interact' | 'select')[];
    /** All residue, measure element. */
    granularity: {
      hover: Granularity;
      select: Granularity;
      measure: Granularity;
      focus: Granularity;
      lasso: Granularity;
    };
    /** 1 per view. */
    pickPerFrame: number;
    labels: {
      /** 6. */
      maxLines: number;
      /** 0 for the core's lines, 120 for extensions'. */
      delayMs: { core: number; extensions: number };
      /** 2 per provider. */
      budgetMs: number;
      /** Each provider's own; per id. */
      priority: Readonly<Record<string, number>>;
      /** `text`, `html`, `markdown`; a line in a format left out is shown as its text. */
      formats: readonly ('text' | 'html' | 'markdown')[];
    };
    /** By channel name: the theme's highlight colors; hover over preview over search over marks. */
    channels: Readonly<Record<string, { color?: ColorValue; priority?: number }>>;
    marks: {
      /** The theme's two mark tones. */
      tones: readonly [primary: ColorValue, secondary: ColorValue] | 'theme';
    };
    touch: {
      /** 400. */
      holdMs: number;
      /** 'hold': a press and hold shows the label. */
      hover: 'hold' | 'off';
    };
    plot: {
      /** 'select': a click on a cell selects the pair, with Restore. */
      click: 'select' | 'mark';
    };
  };
  scene: {
    current: {
      /** named, focused, selection's, every visible. */
      rule: readonly ('named' | 'focused' | 'selection' | 'visible')[];
    };
    facts: {
      /** true. */
      lazy: boolean;
    };
    /** true (coalesced per gesture). */
    visibilityUndoable: boolean;
    switch: {
      /** 'clear'. */
      focus: 'clear' | 'reresolve';
      /** 'keep' (says "empty"). */
      emptyComponents: 'keep' | 'remove';
    };
  };
  component: {
    fromSelection: {
      /** 1,000 ranges; past it, the atoms. */
      maxRanges: number;
    };
    /** false. */
    reresolveOnFrame: boolean;
  };
  properties: {
    /** None: attach when something needs them. */
    autoAttach: readonly string[];
  };
  themes: {
    palette: {
      /** 'default' (Mol* v6's). */
      default: PaletteName;
      /** 'standard': sessions without a palette keep their colors. */
      legacy: PaletteName;
    };
    swatches: {
      /** White, light grey, grey, dark grey, black. */
      extra: readonly ColorValue[];
    };
    preview: {
      /** 512. */
      maxElements: number;
      /** 4 ms a frame. */
      budgetMs: number;
      /** 256. */
      cacheSize: number;
    };
    layers: {
      /** 64 (a warning, not a refusal). */
      maxPerStructure: number;
      /** 'replace': a second color on the same atoms recolors. */
      samePlace: 'replace' | 'stack';
    };
    /** 'listed' (under "Applies to some", marked). */
    someApplicable: 'listed' | 'hidden';
  };
  presets: {
    /** 'auto'; per load (`preset`). */
    defaultRepresentation: string;
    /** 'default' (first assembly, else the model); per load (`hierarchy`). */
    defaultHierarchy: string;
    auto: {
      /** The engine's structure size thresholds. */
      sizeThresholds: 'engine' | { small: number; medium: number; large: number; huge: number };
      /** 3 residues per gap. */
      gapRatio: number;
      /** true. */
      qualityTheme: boolean;
    };
    /** 'keep-mine'; per call (`mode`). */
    applyMode: 'keep-mine' | 'replace' | 'add';
    /** true for pure presets, after the menu's browse delay, under `config.preview.maxAtoms`. */
    preview: boolean;
    /** None: a library ships no looks beyond the catalog. */
    saved: readonly string[];
    /** None: ids to leave out of the menu. */
    omit: readonly string[];
  };
  session: {
    /** 'auto': `archive` when a held file exists, else `tree`. */
    form: 'auto' | 'archive' | 'tree' | 'ask';
    /** 1 GiB. */
    maxHeldBytes: number;
    /** data, scene, behaviors, sequences, selections (the named ones), camera. */
    include: readonly SessionLevel[];
    /** 'patch', a full state past half the base's size. */
    stepForm: 'patch' | 'full';
    /** 'json'; MessagePack when a column exceeds 64 kB. */
    encoding: 'json' | 'msgpack';
    /** 64 kB: past it, columns and bundles are assets (raw data always is). */
    inlineMaxBytes: number;
    /** 'asset': a non-serializable input's bytes saved as an asset when at hand; 'placeholder': "not saved", re-supplied. */
    unsavedInputs: 'asset' | 'placeholder';
  };
  snapshot: {
    /** data, scene, camera; changed beside Add. */
    include: readonly SessionLevel[];
    /** 1,500 ms; per list or per snapshot; per call (`snapshot.play`). */
    playDelayMs: number;
  };
  data: {
    /** PDBe for `pdb`, `emdb`, `map`. */
    providers: { pdb: 'pdbe' | 'rcsb'; emdb: 'pdbe' | 'rcsb'; map: 'pdbe' | 'rcsb' };
    volume: {
      /** 1.5 σ. */
      isoLevel: { value: number; unit: 'sigma' | 'absolute' };
      /** 512 MB: a larger map is offered streamed or downsampled. */
      maxBytes: number;
    };
    fetch: {
      /** 2,000 ms: past it a fetch is a task with Cancel. */
      slowMs: number;
    };
  };
  volume: {
    streaming: {
      /** The provider's; a URL; off. */
      server: 'provider' | string | null;
      /** 5 Å (0 to 50). */
      radius: number;
      /** 3 (0 to the server's levels). */
      detail: number;
      /** X-ray: 2Fo-Fc 1.5 σ; Fo-Fc ±3 σ. EM: the entry's recommended level. */
      levels: Readonly<Record<string, number | 'recommended'>>;
    };
  };
  mvs: {
    /** true: MolViewSpec files written for Mol* use them. */
    extensions: boolean;
  };
  files: {
    /** 'merge' (snapshots appended). */
    mvsMultiple: 'merge' | 'first';
  };
  annotations: {
    /** true. */
    offer: boolean;
  };
  sequence: {
    /** 'plugin': the plugin's bindings win. */
    keysOnConflict: 'plugin' | 'seq';
    /**
     * Seq*'s `DefaultSyncLimits` (hover 2,000 runs, 20,000 positions; select 20,000 runs, 200,000 positions) and
     * `residues`, 50,000: past it the band's per-residue links light whole chains.
     */
    syncLimits: {
      hover: { runs: number; positions: number };
      select: { runs: number; positions: number };
      residues: number;
    };
    /** 'group': one Sequence node for an ensemble. */
    ensemble: 'group' | 'model';
    /** 500: past it the band lists entities. */
    maxChains: number;
  };
  camera: {
    /** 'first-load'; per load. */
    autoFrame: 'first-load' | 'every-load' | 'never';
    /** 0.1 of the radius. */
    framePadding: number;
    transition: {
      /** 250 ms; 0 is a cut; per command (`durationMs`). */
      durationMs: number;
      /** 'ease-in-out'. */
      easing: 'ease-in-out' | 'linear';
    };
    /** 20 moves. */
    historySize: number;
    /** 1024 × 768. */
    headlessSize: readonly [width: number, height: number];
  };
  canvas: {
    /** The engine's Canvas3D defaults, light background. */
    lookDefaults: 'engine' | object;
    /** 5,000 ms. */
    contextRestoreTimeoutMs: number;
    /** 16.7 ms (a test bound). */
    frameBudgetMs: number;
    background: {
      /** false: a figure's colors do not depend on the reader's UI. */
      followUi: boolean;
    };
  };
  animation: {
    /** true. */
    stopOnCommit: boolean;
  };
  illumination: {
    /** 128. */
    exportIterations: number;
  };
  export: {
    image: {
      /** viewport, HD, Full HD, UHD, 8K. */
      sizes: readonly string[];
      /** 67,108,864 (8,192²; 256 MB as RGBA). */
      maxPixels: number;
      /** 300: a print size's default resolution. */
      dpi: number;
    };
    tile: {
      /** 64 px (a floor; each effect's own kernel when wider). */
      overlapPx: number;
      /** 'off': the effect off for this render, one warning. */
      untileable: 'off' | 'refuse';
    };
    crop: {
      /** 32 px a side. */
      minPx: number;
    };
    /** 'wait': one export at a time, none lost. */
    queue: 'wait' | 'refuse';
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
    toast: {
      /** 'warning'. */
      minSeverity: 'info' | 'warning' | 'error';
      /** 4,000 (errors: until dismissed). */
      holdMs: number;
    };
  };
  security: {
    /** Whose defaults apply: 'embedded' (the library in a page or in Node); the app says 'app', a server 'node'. */
    host: 'app' | 'embedded' | 'node' | 'test';
    /**
     * Each host's defaults (the security design's Defaults by host): one policy per origin, each with its own
     * `unknownHosts` (app 'ask'; embedded and Node 'refuse'), `privateNetwork` (refused for `url`, `file`, `link`),
     * `credentials` ('omit'), `maxBytes` (1 GB app and Node, 512 MB embedded) and `timeoutMs` (600,000 app and Node,
     * 300,000 embedded).
     */
    app: HostSecurityDefaults;
    embedded: HostSecurityDefaults;
    node: HostSecurityDefaults;
    test: HostSecurityDefaults;
    /** Relative locations resolve against it (the page); none: relative locations are refused. */
    base?: string;
    /** `file:` locations are read under it only (Node). */
    root?: string;
    /** 16 MB. */
    dataUrlMaxBytes: number;
    /** The bounds table (the security design, Bounds), refused before allocating. */
    bounds: Readonly<Record<string, number>>;
    /** The commands flagged `safe`; narrower per host. */
    linkCommands: readonly string[] | 'safe';
  };
  persist: {
    /** true in the app (with a store). */
    sessions: { enabled: boolean; max: number; maxBytes: number };
    /** 'reread': last write wins per key, the other tab re-reads. */
    crossTab: 'reread' | 'off';
    /** false (the app with `?restore`); 10 MB. */
    restore: { enabled: boolean; maxBytes: number };
    /** 64 KB. */
    settings: { maxBytes: number };
    /** 16 KB. */
    keymap: { maxBytes: number };
    /** 16 KB. */
    layout: { maxBytes: number };
    /** 100 items, 2 MB. */
    presets: { max: number; maxBytes: number };
    /** 500. */
    debounceMs: number;
  };
  markdown: {
    /** The link table (the markdown design); narrower only. */
    links: readonly string[] | 'table';
    /** 32. */
    maxImages: number;
    /** 8 MB. */
    maxImageBytes: number;
    /** 3 Å. */
    focusRadius: number;
  };
  audio: {
    /** 'keep': playing across a snapshot step. */
    onStep: 'keep' | 'stop';
  };
}

export type PaletteName = 'default' | 'standard' | 'colorblind' | (string & {});

/** The session's levels (the session design), by name; `camera` is the `view` level's cameras. */
export type SessionLevel = 'data' | 'scene' | 'behaviors' | 'sequences' | 'selections' | 'camera';

/** What a spec carries: a patch over `DefaultStructPluginConfig()`. */
export type StructPluginConfigPatch = ConfigPatch<StructPluginConfig>;

/** Every `config.<area>.<item>` at its default. */
export declare function DefaultStructPluginConfig(): StructPluginConfig;
