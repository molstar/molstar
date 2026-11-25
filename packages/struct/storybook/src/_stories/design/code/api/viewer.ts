/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/struct-viewer`: the viewer spec (every `viewerSpec.<area>.<item>`, its default in the doc comment), the
// DOM ports, the parts a custom UI mounts alone, the Markdown host. Follows the composition design (The viewer
// spec), the views design (Configuration, Parts a custom UI can mount alone), the ux-principles design and the visual-language design
// (their `viewerSpec.*` rows), the commands design, the selection design, the presets design, the canvas design, the markdown design, the security design,
// the extensions design, the interaction design and the formats design (theirs).

import type { MarkdownHost } from '@molstar/ui/components/markdown/markdown';
import type { IconName } from '@molstar/ui/components/icon/icon';
import type { ViewRenderer } from '@molstar/ui/dom';
import type { ImageSizePreset } from './canvas.js';
import type {
  EditorContribution,
  LazyStructViewerExtension,
  PlaceContext,
  StructViewerExtension,
} from './extensions.js';
import type { StructStorage } from './persistence.js';
import type { CanvasHost, StructPlugin, StructPluginOptions } from './plugin.js';
import type { StructOrigin } from './security.js';
import type { Ref, TargetInput } from './target.js';

/** A rail tab: Home, Scene, Selection, Snapshots, History, Settings, Help, or a host's. Id `<owner>.tab.<name>`. */
export interface ViewerTab {
  id: string;
  title: string;
  icon: IconName;
  view: ViewRenderer<PlaceContext>;
  place?: 'head' | 'strip' | 'foot';
}

/** A card in the panel's place: Export, Canvas, Story, Animation, … */
export interface ViewerCard {
  id: string;
  title: string;
  view: ViewRenderer<PlaceContext>;
}

/** A toolbar item: a command id with a face, or a menu of them. */
export interface ToolbarItem {
  id: string;
  command?: string;
  menu?: readonly string[];
  group?: string;
  /** In the pill, or under More. */
  where?: 'pill' | 'more';
}

/** A section into a closed slot: `home.import`, `export`, `export.image`, `selection`, `canvas`, `animation`, `settings`, `inspector:<kind>`, `scene.other`, `selection-bar`, `node-menu:<kind>`, `toolbar.canvas`. */
export interface SlotContribution {
  slot: string;
  id: string;
  title?: string;
  view: ViewRenderer<PlaceContext>;
}

/** A part of a scene-tree row (`scene.row:<kind>`): an eye, a badge, a value. */
export interface RowContribution {
  kind: string;
  id: string;
  view: ViewRenderer<PlaceContext & { node: Ref }>;
}

export interface StructViewerSpec {
  layout?: {
    /** 'auto': desktop, or compact under the widths below; `embedded` is the host's choice only. */
    mode?: 'auto' | 'desktop' | 'compact' | 'embedded';
    /** The tab open at start. */
    start?: string;
    tabs?: Readonly<Record<string, { dock?: string; order?: number }>>;
    /** 720 (of the viewer's own width). */
    compactBelowPx?: number;
    /** 480 (of the viewer's height): a landscape phone is compact too. */
    compactBelowHeightPx?: number;
    /** 560 (stage width): under it the corner takes its own row. */
    cornerRowBelowPx?: number;
    /** min(45 %, 420 px). */
    sheet?: { height?: string };
  };
  /** 'auto' (system). */
  theme?: 'light' | 'dark' | 'auto';
  /** On: the glass empty mark (the only splash); the URL's `splash=off` its only value. */
  splash?: boolean;
  /** Home, Scene, Selection, Snapshots; History, Settings, Help in the foot. */
  tabs: ViewerTab[];
  cards: ViewerCard[];
  /** One pill: spin, mode · camera, expand · illumination, canvas settings · more. */
  toolbar: ToolbarItem[];
  /** The built-ins, then extensions' by order. */
  sections: SlotContribution[];
  rows: RowContribution[];
  /** The one editor registry. */
  editors: EditorContribution[];
  extensions?: (StructViewerExtension | LazyStructViewerExtension)[];
  /** By part id (`core.tab.selection`, `anvil.row.membrane`): null removes, an object patches. */
  overrides?: Readonly<Record<string, null | object>>;

  menu?: {
    /** 80 ms (`@molstar/ui`). */
    browseDelayMs?: number;
    /** Folded. */
    optionsOpen?: boolean;
    /** 'centred' (a modal). */
    placement?: 'centred' | 'anchored';
    /** 3 commands. */
    groupMin?: number;
  };
  interaction?: {
    /** 4 px (10 px on touch). */
    clickSlopPx?: number | { mouse: number; touch: number };
    /** 'hover-and-select'. */
    levelSets?: 'hover-and-select' | 'select';
  };
  /** 8,000 ms: one restore time for every Restore. */
  restoreMs?: number;
  home?: {
    /** When nothing is loaded and the host loads nothing. */
    atStart?: 'when-empty' | 'never' | 'always';
  };
  scene?: {
    /** 8 children. */
    showAllAfter?: number;
  };
  inspector?: {
    /** cartoon, ball & stick, spacefill, molecular surface, putty. */
    commonTypes?: readonly string[];
    /** chain ID, element symbol, secondary structure, hydrophobicity, uniform. */
    commonThemes?: readonly string[];
  };
  selection?: {
    summary?: {
      /** 3. */
      namedStructures?: number;
    };
    /** Summary menu, target completions, Select group. */
    namedIn?: readonly ('summary-menu' | 'target-completions' | 'select-group')[];
    /** On: one action section open at a time. */
    oneOpen?: boolean;
    /** The first of the selection's structures. */
    superposeReference?: 'first' | 'most-atoms';
    superpose?: {
      /** 5, then "Show all (N)". */
      listedStructures?: number;
    };
  };
  snapshots?: {
    /** Compact (the person's choice kept in the `layout` store). */
    view?: 'compact' | 'expanded';
  };
  export?: {
    /** 640 (at most half the viewer, at least the panel's width). */
    cardWidthPx?: number;
    frame?: {
      /** 250 ms. */
      restMs?: number;
      /** 2,000 ms. */
      maxWaitMs?: number;
    };
    /** Image (the last choice kept). */
    output?: 'image' | 'animation';
    image?: {
      /** Viewport, PNG, auto-crop. */
      default?: { size: ImageSizePreset; format: 'png' | 'jpeg' | 'webp'; crop: 'auto' | 'none' };
    };
    preview?: {
      /** 512 px. */
      sidePx?: number;
    };
  };
  stagePane?: {
    /** In the panel's place. */
    open?: 'panel' | 'floating';
    /** 420 × 480 px, the stage's top right, 12 px in. */
    floating?: { width: number; height: number; inset: number };
  };
  stateTree?: {
    /** Off (a page by its command). */
    onRail?: boolean;
    /** 560 (of the main area); 0: always side by side. */
    splitBelowPx?: number;
  };
  sequence?: {
    /** Tracks, when the followed structure has polymers. */
    style?: 'tracks' | 'text' | 'none';
  };
  presets?: {
    /** On ("Save look as preset", the Saved group). */
    save?: boolean;
    /** On (a row applies at once; the form in the inspector). */
    applyAtDefaults?: boolean;
  };
  overlay?: {
    /** 2. */
    maxPerCorner?: number;
  };
  markdown?: {
    /** 320 px. */
    maxImageHeight?: number;
  };
  text?: {
    /** 256. */
    labelMaxChars?: number;
  };
  files?: {
    /** On with the default UI. */
    dropTarget?: boolean;
  };
  rail?: {
    /** Off: a stable rail. */
    hideEmpty?: boolean;
  };
  hoverLabel?: {
    /** 'auto': the corner on a roomy stage, beside the pointer when narrow. */
    position?: 'auto' | 'corner' | 'pointer';
  };
  density?: {
    /** 28 desktop, 44 compact. */
    rowPx?: { desktop: number; compact: number };
  };
  targets?: {
    /** 24 desktop, 44 compact. */
    minPx?: { desktop: number; compact: number };
  };
  units?: {
    /** 'percent' ("100 %"; the model keeps 0 to 1). */
    opacity?: 'percent' | 'fraction';
  };
  settings?: {
    /** 150 ms. */
    debounceMs?: number;
  };
}

export interface StructViewer {
  readonly plugin: StructPlugin;
  readonly spec: StructViewerSpec;
  dispose(): void;
}

/** The default UI over the plugin: reads only `plugin.models`, runs only `plugin.commands`. */
export declare function createStructViewer(
  plugin: StructPlugin,
  element: HTMLElement,
  viewerSpec?: StructViewerSpec,
): Promise<StructViewer>;

export declare function DefaultStructViewerSpec(): StructViewerSpec;
/** The viewer parts of the app's extensions, lazy. */
export declare function DefaultStructViewerExtensions(): (StructViewerExtension | LazyStructViewerExtension)[];

/** The DOM ports: the DOM host's frames, an anchor download, the DOM canvas, key scoping to the viewer's subtree. */
export declare function domPorts(): StructPluginOptions;
export declare function domCanvasHost(canvas: HTMLElement): CanvasHost;
/** The app's store: IndexedDB with a `localStorage` mirror for the first paint. */
export declare function browserStorage(): StructStorage;

/** The host given to `@molstar/ui`'s `Markdown`: links run commands with the origin; `inert` runs nothing. */
export declare function createMarkdownHost(
  plugin: StructPlugin,
  options: { origin: StructOrigin; snapshot?: string; inert?: boolean },
): MarkdownHost;

// Parts a custom UI can mount alone; each returns its disposal.
export declare function mountSceneTree(
  plugin: StructPlugin,
  element: HTMLElement,
  options?: { filter?(kind: string): boolean },
): () => void;
export declare function mountInspector(plugin: StructPlugin, element: HTMLElement, options: { node: Ref }): () => void;
export declare function mountThemePicker(
  plugin: StructPlugin,
  element: HTMLElement,
  options: { target: TargetInput; onPick?(theme: string): void },
): () => void;
export declare function mountTypeStrip(
  plugin: StructPlugin,
  element: HTMLElement,
  options: { target: TargetInput },
): () => void;
export declare function mountSequenceBand(plugin: StructPlugin, element: HTMLElement): () => void;
export declare function mountCommandMenu(plugin: StructPlugin, element: HTMLElement): () => void;
export declare function mountImageExport(
  plugin: StructPlugin,
  element: HTMLElement,
  options?: { view?: string },
): () => void;
