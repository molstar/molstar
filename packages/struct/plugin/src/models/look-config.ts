/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The looks' configuration items (plugin › Presets, plugin › Themes, Configuration): `config.presets.*` and
// `config.themes.*` in the plugin's configuration.

/** A named palette or a list of colors (`0xrrggbb` or CSS text). */
export type PaletteName = 'default' | 'standard' | 'colorblind' | (string & {});
export type PaletteValue = PaletteName | readonly (number | string)[];

/** The engine's size thresholds, by residue counts (`Structure.DefaultSizeThresholds`). */
export interface SizeThresholds {
  readonly smallResidueCount: number;
  readonly mediumResidueCount: number;
  readonly largeResidueCount: number;
  readonly highSymmetryUnitCount: number;
  readonly fiberResidueCount: number;
}

export interface LookConfig {
  readonly presets: {
    /** The representation preset a load applies when it names none. */
    readonly defaultRepresentation: string;
    /** The hierarchy preset a load applies when it names none. */
    readonly defaultHierarchy: string;
    readonly auto: {
      /** `engine`: the engine's structure size thresholds, one notion of size across the engine and the plugin. */
      readonly sizeThresholds: 'engine' | SizeThresholds;
      /** Residues per polymer gap below which a medium structure is not drawn as atomic detail. */
      readonly gapRatio: number;
      /** A model with a confidence score opens colored by it (when its theme is composed). */
      readonly qualityTheme: boolean;
      /** The theme `qualityTheme` colors by. */
      readonly qualityThemeName: string;
    };
    /** What a preset does with the components there: the person's are kept by default. */
    readonly applyMode: 'keep-mine' | 'replace' | 'add';
    /**
     * Pure presets preview (a dry run) on a row's rest in the command menu, under `config.preview.maxAtoms`; off by
     * default (the author: a confusing UX for now; the menu a plain command bar, a preset run on pick).
     */
    readonly preview: boolean;
    /** A preview's dry run and draw together; past it the preview is skipped with its reason, never drawn late. */
    readonly previewBudgetMs: number;
    /**
     * Atoms (the previewed structures' together) past which a preview over the budget is drawn once more coarse; under
     * it a preview is drawn at the quality applied or skipped, never coarse.
     */
    readonly previewCoarseAtoms: number;
    /** An app's data presets (saved presets it ships). */
    readonly saved: readonly SavedPresetData[];
    /** Ids left out of the catalog. */
    readonly omit: readonly string[];
  };
  readonly themes: {
    readonly palette: {
      /** A new scene's palette. */
      readonly default: PaletteValue;
      /** A session without a palette keeps its colors. */
      readonly legacy: PaletteValue;
    };
    readonly swatches: { readonly extra: readonly (number | string)[] };
    readonly preview: {
      /** Elements sampled for a painted preview strip. */
      readonly maxElements: number;
      /** A view's painting budget per frame (the plugin computes a strip at once, bounded by `maxElements`). */
      readonly budgetMs: number;
      /** Previews kept, least recent dropped. */
      readonly cacheSize: number;
    };
    readonly layers: {
      /** Past this many layers on a structure, a warning (never a refusal). */
      readonly maxPerStructure: number;
      /** A layer of the same place and kind replaces the old one, or stacks over it. */
      readonly samePlace: 'replace' | 'stack';
    };
    /** A theme that applies to some of the target's structures is listed (marked) or hidden. */
    readonly someApplicable: 'listed' | 'hidden';
    /** The themes `annotation.list` offers: what a structure carries, applied as color (F-ANNOT-1). */
    readonly annotations: readonly string[];
  };
}

/** A data preset: a title and the components (as queries) with their representations, kept or shipped. */
export interface SavedPresetData {
  readonly id: string;
  readonly title: string;
  readonly description?: string;
  readonly components: readonly SavedComponent[];
}

export interface SavedComponent {
  readonly query: string;
  readonly label: string;
  readonly representations: readonly { readonly type: string; readonly color?: string; readonly params?: object }[];
}

export function DefaultLookConfig(): LookConfig {
  return {
    presets: {
      defaultRepresentation: 'auto',
      defaultHierarchy: 'default',
      auto: { sizeThresholds: 'engine', gapRatio: 3, qualityTheme: true, qualityThemeName: 'plddt-confidence' },
      applyMode: 'keep-mine',
      preview: false,
      previewBudgetMs: 200,
      previewCoarseAtoms: 20_000,
      saved: [],
      omit: [],
    },
    themes: {
      palette: { default: 'default', legacy: 'standard' },
      swatches: { extra: [0xffffff, 0xd3d3d3, 0x808080, 0x404040, 0x000000] },
      preview: { maxElements: 512, budgetMs: 4, cacheSize: 256 },
      layers: { maxPerStructure: 64, samePlace: 'replace' },
      someApplicable: 'listed',
      annotations: ['uncertainty', 'secondary-structure', 'sequence-id', 'residue-name'],
    },
  };
}
