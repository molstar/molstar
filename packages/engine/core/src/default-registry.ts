/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { DefaultEffects } from '@molstar/engine/registry/effects';
import { DefaultPasses } from '@molstar/engine/registry/passes';
import '@molstar/struct-query-language/transpilers/all';
import '@molstar/engine/state/transforms/catalog';
import type { ColorTheme } from '@molstar/graphics/theme/color';
import type { SizeTheme } from '@molstar/graphics/theme/size';
import type { PluginRegistryEntry } from '@molstar/engine/spec';
import { BuiltInColorThemes } from '@molstar/graphics/theme/color/catalog';
import { BuiltInSizeThemes } from '@molstar/graphics/theme/size/catalog';
import { Cartoon } from '@molstar/engine/registry/structure/cartoon';
import { Backbone } from '@molstar/engine/registry/structure/backbone';
import { BallAndStick } from '@molstar/engine/registry/structure/ball-and-stick';
import { BlobSurface } from '@molstar/engine/registry/structure/blob-surface';
import { Carbohydrate } from '@molstar/engine/registry/structure/carbohydrate';
import { Ellipsoid } from '@molstar/engine/registry/structure/ellipsoid';
import { GaussianSurface } from '@molstar/engine/registry/structure/gaussian-surface';
import { GaussianVolume } from '@molstar/engine/registry/structure/gaussian-volume';
import { Label } from '@molstar/engine/registry/structure/label';
import { Line } from '@molstar/engine/registry/structure/line';
import { MolecularSurface } from '@molstar/engine/registry/structure/molecular-surface';
import { Orientation } from '@molstar/engine/registry/structure/orientation';
import { Plane } from '@molstar/engine/registry/structure/plane';
import { Point } from '@molstar/engine/registry/structure/point';
import { Putty } from '@molstar/engine/registry/structure/putty';
import { Spacefill } from '@molstar/engine/registry/structure/spacefill';
import { Polyhedron } from '@molstar/engine/registry/structure/polyhedron';
import { DirectVolume } from '@molstar/engine/registry/volume/direct-volume';
import { Dot } from '@molstar/engine/registry/volume/dot';
import { Isosurface } from '@molstar/engine/registry/volume/isosurface';
import { Segment } from '@molstar/engine/registry/volume/segment';
import { Slice } from '@molstar/engine/registry/volume/slice';
import { BuiltInVolumeFormats } from '@molstar/engine/state/formats/volume/catalog';
import { BuiltInTopologyFormats } from '@molstar/engine/state/formats/topology/catalog';
import { BuiltInCoordinatesFormats } from '@molstar/engine/state/formats/coordinates/catalog';
import { BuiltInShapeFormats } from '@molstar/engine/state/formats/shape/catalog';
import { BuiltInTrajectoryFormats } from '@molstar/engine/state/formats/trajectory/catalog';
import { DefaultHierarchyPresetEntry } from '@molstar/engine/state/builder/structure/hierarchy-presets/default';
import { AllModelsHierarchyPresetEntry } from '@molstar/engine/state/builder/structure/hierarchy-presets/all-models';
import { UnitcellHierarchyPresetEntry } from '@molstar/engine/state/builder/structure/hierarchy-presets/unitcell';
import { SupercellHierarchyPresetEntry } from '@molstar/engine/state/builder/structure/hierarchy-presets/supercell';
import { CrystalContactsHierarchyPresetEntry } from '@molstar/engine/state/builder/structure/hierarchy-presets/crystal-contacts';
import { EmptyPresetEntry } from '@molstar/engine/state/builder/structure/representation-presets/empty';
import { AutoPresetEntry } from '@molstar/engine/state/builder/structure/representation-presets/auto';
import { AtomicDetailPresetEntry } from '@molstar/engine/state/builder/structure/representation-presets/atomic-detail';
import { PolymerCartoonPresetEntry } from '@molstar/engine/state/builder/structure/representation-presets/polymer-cartoon';
import { PolymerAndLigandPresetEntry } from '@molstar/engine/state/builder/structure/representation-presets/polymer-and-ligand';
import { ProteinAndNucleicPresetEntry } from '@molstar/engine/state/builder/structure/representation-presets/protein-and-nucleic';
import { CoarseSurfacePresetEntry } from '@molstar/engine/state/builder/structure/representation-presets/coarse-surface';
import { IllustrativePresetEntry } from '@molstar/engine/state/builder/structure/representation-presets/illustrative';
import { MolecularSurfacePresetEntry } from '@molstar/engine/state/builder/structure/representation-presets/molecular-surface';
import { AutoLodPresetEntry } from '@molstar/engine/state/builder/structure/representation-presets/auto-lod';
import { MesoscalePresetEntry } from '@molstar/engine/state/builder/structure/representation-presets/mesoscale';
import { StructureSelectionQueries } from '@molstar/engine/state/queries/structure/catalog';
import {
  AminoAcidSelectionQueries,
  NucleicBaseSelectionQueries,
} from '@molstar/engine/state/queries/structure/residue';
import { BuiltInMarkdownExtension } from '@molstar/engine/state/markdown/catalog';
import { ExternalColorThemes } from '@molstar/engine/themes/external';
import { AnimateAssemblyUnwind } from '@molstar/engine/state/animation/built-in/assembly-unwind';
import { AnimateCameraSpin } from '@molstar/engine/state/animation/built-in/camera-spin';
import { AnimateModelIndex } from '@molstar/engine/state/animation/built-in/model-index';
import {
  AnimateStateSnapshotTransition,
  AnimateStateSnapshots,
} from '@molstar/engine/state/animation/built-in/state-snapshots';
import { StateActions } from '@molstar/engine/state/actions';
import { openDroppedFiles } from '@molstar/engine/state/actions/file';
import { AssignColorVolume } from '@molstar/engine/state/actions/volume';
import { Download } from '@molstar/engine/state/transforms/data/fetch';
import { ParseCif } from '@molstar/engine/state/formats/cif';
import { ParseCcp4, VolumeFromCcp4 } from '@molstar/engine/state/formats/volume/ccp4';
import { ParseDsn6, VolumeFromDsn6 } from '@molstar/engine/state/formats/volume/dsn6';
import { TrajectoryFromMmCif } from '@molstar/engine/state/formats/trajectory/mmcif';
import { TrajectoryFromCifCore } from '@molstar/engine/state/formats/trajectory/cif-core';
import { TrajectoryFromPDB } from '@molstar/engine/state/formats/trajectory/pdb';
import {
  ModelFromTrajectory,
  StructureFromModel,
  StructureFromTrajectory,
  StructureInstances,
  TransformStructureConformation,
} from '@molstar/engine/state/transforms/structure/hierarchy';
import { StructureSelectionFromScript } from '@molstar/engine/state/transforms/structure/selection';
import { StructureRepresentation3D } from '@molstar/engine/state/transforms/structure/representation';
import {
  StructureSelectionsAngle3D,
  StructureSelectionsDihedral3D,
  StructureSelectionsDistance3D,
  StructureSelectionsLabel3D,
  StructureSelectionsOrientation3D,
} from '@molstar/engine/state/transforms/structure/measurement';
import { ModelUnitcell3D } from '@molstar/engine/state/transforms/structure/unitcell';
import { StructureBoundingBox3D } from '@molstar/engine/state/transforms/structure/bounding-box';
import {
  ExplodeStructureRepresentation3D,
  SpinStructureRepresentation3D,
  UnwindStructureAssemblyRepresentation3D,
} from '@molstar/engine/state/transforms/structure/animation';
import { OverpaintStructureRepresentation3DFromScript } from '@molstar/engine/state/transforms/structure/effects/overpaint';
import { TransparencyStructureRepresentation3DFromScript } from '@molstar/engine/state/transforms/structure/effects/transparency';
import { ClippingStructureRepresentation3DFromScript } from '@molstar/engine/state/transforms/structure/effects/clipping';
import { SubstanceStructureRepresentation3DFromScript } from '@molstar/engine/state/transforms/structure/effects/substance';
import { WiggleStructureRepresentation3DFromScript } from '@molstar/engine/state/transforms/structure/effects/wiggle';
import { ThemeStrengthRepresentation3D } from '@molstar/engine/state/transforms/structure/effects/theme-strength';
import { VolumeFromCube } from '@molstar/engine/state/formats/volume/cube';
import { VolumeFromDx } from '@molstar/engine/state/formats/volume/dx';
import { VolumeRepresentation3D } from '@molstar/engine/state/transforms/volume/representation';
import { VolumeInstances, VolumeTransform } from '@molstar/engine/state/transforms/volume/ops';
import { TransformShapeProvider } from '@molstar/engine/state/transforms/shape/transform';
import {
  BoxifyVolumeStreaming,
  CreateVolumeStreamingBehavior,
  InitVolumeStreaming,
} from '@molstar/engine/behavior/dynamic/volume-streaming/transformers';
import { AnimateStateInterpolation } from '@molstar/engine/state/animation/built-in/state-interpolation';
import { AnimateStructureSpin } from '@molstar/engine/state/animation/built-in/spin-structure';
import { AnimateCameraRock } from '@molstar/engine/state/animation/built-in/camera-rock';
import { AnimateTime } from '@molstar/engine/state/animation/built-in/time';
import {
  NoComputedBondsProvider,
  PerUnitBondProvider,
} from '@molstar/model/model/structure/structure/unit/bonds/providers';

/*
 * The default plugin as named entries, in the order of `DefaultRegistry`. Applications compose subsets by identity,
 * for example `DefaultRegistry.filter((e) => e !== DefaultAnimations)`.
 */

// The themes made for particles come with `ParticlesRegistry` (particles-registry.ts), not here
const isParticleTheme = (p: { name: string }) => p.name.startsWith('particle-');
const ColorThemes = [
  ...Object.values(BuiltInColorThemes).filter((p) => !isParticleTheme(p)),
  ...(ExternalColorThemes.structure?.themes?.color ?? []),
] as readonly ColorTheme.Provider<any, any>[];
const SizeThemes = Object.values(BuiltInSizeThemes).filter((p) => !isParticleTheme(p)) as readonly SizeTheme.Provider<
  any,
  any
>[];

/**
 * The built-in color and size themes in the structure and volume scopes, plus the external structure and volume color
 * themes. Particles are not in the default registry: `ParticlesRegistry` brings their scope's themes.
 */
export const DefaultThemes: PluginRegistryEntry = {
  structure: { themes: { color: ColorThemes, size: SizeThemes } },
  volume: { themes: { color: ColorThemes, size: SizeThemes } },
};

/*
 * The representation entries each carry the representation and its default themes; the default entries below list the
 * representation providers alone, in the order of the 5.x built-in catalogs. The themes come in with `DefaultThemes`.
 */

export const DefaultStructureRepresentations: PluginRegistryEntry = {
  structure: {
    representations: [
      Cartoon,
      Backbone,
      BallAndStick,
      BlobSurface,
      Carbohydrate,
      Ellipsoid,
      GaussianSurface,
      GaussianVolume,
      Label,
      Line,
      MolecularSurface,
      Orientation,
      Plane,
      Point,
      Putty,
      Spacefill,
      Polyhedron,
    ].flatMap((e) => e.structure!.representations!),
  },
};

export const DefaultVolumeRepresentations: PluginRegistryEntry = {
  volume: {
    representations: [DirectVolume, Dot, Isosurface, Segment, Slice].flatMap((e) => e.volume!.representations!),
  },
};

export const DefaultActions: PluginRegistryEntry = {
  actions: [
    StateActions.Structure.DownloadStructure,
    StateActions.Volume.DownloadDensity,
    StateActions.DataFormat.DownloadFile,
    StateActions.DataFormat.OpenFiles,
    StateActions.Structure.LoadTrajectory,
    StateActions.Structure.EnableModelCustomProps,
    StateActions.Structure.EnableStructureCustomProps,

    // Volume streaming
    InitVolumeStreaming,
    BoxifyVolumeStreaming,
    CreateVolumeStreamingBehavior,

    Download,
    ParseCif,
    ParseCcp4,
    ParseDsn6,

    TrajectoryFromMmCif,
    TrajectoryFromCifCore,
    TrajectoryFromPDB,
    TransformStructureConformation,
    StructureInstances,
    StructureFromModel,
    StructureFromTrajectory,
    ModelFromTrajectory,
    StructureSelectionFromScript,
    StructureRepresentation3D,
    StructureSelectionsDistance3D,
    StructureSelectionsAngle3D,
    StructureSelectionsDihedral3D,
    StructureSelectionsLabel3D,
    StructureSelectionsOrientation3D,
    ModelUnitcell3D,
    StructureBoundingBox3D,
    ExplodeStructureRepresentation3D,
    SpinStructureRepresentation3D,
    UnwindStructureAssemblyRepresentation3D,
    OverpaintStructureRepresentation3DFromScript,
    TransparencyStructureRepresentation3DFromScript,
    ClippingStructureRepresentation3DFromScript,
    SubstanceStructureRepresentation3DFromScript,
    WiggleStructureRepresentation3DFromScript,
    ThemeStrengthRepresentation3D,

    AssignColorVolume,
    VolumeFromCcp4,
    VolumeFromDsn6,
    VolumeFromCube,
    VolumeFromDx,
    VolumeRepresentation3D,
    VolumeTransform,
    VolumeInstances,

    TransformShapeProvider,
  ],
};

export const DefaultFormats: PluginRegistryEntry = {
  formats: [
    ...BuiltInVolumeFormats,
    ...BuiltInTopologyFormats,
    ...BuiltInCoordinatesFormats,
    ...BuiltInShapeFormats,
    ...BuiltInTrajectoryFormats,
  ],
};

// A preset entry lists its own preset first, followed by the presets it delegates to.
const ownPreset = <P>(presets: readonly P[] | undefined) => presets![0];

/*
 * The hierarchy and representation presets of 5.x in their 5.x order. Each preset entry also carries the
 * representations and themes the preset builds; the default entries above register those.
 */
export const DefaultPresets: PluginRegistryEntry = {
  structure: {
    presets: {
      hierarchy: [
        DefaultHierarchyPresetEntry,
        AllModelsHierarchyPresetEntry,
        UnitcellHierarchyPresetEntry,
        SupercellHierarchyPresetEntry,
        CrystalContactsHierarchyPresetEntry,
      ].map((e) => ownPreset(e.structure!.presets!.hierarchy)),
      representation: [
        EmptyPresetEntry,
        AutoPresetEntry,
        AtomicDetailPresetEntry,
        PolymerCartoonPresetEntry,
        PolymerAndLigandPresetEntry,
        ProteinAndNucleicPresetEntry,
        CoarseSurfacePresetEntry,
        IllustrativePresetEntry,
        MolecularSurfacePresetEntry,
        AutoLodPresetEntry,
        MesoscalePresetEntry,
      ].map((e) => ownPreset(e.structure!.presets!.representation)),
    },
  },
};

export const DefaultSelectionQueries: PluginRegistryEntry = {
  structure: {
    selectionQueries: [
      ...Object.values(StructureSelectionQueries),
      ...AminoAcidSelectionQueries,
      ...NucleicBaseSelectionQueries,
    ],
  },
};

export const DefaultMarkdownExtensions: PluginRegistryEntry = {
  markdownExtensions: BuiltInMarkdownExtension,
};

/** The open-anything handler: runs after session handling and every other handler, whatever the entry order. */
export const DefaultDragAndDrop: PluginRegistryEntry = {
  dragAndDrop: [{ name: 'open-files', handle: openDroppedFiles, fallback: true }],
};

export const DefaultAnimations: PluginRegistryEntry = {
  animations: [
    AnimateModelIndex,
    AnimateCameraSpin,
    AnimateCameraRock,
    AnimateStateSnapshots,
    AnimateStateSnapshotTransition,
    AnimateAssemblyUnwind,
    AnimateStructureSpin,
    AnimateStateInterpolation,
    AnimateTime,
  ],
};

/** The default plugin: every entry above, in registration order. */
/**
 * The generic bond providers: `'none'` (the format's bonds only) and `'per-unit'`. The built-in bonds are not an entry,
 * they are always there; an app that needs neither provider leaves this out.
 */
export const DefaultBonds: PluginRegistryEntry = {
  structure: { bondProviders: [NoComputedBondsProvider, PerUnitBondProvider] },
};

export { DefaultEffects, DefaultPasses };

export const DefaultRegistry: readonly PluginRegistryEntry[] = [
  DefaultThemes,
  DefaultStructureRepresentations,
  DefaultVolumeRepresentations,
  DefaultActions, // before DefaultFormats: format entries carry actions, which keep the 5.x registration order
  DefaultFormats,
  DefaultBonds,
  DefaultPresets,
  DefaultSelectionQueries,
  DefaultMarkdownExtensions,
  DefaultDragAndDrop,
  DefaultAnimations,
  DefaultEffects,
  DefaultPasses,
];
