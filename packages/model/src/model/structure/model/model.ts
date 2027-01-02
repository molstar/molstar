/**
 * Copyright (c) 2017-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Adam Midlik <midlik@gmail.com>
 */

import { UUID } from '@molstar/core/util/uuid';
import type { StructureSequence } from './properties/sequence.js';
import {
  type AtomicHierarchy,
  type AtomicConformation,
  type AtomicRanges,
  VdwRadiusOfNumber,
} from './properties/atomic.js';
import type { CoarseHierarchy, CoarseConformation } from './properties/coarse.js';
import type { Entities, ChemicalComponentMap, MissingResidues, StructAsymMap } from './properties/common.js';
import type { CustomProperties } from '../../custom-property.js';
import type { SaccharideComponentMap } from '../structure/carbohydrates/constants.js';
import type { ModelFormat } from '@molstar/model/formats/format';
import { calcModelCenter, getAsymIdCount } from './util.js';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { PeriodicBox as PeriodicBoxData } from '@molstar/core/math/geometry/periodic-box';
import { Coordinates, type Frame, type Time } from '../coordinates.js';
import type { Topology } from '../topology.js';
import { Task } from '@molstar/core/task';
import { IndexPairBonds } from '@molstar/model/formats/structure/property/bonds/index-pair';
import { createModels } from '@molstar/model/formats/structure/basic/parser';
import { MmcifFormat } from '@molstar/model/formats/structure/mmcif-format';
import type { AtomRow, ChainIndex, ElementIndex } from './indexing.js';
import type { SymmetryOperator } from '@molstar/core/math/geometry';
import { ModelSymmetry } from '@molstar/model/formats/structure/property/symmetry';
import { Column } from '@molstar/core/data/db';
import { CustomModelProperty } from '@molstar/model/props/common/custom-model-property';
import { type Trajectory, ArrayTrajectory } from '../trajectory.js';
import type { Unit } from '../structure.js';
import type { SortedArray } from '@molstar/core/data/int/sorted-array';
import { pdbId } from '@molstar/core/util/pdb-id';
import { PolymerType, TraceAtoms } from './types.js';
import { ModelSecondaryStructure } from '@molstar/model/formats/structure/property/secondary-structure';

/**
 * Interface to the "source data" of the molecule.
 *
 * "Atoms" are integers in the range [0, atomCount).
 */
export interface Model
  extends Readonly<{
    id: UUID;
    entryId: string;
    label: string;

    /** the name of the entry/file/collection the model is part of */
    entry: string;

    /**
     * corresponds to
     * - for IHM: `ihm_model_list.model_id`
     * - for standard mmCIF: `atom_site.pdbx_PDB_model_num`
     * - for models from coordinates: frame index
     */
    modelNum: number;
    /** Of a frame from coordinates: the number in its file of the model it moves (`Model.getNumInFile`). */
    modelNumInFile?: number;

    sourceData: ModelFormat;

    parent: Model | undefined;

    entities: Entities;
    sequence: StructureSequence;

    atomicHierarchy: AtomicHierarchy;
    atomicConformation: AtomicConformation;
    atomicRanges: AtomicRanges;
    atomicChainOperatorMappinng: Map<ChainIndex, SymmetryOperator>;

    properties: {
      /** map that holds details about unobserved or zero occurrence residues */
      readonly missingResidues: MissingResidues;
      /** maps residue name to `ChemicalComponent` data */
      readonly chemicalComponentMap: ChemicalComponentMap;
      /** maps residue name to `SaccharideComponent` data */
      readonly saccharideComponentMap: SaccharideComponentMap;
      /** maps label_asym_id name to `StructAsym` data */
      readonly structAsymMap: StructAsymMap;
    };

    customProperties: CustomProperties;

    /**
     * Properties independent of coordinates or other dynamic aspects, those of each model of the file among them
     * (`CustomModelProperty.perModelData`).
     *
     * Not to be accessed directly, each custom property descriptor
     * defines property accessors that use this field to store the data.
     */
    _staticPropertyData: { [name: string]: any };
    /**
     * Properties that depend on coordinates or other dynamic aspects.
     *
     * Not to be accessed directly, each custom property descriptor
     * defines property accessors that use this field to store the data.
     */
    _dynamicPropertyData: { [name: string]: any };

    coarseHierarchy: CoarseHierarchy;
    coarseConformation: CoarseConformation;
  }> {}
{
}

/**
 * The longest a listed bond of a coarse-grained topology is shown at, in Å: beads are bonded further apart than the
 * elements' limits allow, up to 9 Å in Martini's elastic networks. A limit still, for the bonds of a molecule a frame has
 * in two parts at opposite faces of its box.
 */
const CoarseGrainedListedBondMaxDistance = 10;

export namespace Model {
  function _trajectoryFromModelAndCoordinates(model: Model, coordinates: Coordinates) {
    const trajectory: Model[] = [];
    const { frames } = coordinates;

    const ordering = getFrameOrdering(model);
    const coarseGrained = isCoarseGrained(model);
    const elementCount = model.atomicHierarchy.atoms._rowCount;
    // fall back to the symmetry of the model if a frame has no cell
    const symmetry = ModelSymmetry.Provider.get(model);
    // the frames have the model's topology: its explicit bonds, also ones set with `Provider.set` (no format provider
    // gives them again: SDF, MOL, MOL2, CIF core, LAMMPS), obtained once for every frame
    const indexPairBonds = IndexPairBonds.Provider.get(model);

    for (let i = 0, il = frames.length; i < il; ++i) {
      const f = frames[i];
      if (f.elementCount !== elementCount) {
        throw new Error(`Frame element count mismatch, got ${f.elementCount} but expected ${elementCount}.`);
      }

      const m = {
        ...model,
        id: UUID.create22(),
        modelNum: i,
        modelNumInFile: getNumInFile(model),
        atomicConformation: getAtomicConformationFromFrame(model, f),
        // TODO: add support for supplying sphere and gaussian coordinates in addition to atomic coordinates?
        _dynamicPropertyData: Object.create(null),
      };

      if (f.cell) {
        ModelSymmetry.Provider.set(m, ModelSymmetry.fromCell(f.cell.size, f.cell.anglesInRadians));
        // a frame's cell is its simulation box, not a crystal's (model.md §4 "Periodic frames")
        const box = f.box ?? PeriodicBoxData.fromCell(f.cell);
        if (PeriodicBoxData.isValid(box)) PeriodicBox.set(m, box);
        // the file's unwrapped coordinates, in the model's atom order as the frame's, made when first asked
        const { unwrapped } = f;
        if (unwrapped) {
          let made: AtomicConformation | undefined;
          UnwrappedConformation.set(m, () => (made ??= getAtomicConformationFromFrame(model, { ...f, ...unwrapped })));
        }
      } else if (symmetry) {
        ModelSymmetry.Provider.set(m, symmetry);
      }
      if (indexPairBonds) IndexPairBonds.Provider.set(m, indexPairBonds);

      TrajectoryInfo.set(m, { index: i, size: frames.length });
      FrameTime.set(m, { ...f.time, ...(f.step !== undefined ? { step: f.step } : {}) });
      if (f.velocities) Velocities.set(m, orderedWhenAsked(f.velocities, ordering));
      if (f.forces) Forces.set(m, orderedWhenAsked(f.forces, ordering));
      CoarseGrained.set(m, coarseGrained);

      trajectory.push(m);
    }
    return trajectory;
  }

  /** A frame's vectors in the model's order of atoms, made when first asked: a copy only where the file's differs. */
  function orderedWhenAsked<T extends { readonly [component: string]: ArrayLike<number> }>(
    vectors: T,
    index: ArrayLike<number> | undefined,
  ): () => T {
    if (!index) return () => vectors;
    let made: T | undefined;
    return () =>
      (made ??= Object.fromEntries(
        Object.entries(vectors).map(([k, v]) => [k, Coordinates.getOrderedCoords(v, index)]),
      ) as unknown as T);
  }

  const AtomRowsProp = '__AtomRows__';
  /**
   * Each atom's row among those of its model in the file, from 0 (cached): what frames of coordinates and
   * `IndexPairBonds` number atoms by. `atomSourceIndex` is the row in the whole file, after those of the models before.
   */
  export function getAtomRows(model: Model): { isIdentity: boolean; rows: ArrayLike<AtomRow> } {
    const cached = model._staticPropertyData[AtomRowsProp];
    if (cached) return cached;
    const source = model.atomicHierarchy.atomSourceIndex.toArray({ array: Int32Array });
    // a model's rows follow each other in the file (`sortAtomSite`)
    let first = source.length > 0 ? source[0] : 0;
    for (let i = 1, il = source.length; i < il; i++) if (source[i] < first) first = source[i];
    let rows = source;
    if (first !== 0) {
      // a loop: `Int32Array.from` with a function is some fifty times slower
      const own = new Int32Array(source.length);
      for (let i = 0, il = own.length; i < il; i++) own[i] = source[i] - first;
      rows = own as ArrayLike<number> as typeof source;
    }
    let isIdentity = true;
    for (let i = 0, il = rows.length; i < il && isIdentity; i++) isIdentity = rows[i] === i;
    return (model._staticPropertyData[AtomRowsProp] = {
      isIdentity,
      rows: rows as ArrayLike<number> as ArrayLike<AtomRow>,
    });
  }

  /** What a file gives for each row of the model (`getAtomRows`), in the model's order of atoms. */
  export function orderByAtoms<T>(model: Model, values: Column<T>): Column<T> {
    const { isIdentity, rows } = getAtomRows(model);
    return isIdentity ? values : Column.view(values, rows);
  }

  /** The order of a frame's atoms as the model has them; none where it is the file's. */
  function getFrameOrdering(model: Model): ArrayLike<number> | undefined {
    const { isIdentity, rows } = getAtomRows(model);
    return isIdentity ? undefined : rows;
  }

  export function trajectoryFromModelAndCoordinates(model: Model, coordinates: Coordinates): Trajectory {
    return new ArrayTrajectory(_trajectoryFromModelAndCoordinates(model, coordinates));
  }

  export function trajectoryFromTopologyAndCoordinates(topology: Topology, coordinates: Coordinates): Task<Trajectory> {
    return Task.create('Create Trajectory', async (ctx) => {
      const models = await createModels(topology.basic, topology.sourceData, ctx);
      if (models.frameCount === 0) throw new Error('found no model');
      const model = models.representative;
      const trajectory = _trajectoryFromModelAndCoordinates(model, coordinates);

      const coarseGrained = isCoarseGrained(model);
      const bondData = { pairs: topology.bonds, count: model.atomicHierarchy.atoms._rowCount };
      const indexPairBonds = IndexPairBonds.fromData(
        bondData,
        coarseGrained ? { maxDistance: CoarseGrainedListedBondMaxDistance } : undefined,
      );

      let index = 0;
      for (const m of trajectory) {
        IndexPairBonds.Provider.set(m, indexPairBonds);
        TrajectoryInfo.set(m, { index: index++, size: trajectory.length });
        CoarseGrained.set(m, coarseGrained);
      }
      return new ArrayTrajectory(trajectory);
    });
  }

  export function getAtomicConformationFromFrame(model: Model, frame: Frame) {
    return Coordinates.getAtomicConformation(
      frame,
      {
        atomId: model.atomicConformation.atomId,
        occupancy: model.atomicConformation.occupancy,
        B_iso_or_equiv: model.atomicConformation.B_iso_or_equiv,
      },
      getFrameOrdering(model),
    );
  }

  const CenterProp = '__Center__';
  export function getCenter(model: Model): Vec3 {
    if (model._dynamicPropertyData[CenterProp]) return model._dynamicPropertyData[CenterProp];
    const center = calcModelCenter(model.atomicConformation, model.coarseConformation);
    model._dynamicPropertyData[CenterProp] = center;
    return center;
  }

  const AtomicRadiiProp = '__AtomicRadii__';
  /** Get array of atomic radii for all atoms in the model (cached). */
  export function getAtomicRadii(model: Model): Float32Array {
    if (model._staticPropertyData[AtomicRadiiProp]) return model._staticPropertyData[AtomicRadiiProp];
    const nAtoms = model.atomicHierarchy.atoms._rowCount;
    const { atomicNumber } = model.atomicHierarchy.derived.atom;
    const radii = new Float32Array(nAtoms);
    for (let i = 0; i < nAtoms; i++) {
      radii[i] = VdwRadiusOfNumber(atomicNumber[i]);
    }
    model._staticPropertyData[AtomicRadiiProp] = radii;
    return radii;
  }

  const InvertedAtomSrcIndexProp = '__InvertedAtomSrcIndex__';
  /** The atom at each row of the model (`getAtomRows`, cached). */
  export function getInvertedAtomSourceIndex(model: Model): {
    isIdentity: boolean;
    invertedIndex: ArrayLike<ElementIndex>;
  } {
    const cached = model._staticPropertyData[InvertedAtomSrcIndexProp];
    if (cached) return cached;
    const { isIdentity, rows } = getAtomRows(model);
    const atoms = new Int32Array(rows.length);
    for (let i = 0, il = rows.length; i < il; i++) atoms[rows[i]] = i;
    const invertedIndex = atoms as unknown as ArrayLike<ElementIndex>;
    return (model._staticPropertyData[InvertedAtomSrcIndexProp] = { isIdentity, invertedIndex });
  }

  const TrajectoryInfoProp = '__TrajectoryInfo__';
  export type TrajectoryInfo = { readonly index: number; readonly size: number };
  export const TrajectoryInfo = {
    get(model: Model): TrajectoryInfo {
      return model._dynamicPropertyData[TrajectoryInfoProp] || { index: 0, size: 1 };
    },
    set(model: Model, trajectoryInfo: TrajectoryInfo) {
      return (model._dynamicPropertyData[TrajectoryInfoProp] = trajectoryInfo);
    },
  };

  const FrameTimeProp = '__FrameTime__';
  export type FrameTime = Time & {
    /** The simulation step, when the file says */
    readonly step?: number;
  };
  /** When a frame from coordinates was saved, as its file says (`Frame.time`); undefined for other models. */
  export const FrameTime = {
    get(model: Model): FrameTime | undefined {
      return model._dynamicPropertyData[FrameTimeProp];
    },
    set(model: Model, time: FrameTime) {
      return (model._dynamicPropertyData[FrameTimeProp] = time);
    },
  };

  const VelocitiesProp = '__Velocities__';
  export type Velocities = NonNullable<Frame['velocities']>;
  /** The atoms' velocities in Å/ps, when the file has them: a frame's from coordinates (`Frame.velocities`), GRO's. */
  export const Velocities = {
    get(model: Model): Velocities | undefined {
      return (model._dynamicPropertyData[VelocitiesProp] as (() => Velocities) | undefined)?.();
    },
    set(model: Model, get: () => Velocities) {
      model._dynamicPropertyData[VelocitiesProp] = get;
    },
  };

  const ForcesProp = '__Forces__';
  export type Forces = NonNullable<Frame['forces']>;
  /** The forces on the atoms in a frame from coordinates, in kcal/mol/Å, when its file has them (`Frame.forces`). */
  export const Forces = {
    get(model: Model): Forces | undefined {
      return (model._dynamicPropertyData[ForcesProp] as (() => Forces) | undefined)?.();
    },
    set(model: Model, get: () => Forces) {
      model._dynamicPropertyData[ForcesProp] = get;
    },
  };

  const UnwrappedConformationProp = '__UnwrappedConformation__';
  /**
   * A frame's coordinates as the atoms moved, not wrapped into the box, when its file gives them beside the wrapped
   * ones (LAMMPS image flags): a frame made whole or without jumps uses them (`ModelPeriodicity`). Made when first asked.
   */
  export const UnwrappedConformation = {
    get(model: Model): AtomicConformation | undefined {
      return (model._dynamicPropertyData[UnwrappedConformationProp] as (() => AtomicConformation) | undefined)?.();
    },
    set(model: Model, get: () => AtomicConformation) {
      model._dynamicPropertyData[UnwrappedConformationProp] = get;
    },
  };

  const PeriodicBoxProp = '__PeriodicBox__';
  /**
   * A frame's simulation box, set by the readers of simulation output (frames from coordinates with a cell, GRO):
   * what the frame's coordinates repeat on. Not a crystal's cell (`ModelSymmetry`), which is never made whole.
   */
  export const PeriodicBox = {
    get(model: Model): PeriodicBoxData | undefined {
      return model._dynamicPropertyData[PeriodicBoxProp];
    },
    set(model: Model, box: PeriodicBoxData) {
      return (model._dynamicPropertyData[PeriodicBoxProp] = box);
    },
  };

  /**
   * The frame with other atomic coordinates (and ranges, when given): a new model with the frame's topology and what
   * its reader set (trajectory info, symmetry, box, index pair bonds), without what was computed from its coordinates.
   */
  export function withAtomicConformation(
    model: Model,
    conformation: AtomicConformation,
    atomicRanges?: AtomicRanges,
  ): Model {
    const dynamic = Object.assign(Object.create(null), model._dynamicPropertyData);
    delete dynamic[CenterProp];
    return {
      ...model,
      id: UUID.create22(),
      atomicConformation: conformation,
      atomicRanges: atomicRanges ?? model.atomicRanges,
      _dynamicPropertyData: dynamic,
    };
  }

  const AsymIdCountProp = '__AsymIdCount__';
  export type AsymIdCount = { readonly auth: number; readonly label: number };
  export const AsymIdCount = {
    get(model: Model): AsymIdCount {
      if (model._dynamicPropertyData[AsymIdCountProp]) return model._dynamicPropertyData[AsymIdCountProp];
      const asymIdCount = getAsymIdCount(model);
      model._dynamicPropertyData[AsymIdCountProp] = asymIdCount;
      return asymIdCount;
    },
  };

  export type AsymIdOffset = { auth: number; label: number };
  export const AsymIdOffset = CustomModelProperty.createSimple<AsymIdOffset>('asym_id_offset', 'static');

  export type Index = number;
  export const Index = CustomModelProperty.createSimple<Index>('index', 'static');

  export type MaxIndex = number;
  export const MaxIndex = CustomModelProperty.createSimple<MaxIndex>('max_index', 'static');

  /** A model's number in its file, by which the file's other data names it; a frame's is that of the model it moves. */
  export function getNumInFile(model: Model): number {
    return model.modelNumInFile ?? model.modelNum;
  }

  export function getRoot(model: Model) {
    return model.parent || model;
  }

  export function areHierarchiesEqual(a: Model, b: Model) {
    return a.atomicHierarchy === b.atomicHierarchy && a.coarseHierarchy === b.coarseHierarchy;
  }

  const CoordinatesHistoryProp = '__CoordinatesHistory__';
  export type CoordinatesHistory = {
    areEqual(elements: SortedArray<ElementIndex>, kind: Unit.Kind, model: Model): boolean;
  };
  export const CoordinatesHistory = {
    get(model: Model): CoordinatesHistory | undefined {
      return model._staticPropertyData[CoordinatesHistoryProp];
    },
    set(model: Model, coordinatesHistory: CoordinatesHistory) {
      return (model._staticPropertyData[CoordinatesHistoryProp] = coordinatesHistory);
    },
  };

  const CoarseGrainedProp = '__CoarseGrained__';
  export const CoarseGrained = {
    get(model: Model): boolean | undefined {
      return model._staticPropertyData[CoarseGrainedProp];
    },
    set(model: Model, coarseGrained: boolean) {
      return (model._staticPropertyData[CoarseGrainedProp] = coarseGrained);
    },
  };
  /**
   * Mark as coarse grained if any of the following conditions are met:
   * - has typical coarse grained atom names (BB, SC1)
   * - has less than three times as many atoms as polymer residues (C-alpha only models)
   * - has no standard sidechain atoms
   */
  export function isCoarseGrained(model: Model): boolean {
    let coarseGrained = CoarseGrained.get(model);
    if (coarseGrained === undefined) {
      let polymerResidueCount = 0;
      let polymerDirectionCount = 0;
      const { polymerType, directionToElementIndex } = model.atomicHierarchy.derived.residue;
      for (let i = 0; i < polymerType.length; ++i) {
        if (polymerType[i] !== PolymerType.NA) {
          polymerResidueCount += 1;
          if (directionToElementIndex[i] !== -1) polymerDirectionCount += 1;
        }
      }

      // check for coarse grained & trace atom names
      let hasBB = false,
        hasSC1 = false,
        hasTrace = false;
      const { label_atom_id, _rowCount: atomCount } = model.atomicHierarchy.atoms;
      for (let i = 0; i < atomCount; ++i) {
        const atomName = label_atom_id.value(i);
        if (!hasBB && atomName === 'BB') hasBB = true;
        if (!hasSC1 && atomName === 'SC1') hasSC1 = true;
        if (!hasTrace && TraceAtoms.has(atomName)) hasTrace = true;
        if (hasBB && hasSC1 && hasTrace) break;
      }

      coarseGrained = false;
      if (atomCount > 0 && polymerResidueCount > 0) {
        if (hasBB && hasSC1) {
          coarseGrained = true;
        } else if (atomCount / polymerResidueCount < 3) {
          coarseGrained = true;
        } else if (polymerDirectionCount === 0 && hasTrace) {
          coarseGrained = true;
        }
      }
      CoarseGrained.set(model, coarseGrained);
    }
    return coarseGrained;
  }

  //

  export function hasCarbohydrate(model: Model): boolean {
    return model.properties.saccharideComponentMap.size > 0;
  }

  export function hasProtein(model: Model): boolean {
    const { subtype } = model.entities;
    for (let i = 0, il = subtype.rowCount; i < il; ++i) {
      if (subtype.value(i).startsWith('polypeptide')) return true;
    }
    return false;
  }

  export function hasNucleic(model: Model): boolean {
    const { subtype } = model.entities;
    for (let i = 0, il = subtype.rowCount; i < il; ++i) {
      const s = subtype.value(i);
      if (s.endsWith('ribonucleotide hybrid') || s.endsWith('ribonucleotide')) return true;
    }
    return false;
  }

  export function isFromPdbArchive(model: Model): boolean {
    if (!MmcifFormat.is(model.sourceData)) return false;
    const { db } = model.sourceData.data;
    for (let i = 0, il = db.database_2.database_id.rowCount; i < il; ++i) {
      if (db.database_2.database_id.value(i) === 'pdb') return true;
    }
    return false;
  }

  export function hasPdbId(model: Model): boolean {
    if (!MmcifFormat.is(model.sourceData)) return false;
    return pdbId(model.entryId) !== undefined;
  }

  export function hasSecondaryStructure(model: Model): boolean {
    if (MmcifFormat.is(model.sourceData)) {
      const { db } = model.sourceData.data;
      return db.struct_conf.id.isDefined || db.struct_sheet_range.id.isDefined;
    } else {
      return ModelSecondaryStructure.Provider.isApplicable(model);
    }
  }

  const tmpAngles90 = Vec3.create(1.5707963, 1.5707963, 1.5707963); // in radians
  const tmpLengths1 = Vec3.create(1, 1, 1);
  export function hasCrystalSymmetry(model: Model): boolean {
    const spacegroup = ModelSymmetry.Provider.get(model)?.spacegroup;
    return (
      !!spacegroup &&
      !(
        spacegroup.num === 1 &&
        Vec3.equals(spacegroup.cell.anglesInRadians, tmpAngles90) &&
        Vec3.equals(spacegroup.cell.size, tmpLengths1)
      )
    );
  }

  export function isFromXray(model: Model): boolean {
    if (!MmcifFormat.is(model.sourceData)) return false;
    const { db } = model.sourceData.data;
    for (let i = 0; i < db.exptl.method.rowCount; i++) {
      const v = db.exptl.method.value(i).toUpperCase();
      if (v.indexOf('DIFFRACTION') >= 0) return true;
    }
    return false;
  }

  export function isFromEm(model: Model): boolean {
    if (!MmcifFormat.is(model.sourceData)) return false;
    const { db } = model.sourceData.data;
    for (let i = 0; i < db.exptl.method.rowCount; i++) {
      const v = db.exptl.method.value(i).toUpperCase();
      if (v.indexOf('MICROSCOPY') >= 0) return true;
    }
    return false;
  }

  export function isFromNmr(model: Model): boolean {
    if (!MmcifFormat.is(model.sourceData)) return false;
    const { db } = model.sourceData.data;
    for (let i = 0; i < db.exptl.method.rowCount; i++) {
      const v = db.exptl.method.value(i).toUpperCase();
      if (v.indexOf('NMR') >= 0) return true;
    }
    return false;
  }

  export function isExperimental(model: Model): boolean {
    if (!MmcifFormat.is(model.sourceData)) return false;
    const { db } = model.sourceData.data;
    for (let i = 0; i < db.struct.pdbx_structure_determination_methodology.rowCount; i++) {
      if (db.struct.pdbx_structure_determination_methodology.value(i).toLowerCase() === 'experimental') return true;
    }
    return false;
  }

  export function isIntegrative(model: Model): boolean {
    if (!MmcifFormat.is(model.sourceData)) return false;
    const { db } = model.sourceData.data;
    for (let i = 0; i < db.struct.pdbx_structure_determination_methodology.rowCount; i++) {
      if (db.struct.pdbx_structure_determination_methodology.value(i).toLowerCase() === 'integrative') return true;
    }
    return false;
  }

  export function isComputational(model: Model): boolean {
    if (!MmcifFormat.is(model.sourceData)) return false;
    const { db } = model.sourceData.data;
    for (let i = 0; i < db.struct.pdbx_structure_determination_methodology.rowCount; i++) {
      if (db.struct.pdbx_structure_determination_methodology.value(i).toLowerCase() === 'computational') return true;
    }
    return false;
  }

  export function hasXrayMap(model: Model): boolean {
    if (!MmcifFormat.is(model.sourceData)) return false;
    // Check exprimental method to exclude models solved with
    // 'ELECTRON CRYSTALLOGRAPHY' which also have structure factors
    if (!isFromXray(model)) return false;
    const { db } = model.sourceData.data;
    const { status_code_sf } = db.pdbx_database_status;
    return status_code_sf.isDefined && status_code_sf.value(0) === 'REL';
  }

  /**
   * Also checks for `content_type` of 'associated EM volume' to exclude cases
   * like 6TEK which are solved with 'X-RAY DIFFRACTION' but have an related
   * EMDB entry of type 'other EM volume'.
   */
  export function hasEmMap(model: Model): boolean {
    if (!MmcifFormat.is(model.sourceData)) return false;
    const { db } = model.sourceData.data;
    const { db_name, content_type } = db.pdbx_database_related;
    for (let i = 0, il = db.pdbx_database_related._rowCount; i < il; ++i) {
      if (db_name.value(i).toUpperCase() === 'EMDB' && content_type.value(i) === 'associated EM volume') {
        return true;
      }
    }
    return false;
  }

  export function hasDensityMap(model: Model): boolean {
    if (!MmcifFormat.is(model.sourceData)) return false;
    return hasXrayMap(model) || hasEmMap(model);
  }

  export function probablyHasDensityMap(model: Model): boolean {
    if (!MmcifFormat.is(model.sourceData)) return false;
    if (Model.isIntegrative(model)) return false;
    const { db } = model.sourceData.data;
    return (
      hasDensityMap(model) ||
      // check if from pdb archive but missing relevant meta data
      (hasPdbId(model) &&
        (!db.exptl.method.isDefined ||
          (isFromXray(model) &&
            (!db.pdbx_database_status.status_code_sf.isDefined ||
              db.pdbx_database_status.status_code_sf.valueKind(0) === Column.ValueKinds.Unknown)) ||
          (isFromEm(model) && !db.pdbx_database_related.db_name.isDefined)))
    );
  }
}
