/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Ccp4File } from '@molstar/io/reader/ccp4/schema';
import type { CifFile } from '@molstar/io/reader/cif';
import type { ArtiatomiEmFile } from '@molstar/io/reader/artiatomi/em';
import type { CryoEtDataPortalNdjsonFile } from '@molstar/io/reader/cryoet/ndjson';
import type { SimulariumFile } from '@molstar/io/reader/simularium/schema';
import type { MtzFile } from '@molstar/io/reader/mtz/schema';
import type { XscFile } from '@molstar/io/reader/xsc/parser';
import type { DcdFile } from '@molstar/io/reader/dcd/parser';
import type { DynamoTblFile } from '@molstar/io/reader/dynamo/tbl';
import type { Dsn6File } from '@molstar/io/reader/dsn6/schema';
import type { PlyFile } from '@molstar/io/reader/ply/schema';
import type { ObjFile } from '@molstar/io/reader/obj/schema';
import type { VtpFile } from '@molstar/io/reader/vtp/schema';
import type { PsfFile } from '@molstar/io/reader/psf/parser';
import type { ParticleList } from '@molstar/model/model/particles/particle-list';
import type { ParticleTrajectory } from '@molstar/model/model/particles/particle-trajectory';
import type { ParticleTileSet } from '@molstar/model/model/particles/particle-tiles';
import type { ParticleTileLoader } from '@molstar/model/model/particles/particle-tile-loader';
import type { ShapeProvider } from '@molstar/graphics/geo/shape/provider';
import type {
  Coordinates as _Coordinates,
  Model as _Model,
  Structure as _Structure,
  Trajectory as _Trajectory,
  StructureElement,
  Topology as _Topology,
} from '@molstar/model/model/structure';
import type { Volume as _Volume } from '@molstar/model/model/volume';
import type { PluginBehavior } from '@molstar/engine/behavior/behavior';
import type { Representation } from '@molstar/graphics/repr/representation';
import type { ShapeRepresentation } from '@molstar/graphics/repr/shape/representation';
import type {
  StructureRepresentation,
  StructureRepresentationState,
} from '@molstar/graphics/repr/structure/representation';
import type { VolumeRepresentation } from '@molstar/graphics/repr/volume/representation';
import type { ParticleRepresentation } from '@molstar/graphics/repr/particles/representation';
import { StateObject, StateTransformer } from '@molstar/core/state';
import type { CubeFile } from '@molstar/io/reader/cube/parser';
import type { DxFile } from '@molstar/io/reader/dx/parser';
import type { Color } from '@molstar/core/util/color/color';
import type { Asset } from '@molstar/core/util/assets';
import type { PrmtopFile } from '@molstar/io/reader/prmtop/parser';
import type { TopFile } from '@molstar/io/reader/top/parser';
import { StringLike } from '@molstar/core/util/string-like';
import { Sniffable } from '@molstar/core/util/sniffable';
import { type DataResponse, type DataType, decodeData } from '@molstar/core/util/data-source';
import { utf8Encode, utf8ReadLong } from '@molstar/core/util/utf8';
import type { RuntimeContext } from '@molstar/core/task';

export type TypeClass = 'root' | 'data' | 'prop';

export namespace PluginStateObject {
  export type Any = StateObject<any, TypeInfo>;

  export type TypeClass = 'Root' | 'Group' | 'Data' | 'Object' | 'Representation3D' | 'Behavior';
  export interface TypeInfo {
    name: string;
    typeClass: TypeClass;
  }

  export const Create = StateObject.factory<TypeInfo>();

  export function isRepresentation3D(o?: Any): o is StateObject<Representation3DData<Representation.Any>, TypeInfo> {
    return !!o && o.type.typeClass === 'Representation3D';
  }

  export function isBehavior(o?: Any): o is StateObject<PluginBehavior, TypeInfo> {
    return !!o && o.type.typeClass === 'Behavior';
  }

  export interface Representation3DData<T extends Representation.Any, S = any> {
    repr: T;
    sourceData: S;
  }
  export function CreateRepresentation3D<T extends Representation.Any, S = any>(type: { name: string }) {
    return Create<Representation3DData<T, S>>({ ...type, typeClass: 'Representation3D' });
  }

  export function CreateBehavior<T extends PluginBehavior>(type: { name: string }) {
    return Create<T>({ ...type, typeClass: 'Behavior' });
  }

  export class Root extends Create({ name: 'Root', typeClass: 'Root' }) {}
  export class Group extends Create({ name: 'Group', typeClass: 'Group' }) {}

  export namespace Data {
    export class String extends Create<StringLike>({ name: 'String Data', typeClass: 'Data' }) {}
    export class Binary extends Create<Uint8Array<ArrayBuffer>>({ name: 'Binary Data', typeClass: 'Data' }) {}

    /**
     * The body of a `Download`, a `ReadFile` or a `DownloadBlob` entry: read eagerly, the form chosen by the reader,
     * like a `fetch` `Response`. Unlike one, it reads any number of times, in any form.
     *
     * One form at a time (`_spec/README.md` §2): the bytes as read (shared with the asset manager), or the text once a
     * reader asks for it. `text` decodes once, keeps the string and lets go of the bytes (the asset manager too, through
     * `onText`), so a text format holds one copy; `bytes` after that encodes the text again (a copy; the body holds
     * bytes again). The `header` (the first 64 KiB) and the sniffs work on either form and change neither.
     */
    export class ResponseBody implements Sniffable {
      private _bytes: Uint8Array<ArrayBuffer> | undefined;
      private _text: StringLike | undefined;
      private readonly onText: (() => void) | undefined;
      /** The first bytes (`Sniffable.HeaderBytes`), kept whichever form the rest is held in. */
      readonly header: Uint8Array;

      /** Which form the body holds. */
      get form(): 'bytes' | 'text' {
        return this._bytes ? 'bytes' : 'text';
      }

      /** The bytes themselves, not a copy: read-only (a reader that writes copies them first). */
      get bytes(): Uint8Array<ArrayBuffer> {
        if (!this._bytes) {
          this._bytes = utf8Encode(this._text!) as Uint8Array<ArrayBuffer>;
          this._text = undefined;
        }
        return this._bytes;
      }

      get heldBytes(): Uint8Array | undefined {
        return this._bytes;
      }

      /** The text (UTF-8; past the string limit a `ChunkedBigString`): decoded once, then held instead of the bytes. */
      textNow(): StringLike {
        if (this._text === undefined) {
          this._text = utf8ReadLong(this._bytes!);
          this._bytes = undefined;
          this.onText?.();
        }
        return this._text;
      }

      async text(ctx: RuntimeContext): Promise<StringLike> {
        return this.textNow();
      }

      /** The data as `type`: `'string'` is `text`, `'binary'` a copy of the bytes, the others decode the held form. */
      async read<T extends DataType>(ctx: RuntimeContext, type: T): Promise<DataResponse<T>> {
        if (type === 'string') return this.textNow() as DataResponse<T>;
        if (type === 'binary') return this.bytes.slice() as DataResponse<T>;
        if (type === 'json' && this._text !== undefined) return JSON.parse(StringLike.toString(this._text));
        return decodeData(ctx, this.bytes, type);
      }

      json(ctx: RuntimeContext): Promise<any> {
        return this.read(ctx, 'json');
      }

      sniffBytes(needle: ArrayLike<number> | string, offset?: number): boolean {
        return Sniffable.headerHas(this.header, needle, offset);
      }

      sniffText(needle: string, where?: 'anywhere' | 'start'): boolean {
        return this._bytes
          ? Sniffable.searchBytes(this._bytes, needle, where)
          : Sniffable.searchText(this._text!, needle, where);
      }

      /** `onText`: the holder of the bytes lets go of them when the body turns to text (`Download`'s asset). */
      constructor(bytes: Uint8Array<ArrayBuffer>, options?: { onText?: () => void }) {
        this._bytes = bytes;
        this.header = bytes.slice(0, Sniffable.HeaderBytes);
        this.onText = options?.onText;
      }
    }
    export class Response extends Create<ResponseBody>({ name: 'Response Data', typeClass: 'Data' }) {}

    /**
     * The text of String Data, of Binary Data or of a response (UTF-8; a response decodes once and then holds the text):
     * what a text parser reads, whichever of the three it is given (`_spec/README.md` §2).
     */
    export async function readText(ctx: RuntimeContext, o: String | Binary | Response): Promise<StringLike> {
      if (o instanceof Response) return o.data.text(ctx);
      return o instanceof Binary ? utf8ReadLong(o.data) : o.data;
    }

    /**
     * The bytes of Binary Data, of a response or of String Data (UTF-8): what a binary parser reads. A response's are
     * shared and read-only, so a reader that writes into its input or keeps views of it in its result asks for a
     * `copy`.
     */
    export function readBytes(o: String | Binary | Response, options?: { copy?: boolean }): Uint8Array<ArrayBuffer> {
      if (o instanceof Response) return options?.copy ? o.data.bytes.slice() : o.data.bytes;
      return o instanceof Binary ? o.data : (utf8Encode(o.data) as Uint8Array<ArrayBuffer>);
    }

    export type BlobEntry = { id: string } & (
      | { kind: 'string'; data: string }
      | { kind: 'binary'; data: Uint8Array<ArrayBuffer> }
    );
    export type BlobData = BlobEntry[];
    export class Blob extends Create<BlobData>({ name: 'Data Blob', typeClass: 'Data' }) {}

    /** The entries of a `DownloadBlob` with `asResponse`: each a response body, the reader chooses its form. */
    export type ResponseBlobEntry = { id: string; data: ResponseBody };
    export class ResponseBlob extends Create<ResponseBlobEntry[]>({ name: 'Response Blob', typeClass: 'Data' }) {}
  }

  export namespace Format {
    export class Json extends Create<any>({ name: 'JSON Data', typeClass: 'Data' }) {}
    export class Cif extends Create<CifFile>({ name: 'CIF File', typeClass: 'Data' }) {}
    export class ArtiatomiEm extends Create<ArtiatomiEmFile>({ name: 'Artiatomi EM File', typeClass: 'Data' }) {}
    export class DynamoTbl extends Create<DynamoTblFile>({ name: 'Dynamo TBL File', typeClass: 'Data' }) {}
    export class CryoEtDataPortalNdjson extends Create<CryoEtDataPortalNdjsonFile>({
      name: 'CryoET Data Portal NDJSON File',
      typeClass: 'Data',
    }) {}
    export class Simularium extends Create<SimulariumFile>({ name: 'Simularium File', typeClass: 'Data' }) {}
    export class Cube extends Create<CubeFile>({ name: 'Cube File', typeClass: 'Data' }) {}
    export class Psf extends Create<PsfFile>({ name: 'PSF File', typeClass: 'Data' }) {}
    export class Prmtop extends Create<PrmtopFile>({ name: 'PRMTOP File', typeClass: 'Data' }) {}
    export class Top extends Create<TopFile>({ name: 'TOP File', typeClass: 'Data' }) {}
    export class Ply extends Create<PlyFile>({ name: 'PLY File', typeClass: 'Data' }) {}
    export class Obj extends Create<ObjFile>({ name: 'OBJ File', typeClass: 'Data' }) {}
    export class Vtp extends Create<VtpFile>({ name: 'VTP File', typeClass: 'Data' }) {}
    export class Ccp4 extends Create<Ccp4File>({ name: 'CCP4/MRC/MAP File', typeClass: 'Data' }) {}
    export class Dsn6 extends Create<Dsn6File>({ name: 'DSN6/BRIX File', typeClass: 'Data' }) {}
    export class Dx extends Create<DxFile>({ name: 'DX File', typeClass: 'Data' }) {}
    export class Mtz extends Create<MtzFile>({ name: 'MTZ File', typeClass: 'Data' }) {}
    /** A NAMD extended system file: the periodic boxes of a DCD's frames (`CoordinatesWithBoxes`) */
    export class Xsc extends Create<XscFile>({ name: 'NAMD XSC File', typeClass: 'Data' }) {}

    export type BlobEntry = { id: string } & (
      | { kind: 'json'; data: unknown }
      | { kind: 'string'; data: string }
      | { kind: 'binary'; data: Uint8Array<ArrayBuffer> }
      | { kind: 'cif'; data: CifFile }
      | { kind: 'pdb'; data: CifFile }
      | { kind: 'gro'; data: CifFile }
      | { kind: 'dcd'; data: DcdFile }
      | { kind: 'ccp4'; data: Ccp4File }
      | { kind: 'dsn6'; data: Dsn6File }
      | { kind: 'dx'; data: DxFile }
      | { kind: 'ply'; data: PlyFile }
      // For non-build in extensions
      | { kind: 'custom'; data: unknown; tag: string }
    );
    export type BlobData = BlobEntry[];
    export class Blob extends Create<BlobData>({ name: 'Format Blob', typeClass: 'Data' }) {}
  }

  export namespace Molecule {
    export class Coordinates extends Create<_Coordinates>({ name: 'Coordinates', typeClass: 'Object' }) {}
    export class Topology extends Create<_Topology>({ name: 'Topology', typeClass: 'Object' }) {}
    export class Model extends Create<_Model>({ name: 'Model', typeClass: 'Object' }) {}
    export class Trajectory extends Create<_Trajectory>({ name: 'Trajectory', typeClass: 'Object' }) {}
    export class Structure extends Create<_Structure>({ name: 'Structure', typeClass: 'Object' }) {}

    export namespace Structure {
      export class Representation3D extends CreateRepresentation3D<StructureRepresentation<any>, _Structure>({
        name: 'Structure 3D',
      }) {}

      export interface Representation3DStateData {
        repr: StructureRepresentation<any>;
        /** used to restore state when the obj is removed */
        initialState: Partial<StructureRepresentationState>;
        state: Partial<StructureRepresentationState>;
        info?: unknown;
      }
      export class Representation3DState extends Create<Representation3DStateData>({
        name: 'Structure 3D State',
        typeClass: 'Object',
      }) {}

      export interface SelectionEntry {
        key: string;
        structureRef: string;
        groupId?: string;
        loci: StructureElement.Loci;
      }
      export class Selections extends Create<ReadonlyArray<SelectionEntry>>({
        name: 'Selections',
        typeClass: 'Object',
      }) {}
    }
  }

  export namespace Volume {
    export interface LazyInfo {
      url: string | Asset.Url;
      isBinary: boolean;
      format: string;
      entryId?: string | string[];
      isovalues: {
        type: 'absolute' | 'relative';
        value: number;
        color: Color;
        alpha?: number;
        volumeIndex?: number;
      }[];
    }

    export class Data extends Create<_Volume>({ name: 'Volume', typeClass: 'Object' }) {}
    export class Lazy extends Create<LazyInfo>({ name: 'Lazy Volume', typeClass: 'Object' }) {}
    export class Representation3D extends CreateRepresentation3D<VolumeRepresentation<any>, _Volume>({
      name: 'Volume 3D',
    }) {}
  }

  export namespace Shape {
    export class Provider extends Create<ShapeProvider<any, any, any>>({
      name: 'Shape Provider',
      typeClass: 'Object',
    }) {}
    export class Representation3D extends CreateRepresentation3D<ShapeRepresentation<any, any, any>, unknown>({
      name: 'Shape 3D',
    }) {}
  }

  export namespace Particle {
    export class Trajectory extends Create<ParticleTrajectory>({ name: 'Particle Trajectory', typeClass: 'Object' }) {}
    export class List extends Create<ParticleList>({ name: 'Particle List', typeClass: 'Object' }) {}
    /** a particle list in tiles loaded on demand: the set and its loader (the tiles' and targets' states, one a set) */
    export class TileSet extends Create<{ readonly set: ParticleTileSet; readonly loader: ParticleTileLoader }>({
      name: 'Particle Tile Set',
      typeClass: 'Object',
    }) {}
    export class Representation3D extends CreateRepresentation3D<ParticleRepresentation<any>, ParticleList>({
      name: 'Particle 3D',
    }) {}
  }
}

export namespace PluginStateTransform {
  export const CreateBuiltIn = StateTransformer.factory('ms-plugin');
  export const BuiltIn = StateTransformer.builderFactory('ms-plugin');
}
