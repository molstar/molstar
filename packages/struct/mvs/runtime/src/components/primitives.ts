/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Adam Midlik <midlik@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { BaseGeometry } from '@molstar/graphics/geo/geometry/base';
import { Lines } from '@molstar/graphics/geo/geometry/lines/lines';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { Text } from '@molstar/graphics/geo/geometry/text/text';
import { withFontAtlasFonts } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { StringLike } from '@molstar/core/util/string-like';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import { Shape } from '@molstar/model/model/shape';
import { PluginStateObject as SO } from '@molstar/engine/state/objects';
import { PluginContext } from '@molstar/engine/context';
import { ShapeRepresentation } from '@molstar/graphics/repr/shape/representation';
import { StateObject, StateTransformer } from '@molstar/core/state';
import { Task } from '@molstar/core/task';
import { Asset } from '@molstar/core/util/assets';
import { Clip } from '@molstar/core/util/clip';
import { MarkerActions } from '@molstar/core/util/marker-action';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { capitalize } from '@molstar/core/util/string';
import { deepEqual, isDefined } from '@molstar/core/util/object';
import { collectMVSReferences, decodeColor } from '@molstar/mvs/helpers/utils';
import { addParamDefaults } from '@molstar/mvs-builder/tree/generic/params-schema';
import { treeValidationIssues } from '@molstar/mvs-builder/tree/generic/tree-validation';
import type { MolstarNode, MolstarNodeParams, MolstarSubtree } from '@molstar/mvs/tree/molstar/molstar-tree';
import { MVSTreeSchema } from '@molstar/mvs-builder/tree/mvs/mvs-tree';
import { MVSTransform } from './annotation-structure-component.js';
import {
  getShapeSignatures,
  registerShapeGeometry,
  registerTransformSignatures,
} from '@molstar/engine/state/precompile';
import type { PrimitivesParams, MVSPrimitiveShapeSourceData, PrimitiveBuilderContext } from './primitive-context.js';
import { hasPrimitiveKind } from './primitive-kinds.js';
import { positionsIn, findPositions } from './primitive-positions.js';
import {
  DefaultLabelParams,
  buildPrimitiveMesh,
  buildPrimitiveLines,
  buildPrimitiveLabels,
} from './primitive-shapes.js';

export { getPrimitiveStructureRefs, type PrimitiveShapeKind } from './primitive-kinds.js';
export { type PrimitivePoint, type PrimitiveReading, readPrimitives } from './primitive-reading.js';
export type { MVSPrimitiveShapeSourceData, PrimitiveBuilderContext };

export class MVSPrimitivesData extends SO.Create<PrimitiveBuilderContext>({
  name: 'Primitive Data',
  typeClass: 'Object',
}) {}
export class MVSPrimitiveShapes extends SO.Create<{ mesh?: Shape<Mesh>; labels?: Shape<Text> }>({
  name: 'Primitive Shapes',
  typeClass: 'Object',
}) {}

export type MVSDownloadPrimitiveData = typeof MVSDownloadPrimitiveData;
export const MVSDownloadPrimitiveData = MVSTransform({
  name: 'mvs-download-primitive-data',
  display: { name: 'MVS Primitives' },
  from: [SO.Root, SO.Molecule.Structure],
  to: MVSPrimitivesData,
  params: {
    uri: PD.Url('', { isHidden: true }),
    format: PD.Text<'mvs-node-json'>('mvs-node-json', { isHidden: true }),
  },
})({
  apply({ a, params, cache }, plugin: PluginContext) {
    return Task.create('Download Primitive Data', async (ctx) => {
      const url = Asset.getUrlAsset(plugin.managers.asset, params.uri);
      const asset = await plugin.managers.asset.resolve(url, 'string').runInContext(ctx);
      const node = JSON.parse(StringLike.toString(asset.data)) as MolstarSubtree<'primitives'>;
      const validationIssues = treeValidationIssues(MVSTreeSchema, node, { anyRoot: true });
      if (validationIssues) {
        throw new Error(`Invalid primitive data from ${params.uri}:\n${validationIssues.join('\n')}`);
      }
      if (node.kind !== 'primitives') {
        throw new Error(`Expected primitives node from ${params.uri}, got ${node.kind}`);
      }
      // NOTE: `addParamDefaults` results are assigned to local variables (rather than being
      // used directly as object literal properties) to avoid contextual-type-driven generic
      // inference issues with TypeScript 7 (the expected `params` field type would otherwise
      // leak into the generic parameter inference for `addParamDefaults`).
      const primitivesParams = addParamDefaults<typeof MVSTreeSchema.nodes.primitives.params>(
        MVSTreeSchema.nodes.primitives.params,
        node.params || {},
      );
      const nodeWithDefaults: MolstarSubtree<'primitives'> = {
        ...node,
        params: primitivesParams,
        children: node.children?.map((child: any) => {
          if (child.kind === 'primitive') {
            const childParams = addParamDefaults<typeof MVSTreeSchema.nodes.primitive.params>(
              MVSTreeSchema.nodes.primitive.params,
              child.params || {},
            );
            return {
              ...child,
              params: childParams,
            };
          }
          return child;
        }),
      };
      (cache as any).asset = asset;
      return new MVSPrimitivesData(
        {
          node: nodeWithDefaults,
          defaultStructure: SO.Molecule.Structure.is(a) ? a.data : undefined,
          structureRefs: {},
          primitives: getPrimitives(nodeWithDefaults),
          options: { ...nodeWithDefaults.params },
          positionCache: new Map(),
          instances: getInstances(nodeWithDefaults.params),
        },
        { label: 'Primitive Data' },
      );
    });
  },
  dispose({ cache }) {
    ((cache as any)?.asset as Asset.Wrapper | undefined)?.dispose();
  },
});

/* Cannot use MolstarSubtree<'primitives'>> because information about type of children would be lost and cause TypeScript errors in dependent code */
interface PrimitivesSubtree {
  kind: 'primitives';
  params: MolstarNodeParams<'primitives'>;
  children?: {
    kind: 'primitive';
    params: MolstarNodeParams<'primitive'>;
  }[];
}

export type MVSInlinePrimitiveData = typeof MVSInlinePrimitiveData;
export const MVSInlinePrimitiveData = MVSTransform({
  name: 'mvs-inline-primitive-data',
  display: { name: 'MVS Primitives' },
  from: [SO.Root, SO.Molecule.Structure],
  to: MVSPrimitivesData,
  params: {
    node: PD.Value<PrimitivesSubtree>(
      {
        kind: 'primitives',
        params: addParamDefaults(MVSTreeSchema.nodes.primitives.params, {}),
      },
      { isHidden: true },
    ),
  },
})({
  apply({ a, params }) {
    return new MVSPrimitivesData(
      {
        node: params.node,
        defaultStructure: SO.Molecule.Structure.is(a) ? a.data : undefined,
        structureRefs: {},
        primitives: getPrimitives(params.node),
        options: { ...params.node.params },
        positionCache: new Map(),
        instances: getInstances(params.node.params),
      },
      { label: 'Primitive Data' },
    );
  },
});

export type MVSBuildPrimitiveShape = typeof MVSBuildPrimitiveShape;
export const MVSBuildPrimitiveShape = MVSTransform({
  name: 'mvs-build-primitive-shape',
  display: { name: 'MVS Primitives' },
  from: MVSPrimitivesData,
  to: SO.Shape.Provider,
  params: {
    kind: PD.Text<'mesh' | 'labels' | 'lines'>('mesh'),
    clip: PD.Value<Clip.Props | undefined>(undefined, { isHidden: true }),
  },
})({
  // (a structure moved after is measured where it is)
  followsDecorators: true,
  apply({ a, params, dependencies }, plugin: PluginContext) {
    const structureRefs = dependencies ? collectMVSReferences([SO.Molecule.Structure], dependencies) : {};
    const { positionCache, found } = positionsIn(a.data, structureRefs);
    const context: PrimitiveBuilderContext = { ...a.data, structureRefs, positionCache, found };
    return plugin.queryWork.run(function* (turns) {
      yield* findPositions(context, turns);
      return shapeOf(a, params, context);
    });
  },
});

function shapeOf(
  a: MVSPrimitivesData,
  params: { kind: 'mesh' | 'labels' | 'lines'; clip?: Clip.Props },
  context: PrimitiveBuilderContext,
): SO.Shape.Provider | typeof StateObject.Null {
  const snapshotKey = { snapshotKey: { ...SnapshotKey, defaultValue: a.data.options?.snapshot_key ?? '' } };
  const markdownCommands = {
    markdownCommands: { ...MarkdownCommands, defaultValue: a.data.node?.custom?.molstar_markdown_commands },
  };

  const label = capitalize(params.kind);
  if (params.kind === 'mesh') {
    if (!hasPrimitiveKind(a.data, 'mesh')) return StateObject.Null;

    const customMeshParams = a.data.node.custom?.molstar_mesh_params;
    return new SO.Shape.Provider(
      {
        label,
        data: context,
        params: {
          ...PD.withDefaults(Mesh.Params, {
            alpha: a.data.options?.opacity ?? 1,
            clip: params.clip,
            ...customMeshParams,
          }),
          ...snapshotKey,
          ...markdownCommands,
        },
        getShape: (_, data, __, prev: any) => buildPrimitiveMesh(data, prev?.geometry),
        geometryUtils: Mesh.Utils,
      },
      { label },
    );
  } else if (params.kind === 'labels') {
    if (!hasPrimitiveKind(a.data, 'label')) return StateObject.Null;

    const options = a.data.options;
    const bgColor = options?.label_background_color;
    const customLabelParams = a.data.node.custom?.molstar_label_params;
    return new SO.Shape.Provider(
      {
        label,
        data: context,
        params: {
          ...PD.withDefaults(DefaultLabelParams, {
            alpha: a.data.options?.label_opacity ?? 1,
            attachment: options?.label_attachment ?? 'middle-center',
            tether: options?.label_show_tether ?? false,
            tetherLength: options?.label_tether_length ?? 1,
            background: isDefined(bgColor),
            backgroundColor: isDefined(bgColor) ? decodeColor(bgColor) : undefined,
            clip: params.clip,
            ...customLabelParams,
          }),
          ...snapshotKey,
          ...markdownCommands,
        },
        getShape: (_, data, props, prev: any) =>
          withFontAtlasFonts(props, () => buildPrimitiveLabels(data, prev?.geometry, props)),
        geometryUtils: Text.Utils,
      },
      { label },
    );
  } else if (params.kind === 'lines') {
    if (!hasPrimitiveKind(a.data, 'line')) return StateObject.Null;

    const customLineParams = a.data.node.custom?.molstar_line_params;
    return new SO.Shape.Provider(
      {
        label,
        data: context,
        params: {
          ...PD.withDefaults(Lines.Params, {
            alpha: a.data.options?.opacity ?? 1,
            clip: params.clip,
            ...customLineParams,
          }),
          ...snapshotKey,
          ...markdownCommands,
        },
        getShape: (_, data, __, prev: any) => buildPrimitiveLines(data, prev?.geometry),
        geometryUtils: Lines.Utils,
      },
      { label },
    );
  }

  return StateObject.Null;
}

/** The defaults a representation's params were filled with: what of them a document's update changes. */
const FilledWith = new WeakMap<object, PD.Values>();

/** What is drawn: `params`, those left at the defaults they were filled with at the defaults `provider` has now. */
function shapeProps(provider: SO.Shape.Provider['data'], params: PD.Values, before?: PD.Values): PD.Values {
  const defaults = PD.getDefaultValues(provider.params);
  const filled = FilledWith.get(params) ?? (before && FilledWith.get(before)) ?? defaults;
  FilledWith.set(params, filled);
  const props: PD.Values = { ...defaults };
  for (const [k, v] of Object.entries(params)) if (!(k in filled && deepEqual(v, filled[k]))) props[k] = v;
  return props;
}

/** Picked where it has something to do on a click; no longer, as its geometry is (a text is not). */
function setShapePickable(
  repr: ShapeRepresentation<any, any, any>,
  provider: SO.Shape.Provider['data'],
  props: PD.Values,
) {
  if (props.snapshotKey?.trim() || props.markdownCommands)
    repr.setState({ pickable: true, markerActions: MarkerActions.Highlighting });
  else if (repr.state.markerActions === MarkerActions.Highlighting) {
    const { pickable } = provider.geometryUtils.createRenderableState(props as never);
    repr.setState({ pickable, markerActions: MarkerActions.All });
  }
}

export const MVSShapeRepresentation3D = MVSTransform({
  name: 'shape-representation-3d',
  display: '3D Representation',
  from: SO.Shape.Provider,
  to: SO.Shape.Representation3D,
  params: (a, ctx: PluginContext) => {
    return a ? a.data.params : BaseGeometry.Params;
  },
})({
  canAutoUpdate() {
    return true;
  },
  apply({ a, params }) {
    return Task.create('Shape Representation', async (ctx) => {
      const props = shapeProps(a.data, params);
      const repr = ShapeRepresentation(a.data.getShape, a.data.geometryUtils);
      await repr.createOrUpdate(props, a.data.data).runInContext(ctx);

      setShapePickable(repr, a.data, props);

      return new SO.Shape.Representation3D({ repr, sourceData: a.data }, { label: a.data.label });
    });
  },
  update({ a, b, oldParams, newParams }) {
    return Task.create('Shape Representation', async (ctx) => {
      const props = shapeProps(a.data, newParams, oldParams);
      await b.data.repr.createOrUpdate(props, a.data.data).runInContext(ctx);
      b.data.sourceData = a.data;

      setShapePickable(b.data.repr, a.data, props);

      return StateTransformer.UpdateResult.Updated;
    });
  },
});

registerShapeGeometry(MVSBuildPrimitiveShape, (params: { kind: 'mesh' | 'labels' | 'lines' }) => [
  params.kind === 'labels' ? Text.Utils : params.kind === 'lines' ? Lines.Utils : Mesh.Utils,
]);
registerTransformSignatures(MVSShapeRepresentation3D, (params, ctx) =>
  getShapeSignatures(ctx.tree.transforms.get(ctx.transform.parent), params, ctx),
);

const SnapshotKey = PD.Text('', {
  isEssential: true,
  disableInteractiveUpdates: true,
  description: 'Activate the snapshot with the provided key when clicking on the label',
});
const MarkdownCommands = PD.Value<any>(undefined, { isHidden: true });

function getPrimitives(primitives: MolstarSubtree<'primitives'>) {
  return (primitives.children ?? []).filter((c) => c.kind === 'primitive') as MolstarNode<'primitive'>[];
}

function getInstances(options: PrimitivesParams | undefined): Mat4[] | undefined {
  if (!options?.instances?.length) return undefined;
  return options.instances.map((i) => Mat4.fromArray(Mat4(), i, 0));
}
