/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Sphere3D } from '@molstar/core/math/geometry';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { niceValue } from '@molstar/core/math/misc';
import type { Color } from '@molstar/core/util/color';
import { ColorNames } from '@molstar/core/util/color/names';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Representation } from '@molstar/graphics/repr/representation';
import { ValueCell } from '@molstar/core/util/value-cell';
import { Geometry } from '@molstar/graphics/geo/geometry/geometry';
import { Lines } from '@molstar/graphics/geo/geometry/lines/lines';
import { LinesBuilder } from '@molstar/graphics/geo/geometry/lines/lines-builder';
import { getFontAtlas } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { Text } from '@molstar/graphics/geo/geometry/text/text';
import { TextBuilder } from '@molstar/graphics/geo/geometry/text/text-builder';
import * as ShapeUtils from '@molstar/graphics/geo/shape/shape';
import type { GraphicsRenderObject } from '@molstar/graphics/gl/render-object';
import type { TextValues } from '@molstar/graphics/gl/renderable/text';
import { Visual } from '@molstar/graphics/repr/visual';
import type { ICamera } from '../camera.js';
import { formatLength, type LengthUnit, LengthUnits, worldPerPixel } from './scale-length.js';
import type { ScreenHelper } from './screen-helper.js';

export { formatLength, type LengthUnit, LengthUnits, niceValue, worldPerPixel };

export const ScaleLineParams = {
  location: PD.Select('bottom-middle', PD.arrayToOptions(Representation.ScreenEdgeAnchors)),
  locationOffsetX: PD.Numeric(0),
  locationOffsetY: PD.Numeric(0),
  maxWidth: PD.Numeric(120, { min: 40, max: 400, step: 10 }, { description: 'The longest the line is (CSS pixels)' }),
  unit: PD.Select<LengthUnit>('auto', PD.objectToOptions(LengthUnits), {
    description: "The length's unit; automatic: Å, nm from 1000 Å, µm from 10000 Å",
  }),
  color: PD.Color(ColorNames.grey),
  lineWidth: PD.Numeric(2, { min: 1, max: 6, step: 0.5 }, { description: 'CSS pixels' }),
  labelSize: PD.Numeric(14, { min: 8, max: 32, step: 1 }, { description: "The label's font size (CSS pixels)" }),
  labelOutline: PD.Numeric(
    0.2,
    { min: 0, max: 0.5, step: 0.01 },
    {
      description:
        "The label's outline, of its glyphs' size, and the line's halo (0: neither): readable over any color",
    },
  ),
  labelOutlineColor: PD.Color(ColorNames.white),
};
export type ScaleLineProps = PD.Values<typeof ScaleLineParams>;

/** From the corner, inward (CSS pixels): the line's end at the corner */
const Margin = 16;
/** The line's halo on each side of it (CSS pixels), of the label's outline's color */
const Halo = 1.5;
/** The ends' ticks, up from the line (CSS pixels) */
const TickHeight = 6;

/**
 * The scale line (`camera.helper.scale`): a line on the screen layer (`ScreenHelper`, upright) as long as the largest
 * of 1, 2, 5 × 10ⁿ Å that fits `maxWidth` at the camera's target depth (exact orthographic, at the focus in
 * perspective), its length above it. Both have a halo of `labelOutlineColor` (`labelOutline` 0: none), so they are read
 * over what has their color. A line of unit length stretched along x by its transform (lines are as wide on
 * screen at any length), the label made again only when its value changes.
 */
export class ScaleLine {
  props: { name: 'on'; params: ScaleLineProps } | { name: 'off'; params: {} } = { name: 'off', params: {} };

  private lines: readonly GraphicsRenderObject[] = [];
  private label: { readonly renderObject: GraphicsRenderObject; readonly text: Text } | undefined;
  /** The value shown (Å) and the line's length (CSS pixels) */
  private value = 0;
  private length = 0;

  constructor(private readonly screen: ScreenHelper) {}

  get isEnabled() {
    return this.props.name === 'on';
  }

  /** Made here, not in a frame: a frame draws only what was compiled before it (`update` changes values only) */
  setProps(props: ScaleLine['props'] | undefined) {
    // none: off (props and states from before the scale line, e.g. `camera.helper` with `axes` only)
    props ??= { name: 'off', params: {} };
    this.props = props;
    this.lines = [];
    this.label = undefined;
    this.value = this.length = 0;
    if (props.name !== 'on') {
      this.screen.release(this);
      return;
    }
    this.lines = createLinesRenderObjects(props.params);
    this.label = createLabel(props.params);
    const scene = this.scene();
    scene.clear();
    for (const o of this.lines) scene.add(o);
    scene.add(this.label.renderObject);
    scene.commit();
  }

  /** The line's length and label for `camera`, in place (the objects' values): before a frame's passes */
  update(camera: ICamera, pixelRatio: number) {
    if (this.props.name !== 'on' || !this.label) return;
    const params = this.props.params;
    const perPixel = worldPerPixel(camera, pixelRatio);
    if (!(perPixel > 0) || !Number.isFinite(perPixel)) return;
    const value = niceValue(params.maxWidth * perPixel);
    const length = value / perPixel;
    if (value === this.value && Math.abs(length - this.length) < 0.01) return;

    // from its anchor toward the screen's middle (left or right edge), or centered on it (an edge's middle)
    const side = Representation.screenAnchorSides(params.location).x;
    const start = side < 0 ? 0 : side > 0 ? -length : -length / 2;
    const line = Mat4.fromTranslation(Mat4(), Vec3.create(start, 0, 0));
    Mat4.mul(line, line, Mat4.fromScaling(Mat4(), Vec3.create(length, 1, 1)));
    for (const o of this.lines) Visual.setTransform(o, line);
    if (value !== this.value) setLabel(this.label, params, formatLength(value, params.unit));
    const at = Vec3.create(start + length / 2, TickHeight + 3, 0);
    Visual.setTransform(this.label.renderObject, Mat4.fromTranslation(Mat4(), at));
    this.value = value;
    this.length = length;
    this.scene().update(void 0, false);
  }

  private scene() {
    const params = this.props.params as ScaleLineProps;
    return this.screen.getScene(this, {
      anchor: params.location,
      offsetX: params.locationOffsetX,
      offsetY: params.locationOffsetY,
      followRotation: false,
      inset: Margin,
    });
  }
}

/** The halo, where there is one, and the line in front of it */
export function createLinesRenderObjects(props: ScaleLineProps): GraphicsRenderObject[] {
  const line = createLinesRenderObject(props.color, props.lineWidth, 0);
  return props.labelOutline > 0
    ? [createLinesRenderObject(props.labelOutlineColor, props.lineWidth + 2 * Halo, -1, Halo), line]
    : [line];
}

/**
 * The line, unit long from its origin along x (placed and stretched by its transform), a tick up at each end. Lines end
 * square at their points, so a tick starts half a width below: else the corner is left out. `over`: how much higher the
 * ticks go
 */
function createLinesRenderObject(color: Color, width: number, z: number, over = 0) {
  const [bottom, top] = [-width / 2, TickHeight + over];
  const builder = LinesBuilder.create(4, 4);
  builder.add(0, 0, z, 1, 0, z, 0);
  builder.add(0, bottom, z, 0, top, z, 0);
  builder.add(1, bottom, z, 1, top, z, 0);
  const lines = builder.getLines();
  lines.setBoundingSphere(Sphere3D.create(Vec3.create(0.5, TickHeight / 2, z), TickHeight + width));
  const shape = ShapeUtils.create(
    'scale-line',
    {},
    lines,
    () => color,
    () => width,
    () => '',
  );
  return ShapeUtils.createRenderObject(shape, {
    ...PD.getDefaultValues(Lines.Params),
    sizeFactor: 1,
    lineSizeUnit: 'pixel',
  });
}

const LabelProps = {
  ...PD.getDefaultValues(Text.Params),
  attachment: 'bottom-center' as const,
  cellSize: 0,
  fontWeight: 'bold' as const,
};

/** The label's text props: centered above the line, outlined (`borderWidth`, `borderColor`) */
function labelProps(props: ScaleLineProps) {
  return { ...LabelProps, borderWidth: props.labelOutline, borderColor: props.labelOutlineColor };
}

function buildText(props: ScaleLineProps, label: string, text?: Text) {
  const p = labelProps(props);
  const builder = TextBuilder.create(p, 16, 16, text);
  // a label's scale is its atlas line (the glyphs' buffer and distance range around the font): `labelSize` the font's
  const atlas = getFontAtlas(p);
  builder.add(label, 0, 0, 0, 0, (props.labelSize * atlas.lineHeight) / atlas.fontSize, 0);
  return builder.getText();
}

/** The label's object, its text a placeholder until the first `update` */
function createLabel(props: ScaleLineProps) {
  const text = buildText(props, formatLength(1, props.unit));
  const shape = ShapeUtils.create(
    'scale-line-label',
    {},
    text,
    () => props.color,
    () => 1,
    () => '',
  );
  return { renderObject: ShapeUtils.createRenderObject(shape, labelProps(props)), text };
}

/** The label's text built again into its buffers, its counts and bounds after it (as shape representations do) */
function setLabel(
  label: { readonly renderObject: GraphicsRenderObject; readonly text: Text },
  props: ScaleLineProps,
  s: string,
) {
  const text = buildText(props, s, label.text);
  const { values } = label.renderObject;
  ValueCell.updateIfChanged(values.drawCount, Geometry.getDrawCount(text));
  ValueCell.updateIfChanged(values.uVertexCount, Geometry.getVertexCount(text));
  Text.Utils.updateBoundingSphere(values as TextValues, text);
}
