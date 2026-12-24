/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { ColorNames } from '@molstar/core/util/color/names';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Representation } from '@molstar/graphics/repr/representation';
import { ValueCell } from '@molstar/core/util/value-cell';
import { Geometry } from '@molstar/graphics/geo/geometry/geometry';
import { getFontAtlas } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { Text } from '@molstar/graphics/geo/geometry/text/text';
import { TextBuilder } from '@molstar/graphics/geo/geometry/text/text-builder';
import * as ShapeUtils from '@molstar/graphics/geo/shape/shape';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { GraphicsRenderObject } from '@molstar/graphics/gl/render-object';
import type { TextValues } from '@molstar/graphics/gl/renderable/text';
import type { ResourceByteCounts } from '@molstar/graphics/gl/stats';
import { Visual } from '@molstar/graphics/repr/visual';
import type { ScreenHelper } from './screen-helper.js';

export const StatsDisplayParams = {
  location: PD.Select('top-left', PD.arrayToOptions(Representation.ScreenEdgeAnchors)),
  // inward of the corner: clear of a host's button there (the plugin UI's at the top left)
  locationOffsetX: PD.Numeric(36),
  locationOffsetY: PD.Numeric(36),
  color: PD.Color(ColorNames.black),
  size: PD.Numeric(12, { min: 8, max: 32, step: 1 }, { description: "The text's font size (CSS pixels)" }),
  outline: PD.Numeric(
    0.3,
    { min: 0, max: 0.5, step: 0.01 },
    { description: "The text's outline, of its glyphs' size (0: none): readable over what has its color" },
  ),
  outlineColor: PD.Color(ColorNames.white),
  interval: PD.Numeric(250, { min: 50, max: 5000, step: 50 }, { description: 'Milliseconds between its updates' }),
};
export type StatsDisplayProps = PD.Values<typeof StatsDisplayParams>;

/** `Canvas3DProps.stats` with the display on, as its defaults have it (a host's switch: a URL option, a command) */
export function getStatsDisplayOn(): { name: 'on'; params: StatsDisplayProps } {
  return { name: 'on', params: PD.getDefaultValues(StatsDisplayParams) };
}

/** From the corner, inward (CSS pixels) */
const Margin = 12;

/** The frames of an interval: how many, the time a frame took to draw on the CPU (ms) and the time between frames */
export interface FrameTimes {
  count: number;
  cpuSum: number;
  cpuMax: number;
  /** between a frame's start and the one before's, of frames less than a second apart (a canvas at rest draws none) */
  intervalSum: number;
  intervalMax: number;
  intervalCount: number;
}

const MiB = 1024 * 1024;

/** The bytes of the JS heap in use where the host tells (Chrome's `performance.memory`), else undefined */
function getHeapBytes(): number | undefined {
  const memory = (globalThis.performance as { memory?: { usedJSHeapSize?: number } } | undefined)?.memory;
  return memory?.usedJSHeapSize;
}

const ms = (v: number) => (v < 10 ? v.toFixed(2) : v < 100 ? v.toFixed(1) : v.toFixed(0));
const mib = (bytes: number) => (bytes / MiB).toFixed(bytes < 100 * MiB ? 1 : 0);

/** Times of an interval (ms): their mean and longest */
export interface MeanTime {
  mean: number;
  max: number;
}

/** The display's lines for the frames of an interval, the last image's times and the memory in use */
export function formatStats(
  frames: FrameTimes,
  bytes: ResourceByteCounts,
  heapBytes: number | undefined,
  image?: MeanTime,
) {
  const lines: string[] = [];
  if (frames.count > 0) {
    const cpu = `cpu ${ms(frames.cpuSum / frames.count)} ms (max ${ms(frames.cpuMax)})`;
    if (frames.intervalCount > 0) {
      const interval = frames.intervalSum / frames.intervalCount;
      lines.push(`${(1000 / interval).toFixed(0)} fps  ${ms(interval)} ms (max ${ms(frames.intervalMax)})`);
    } else {
      lines.push('- fps');
    }
    lines.push(cpu);
  } else {
    lines.push('- fps', 'cpu - ms');
  }
  if (image) lines.push(`image ${ms(image.mean)} ms (max ${ms(image.max)})`);
  const geometry = bytes.attribute + bytes.elements;
  const textures = bytes.texture + bytes.cubeTexture + bytes.renderbuffer;
  const other = bytes.storageBuffer + bytes.uniform + bytes.pixelPack;
  lines.push(`gpu ${mib(geometry + textures + other)} MiB`);
  lines.push(`  geo ${mib(geometry)}  tex ${mib(textures)}  other ${mib(other)}`);
  if (heapBytes !== undefined) lines.push(`js heap ${mib(heapBytes)} MiB`);
  return lines;
}

/**
 * The stats display (`camera.helper.stats`, for development): text on the screen layer (`ScreenHelper`) with the
 * frames a second, the time between frames and the time a frame takes to draw on the CPU (their mean and longest
 * since the text was last set; not the GPU's time, which no frame waits for), the images' times, each from the start of
 * its first frame until the GPU finished it (`imageFrame`; of an image accumulated over frames, multi-sampling's or
 * illumination's, its first frame alone; their mean and longest too), and the memory in use: the GPU
 * resources' bytes (`GraphicsResources.getByteCounts`: geometry, textures and targets, the rest) and, where the host
 * tells, the JS heap's.
 *
 * Set with a frame, at most once an `interval`: its text is no reason to draw (a canvas at rest stays at rest), so it
 * shows the frames up to the one before the last drawn.
 */
export class StatsDisplay {
  props: { name: 'on'; params: StatsDisplayProps } | { name: 'off'; params: {} } = { name: 'off', params: {} };

  private label: { readonly renderObject: GraphicsRenderObject; readonly text: Text } | undefined;
  private frames: FrameTimes = emptyFrames();
  private lastFrame = -1;
  private lastSet = -1;
  private shown = '';
  /** the images' times of the interval, and those shown (the last interval's that had any) */
  private images = emptyTimes();
  private image: MeanTime | undefined;

  constructor(
    private readonly screen: ScreenHelper,
    private graphics: GraphicsContext,
  ) {}

  get isEnabled() {
    return this.props.name === 'on';
  }

  setContext(graphics: GraphicsContext) {
    this.graphics = graphics;
  }

  /** Made here, not in a frame: a frame draws only what was compiled before it (`update` changes values only) */
  setProps(props: StatsDisplay['props'] | undefined) {
    // none: off (props and states from before the display)
    props ??= { name: 'off', params: {} };
    // the same again (a canvas' props set whole, as a transition's every frame): its frames counted on
    if (props.name === this.props.name && shallowEqualParams(props.params, this.props.params)) return;
    this.props = props;
    this.label = undefined;
    this.frames = emptyFrames();
    this.lastFrame = this.lastSet = -1;
    this.shown = '';
    this.images = emptyTimes();
    this.image = undefined;
    if (props.name !== 'on') {
      this.screen.release(this);
      return;
    }
    this.label = createLabel(props.params, this.lines());
    // its lines down from the anchor at the top; at the bottom their block above it, in the middle around it
    const side = Representation.screenAnchorSides(props.params.location).y;
    const height = MaxLines * props.params.size * LineSpacing;
    const y = side < 0 ? height : side === 0 ? height / 2 : 0;
    Visual.setTransform(this.label.renderObject, Mat4.fromTranslation(Mat4(), Vec3.create(0, y, 0)));
    const scene = this.scene();
    scene.clear();
    scene.add(this.label.renderObject);
    scene.commit();
  }

  /** A frame drawn: started at `start` (ms), `cpu` ms on the CPU */
  frame(start: number, cpu: number) {
    if (this.props.name !== 'on') return;
    const f = this.frames;
    f.count += 1;
    f.cpuSum += cpu;
    if (cpu > f.cpuMax) f.cpuMax = cpu;
    const interval = start - this.lastFrame;
    if (this.lastFrame >= 0 && interval < 1000) {
      f.intervalSum += interval;
      f.intervalCount += 1;
      if (interval > f.intervalMax) f.intervalMax = interval;
    }
    this.lastFrame = start;
  }

  /**
   * The first frame of an image drawn, started at `start`: `completed` resolving when the GPU finished it, `clock` the
   * time (ms). Its time counted then, shown (the interval's mean and longest) when the text is set next (`update`)
   */
  imageFrame(start: number, completed: () => Promise<void>, clock: () => number): Promise<void> {
    if (this.props.name !== 'on') return Promise.resolve();
    return Promise.resolve()
      .then(completed)
      .then(() => {
        if (this.props.name === 'on') addTime(this.images, clock() - start);
      });
  }

  /**
   * The text set from the frames since it was last set, where an interval passed: before a frame's passes, at `time`
   * (drawn once over the finished frame, `ScreenHelper.forEachAfterFrame`: also in a frame adding to an accumulated
   * image)
   */
  update(time: number) {
    if (this.props.name !== 'on' || !this.label) return;
    const due = this.frames.count > 0 && (this.lastSet < 0 || time - this.lastSet >= this.props.params.interval);
    if (!due) return;
    this.lastSet = time;
    // the interval's images: shown until an interval with any
    if (this.images.count > 0) this.image = meanTime(this.images);
    const lines = this.lines();
    this.frames = emptyFrames();
    this.images = emptyTimes();
    const shown = lines.join('\n');
    if (shown === this.shown) return;
    this.shown = shown;
    setLabel(this.label, this.props.params, lines);
    this.scene().update(void 0, false);
  }

  private scene() {
    const params = this.props.params as StatsDisplayProps;
    // once over each finished frame: a change of the text never averaged with an accumulated image's samples
    return this.screen.getScene(
      this,
      {
        anchor: params.location,
        offsetX: params.locationOffsetX,
        offsetY: params.locationOffsetY,
        followRotation: false,
        inset: Margin,
      },
      true,
    );
  }

  private lines() {
    return formatStats(this.frames, this.graphics.resources.getByteCounts(), getHeapBytes(), this.image);
  }
}

function shallowEqualParams(a: object, b: object) {
  const x = a as Record<string, unknown>;
  const y = b as Record<string, unknown>;
  for (const k in x) if (x[k] !== y[k]) return false;
  for (const k in y) if (!(k in x)) return false;
  return true;
}

function emptyTimes() {
  return { sum: 0, max: 0, count: 0 };
}

function addTime(t: { sum: number; max: number; count: number }, ms: number) {
  t.sum += ms;
  t.count += 1;
  if (ms > t.max) t.max = ms;
}

function meanTime(t: { sum: number; max: number; count: number }): MeanTime {
  return { mean: t.sum / t.count, max: t.max };
}

function emptyFrames(): FrameTimes {
  return { count: 0, cpuSum: 0, cpuMax: 0, intervalSum: 0, intervalMax: 0, intervalCount: 0 };
}

/** A line's height, of the font's size */
const LineSpacing = 1.3;
/** The lines at most (`formatStats`): the block's height at a bottom anchor */
const MaxLines = 6;

function textProps(props: StatsDisplayProps) {
  const side = Representation.screenAnchorSides(props.location).x;
  return {
    ...PD.getDefaultValues(Text.Params),
    attachment: side > 0 ? ('top-right' as const) : side < 0 ? ('top-left' as const) : ('top-center' as const),
    cellSize: 0,
    borderWidth: props.outline,
    borderColor: props.outlineColor,
  };
}

/** The lines one under the other from the origin down (CSS pixels, the screen layer's unit) */
function buildText(props: StatsDisplayProps, lines: readonly string[], text?: Text) {
  const p = textProps(props);
  const builder = TextBuilder.create(p, 256, 64, text);
  // a label's scale is its atlas line (the glyphs' buffer and distance range around the font): `size` the font's
  const atlas = getFontAtlas(p);
  const scale = (props.size * atlas.lineHeight) / atlas.fontSize;
  for (let i = 0; i < lines.length; ++i) builder.add(lines[i], 0, -i * props.size * LineSpacing, 0, 0, scale, 0);
  return builder.getText();
}

function createLabel(props: StatsDisplayProps, lines: readonly string[]) {
  const text = buildText(props, lines);
  const shape = ShapeUtils.create(
    'stats-display',
    {},
    text,
    () => props.color,
    () => 1,
    () => '',
  );
  return { renderObject: ShapeUtils.createRenderObject(shape, textProps(props)), text };
}

/** The text built again into its geometry, its counts and bounds after it (as shape representations do) */
function setLabel(
  label: { readonly renderObject: GraphicsRenderObject; readonly text: Text },
  props: StatsDisplayProps,
  lines: readonly string[],
) {
  const text = buildText(props, lines, label.text);
  const { values } = label.renderObject;
  ValueCell.updateIfChanged(values.drawCount, Geometry.getDrawCount(text));
  ValueCell.updateIfChanged(values.uVertexCount, Geometry.getVertexCount(text));
  Text.Utils.updateBoundingSphere(values as TextValues, text);
}
