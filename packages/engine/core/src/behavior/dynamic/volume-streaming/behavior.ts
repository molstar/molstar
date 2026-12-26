/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Adam Midlik <midlik@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { PluginStateObject } from '@molstar/engine/state/objects';
import { Volume, Grid } from '@molstar/model/model/volume';
import type { VolumeServerHeader, VolumeServerInfo } from './model.js';
import { Box3D } from '@molstar/core/math/geometry';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { Color } from '@molstar/core/util/color';
import { PluginBehavior } from '../../behavior.js';
import { VolumeStreamingObjectType } from './id.js';
import { LRUCache } from '@molstar/core/util/lru-cache';
import { CIF } from '@molstar/io/reader/cif';
import { volumeFromDensityServerData } from '@molstar/model/formats/volume/density-server';
import {
  getVolumeServerBoxUrl,
  getVolumeServerCellUrl,
  type VolumeServerEntry,
} from '@molstar/model/formats/volume/volume-server';
import { PluginCommands } from '@molstar/engine/commands';
import { StateBuilder, StateSelection } from '@molstar/core/state';
import { StructureElement, Structure } from '@molstar/model/model/structure';
import type { PluginContext } from '@molstar/engine/context';
import { EmptyLoci, Loci, isEmptyLoci } from '@molstar/model/model/loci';
import { Asset } from '@molstar/core/util/assets';
import { GlobalModelTransformInfo } from '@molstar/model/model/structure/model/properties/global-transform';
import { distinctUntilChanged, filter, map, Observable, Subject, throttleTime } from 'rxjs';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { Viewport } from '@molstar/graphics/canvas3d/camera/util';
import type { PluginCommand } from '@molstar/engine/command';
import { SingleAsyncQueue } from '@molstar/core/util/single-async-queue';

export class VolumeStreaming extends PluginStateObject.Create<VolumeStreaming.Behavior>(VolumeStreamingObjectType) {}

export namespace VolumeStreaming {
  export const RootTag = 'volume-streaming-info';

  export interface ChannelParams {
    isoValue: Volume.IsoValue;
    color: Color;
    wireframe: boolean;
    opacity: number;
  }

  function channelParam(
    label: string,
    color: Color,
    defaultValue: Volume.IsoValue,
    stats: Grid['stats'],
    defaults: Partial<ChannelParams> = {},
  ) {
    return PD.Group<ChannelParams>(
      {
        isoValue: Volume.createIsoValueParam(defaults.isoValue ?? defaultValue, stats),
        color: PD.Color(defaults.color ?? color),
        wireframe: PD.Boolean(defaults.wireframe ?? false),
        opacity: PD.Numeric(defaults.opacity ?? 0.3, { min: 0, max: 1, step: 0.01 }),
      },
      { label, isExpanded: true },
    );
  }

  const fakeSampling: VolumeServerHeader.Sampling = {
    byteOffset: 0,
    rate: 1,
    sampleCount: [1, 1, 1],
    valuesInfo: [
      { mean: 0, min: -1, max: 1, sigma: 0.1 },
      { mean: 0, min: -1, max: 1, sigma: 0.1 },
    ],
  };

  export function createParams(
    options: { data?: VolumeServerInfo.Data; defaultView?: ViewTypes; channelParams?: DefaultChannelParams } = {},
  ) {
    const { data, defaultView, channelParams } = options;
    const map = new Map<string, VolumeServerInfo.EntryData>();
    if (data) data.entries.forEach((d) => map.set(d.dataId, d));
    const names = data ? data.entries.map((d) => [d.dataId, d.dataId] as [string, string]) : [];
    const defaultKey = data ? data.entries[0].dataId : '';
    return {
      entry: PD.Mapped<EntryParams>(defaultKey, names, (name) =>
        PD.Group(
          createEntryParams({
            entryData: map.get(name)!,
            defaultView,
            structure: data && data.structure,
            channelParams,
          }),
        ),
      ),
    };
  }

  export type EntryParamDefinition = ReturnType<typeof createEntryParams>;
  export type EntryParams = PD.Values<EntryParamDefinition>;

  export function createEntryParams(options: {
    entryData?: VolumeServerInfo.EntryData;
    defaultView?: ViewTypes;
    structure?: Structure;
    channelParams?: DefaultChannelParams;
  }) {
    const { entryData, defaultView, structure, channelParams = {} } = options;

    // fake the info
    const info = entryData || {
      kind: 'em',
      header: { sampling: [fakeSampling], availablePrecisions: [{ precision: 0, maxVoxels: 0 }] },
      emDefaultContourLevel: Volume.IsoValue.relative(0),
    };
    const box = (structure && structure.boundary.box) || Box3D();

    return {
      view: PD.MappedStatic(
        defaultView || (info.kind === 'em' ? 'auto' : 'selection-box'),
        {
          off: PD.Group<{}>({}),
          box: PD.Group(
            {
              bottomLeft: PD.Vec3(box.min),
              topRight: PD.Vec3(box.max),
            },
            { description: 'Static box defined by cartesian coords.', isFlat: true },
          ),
          'selection-box': PD.Group(
            {
              radius: PD.Numeric(
                5,
                { min: 0, max: 50, step: 0.5 },
                { description: 'Radius in \u212B within which the volume is shown.' },
              ),
              bottomLeft: PD.Vec3(Vec3.create(0, 0, 0), {}, { isHidden: true }),
              topRight: PD.Vec3(Vec3.create(0, 0, 0), {}, { isHidden: true }),
            },
            { description: 'Box around focused element.', isFlat: true },
          ),
          'camera-target': PD.Group(
            {
              radius: PD.Numeric(
                0.5,
                { min: 0, max: 1, step: 0.05 },
                { description: 'Radius within which the volume is shown (relative to the field of view).' },
              ),
              // Minimal detail level for the inside of the zoomed region (real detail can be higher, depending on the region size)
              dynamicDetailLevel: createDetailParams(info.header.availablePrecisions, 0, { label: 'Dynamic Detail' }),
              bottomLeft: PD.Vec3(Vec3.create(0, 0, 0), {}, { isHidden: true }),
              topRight: PD.Vec3(Vec3.create(0, 0, 0), {}, { isHidden: true }),
            },
            { description: 'Box around camera target.', isFlat: true },
          ),
          cell: PD.Group<{}>({}),
          // Show selection-box if available and cell otherwise.
          auto: PD.Group(
            {
              radius: PD.Numeric(
                5,
                { min: 0, max: 50, step: 0.5 },
                { description: 'Radius in \u212B within which the volume is shown.' },
              ),
              selectionDetailLevel: createDetailParams(info.header.availablePrecisions, 6, {
                label: 'Selection Detail',
              }),
              isSelection: PD.Boolean(false, { isHidden: true }),
              bottomLeft: PD.Vec3(box.min, {}, { isHidden: true }),
              topRight: PD.Vec3(box.max, {}, { isHidden: true }),
            },
            { description: 'Box around focused element.', isFlat: true },
          ),
        },
        {
          options: ViewTypeOptions,
          description:
            'Controls what of the volume is displayed. "Off" hides the volume alltogether. "Bounded box" shows the volume inside the given box. "Around Interaction" shows the volume around the focused element/atom. "Whole Structure" shows the volume for the whole structure.',
        },
      ),
      detailLevel: createDetailParams(info.header.availablePrecisions, 3),
      channels:
        info.kind === 'em'
          ? PD.Group(
              {
                em: channelParam(
                  'EM',
                  Color(0x638f8f),
                  info.emDefaultContourLevel || Volume.IsoValue.relative(1),
                  info.header.sampling[0].valuesInfo[0],
                  channelParams['em'],
                ),
              },
              { isFlat: true },
            )
          : PD.Group(
              {
                '2fo-fc': channelParam(
                  '2Fo-Fc',
                  Color(0x3362b2),
                  Volume.IsoValue.relative(1.5),
                  info.header.sampling[0].valuesInfo[0],
                  channelParams['2fo-fc'],
                ),
                'fo-fc(+ve)': channelParam(
                  'Fo-Fc(+ve)',
                  Color(0x33bb33),
                  Volume.IsoValue.relative(3),
                  info.header.sampling[0].valuesInfo[1],
                  channelParams['fo-fc(+ve)'],
                ),
                'fo-fc(-ve)': channelParam(
                  'Fo-Fc(-ve)',
                  Color(0xbb3333),
                  Volume.IsoValue.relative(-3),
                  info.header.sampling[0].valuesInfo[1],
                  channelParams['fo-fc(-ve)'],
                ),
              },
              { isFlat: true },
            ),
    };
  }

  function createDetailParams(
    availablePrecisions: VolumeServerHeader.DetailLevel[],
    preferredPrecision: number,
    info?: PD.Info,
  ) {
    return PD.Select<number>(
      Math.min(preferredPrecision, availablePrecisions.length - 1),
      availablePrecisions.map(
        (p, i) => [i, `${i + 1} [ ${Math.pow(p.maxVoxels, 1 / 3) | 0}^3 cells ]`] as [number, string],
      ),
      {
        description:
          'Determines the maximum number of voxels. Depending on the size of the volume options are in the range from 1 (0.52M voxels) to 7 (25.17M voxels).',
        ...info,
      },
    );
  }

  export function copyParams(origParams: Params): Params {
    return {
      entry: {
        name: origParams.entry.name,
        params: {
          detailLevel: origParams.entry.params.detailLevel,
          channels: origParams.entry.params.channels,
          view: {
            name: origParams.entry.params.view.name,
            params: { ...origParams.entry.params.view.params } as any,
          },
        },
      },
    };
  }

  export const ViewTypeOptions = [
    ['off', 'Off'],
    ['box', 'Bounded Box'],
    ['selection-box', 'Around Focus'],
    ['camera-target', 'Around Camera'],
    ['cell', 'Whole Structure'],
    ['auto', 'Auto'],
  ] as [ViewTypes, string][];

  export type ViewTypes = 'off' | 'box' | 'selection-box' | 'camera-target' | 'cell' | 'auto';

  export type ParamDefinition = ReturnType<typeof createParams>;
  export type Params = PD.Values<ParamDefinition>;

  type ChannelsInfo = {
    [name in ChannelType]?: { isoValue: Volume.IsoValue; color: Color; wireframe: boolean; opacity: number };
  };
  type ChannelsData = { [name in 'EM' | '2FO-FC' | 'FO-FC']?: Volume };

  export type ChannelType = 'em' | '2fo-fc' | 'fo-fc(+ve)' | 'fo-fc(-ve)';
  export const ChannelTypeOptions: [ChannelType, string][] = [
    ['em', 'em'],
    ['2fo-fc', '2fo-fc'],
    ['fo-fc(+ve)', 'fo-fc(+ve)'],
    ['fo-fc(-ve)', 'fo-fc(-ve)'],
  ];
  export interface ChannelInfo {
    data: Volume;
    color: Color;
    wireframe: boolean;
    isoValue: Volume.IsoValue.Relative;
    opacity: number;
  }
  export type Channels = { [name in ChannelType]?: ChannelInfo };

  export type DefaultChannelParams = { [name in ChannelType]?: Partial<ChannelParams> };

  /**
   * The camera the `camera-target` view streams around, read when used: its snapshot (position, target, field of view),
   * its frame's aspect, and when it may have moved. The engine's canvas by default (`canvasCamera`, Mol* 5.x); a host
   * gives its own camera model (`setCamera`), so streaming needs no canvas.
   */
  export interface CameraModel {
    /** The camera now; none: the `camera-target` view streams the whole cell. */
    snapshot(): Camera.Snapshot | undefined;
    /** The width over the height of the frame the field of view spans. */
    aspect(): number;
    /** Calls `changed` whenever the camera may have moved, until the returned function. */
    listen(changed: () => void): () => void;
  }

  /**
   * The engine's canvas as the camera model: the camera of the canvas attached when read; `listen` follows the frames of
   * each canvas attached (`behaviors.canvas3d.attached`), so a canvas attached later, or attached again, is followed.
   */
  export function canvasCamera(plugin: PluginContext): CameraModel {
    return {
      snapshot: () => plugin.canvas3d?.camera.getSnapshot(),
      aspect: () => {
        const camera = plugin.canvas3d?.camera;
        if (!camera) return 1;
        const frame = Camera.getFrame(Viewport.zero(), camera);
        return frame.height > 0 ? frame.width / frame.height : 1;
      },
      listen: (changed) => {
        let draws: { unsubscribe(): void } | undefined;
        const attached = plugin.behaviors.canvas3d.attached.subscribe((canvas) => {
          draws?.unsubscribe();
          draws = canvas?.didDraw?.subscribe(changed);
        });
        return () => {
          attached.unsubscribe();
          draws?.unsubscribe();
        };
      },
    };
  }

  const Cameras = new WeakMap<PluginContext, CameraModel>();

  /** The camera model the streaming behaviors of `plugin` read (`undefined`: back to the canvas's). */
  export function setCamera(plugin: PluginContext, camera: CameraModel | undefined) {
    if (camera) Cameras.set(plugin, camera);
    else Cameras.delete(plugin);
  }

  export function cameraOf(plugin: PluginContext): CameraModel {
    return Cameras.get(plugin) ?? canvasCamera(plugin);
  }

  interface Region {
    readonly url: string;
    readonly box?: Box3D;
    /** Around the camera: the next one as it moves lets the read of this one end, so a slow server draws on the way. */
    readonly follows?: boolean;
  }

  /** How long a region read beside the state may take: a server that never answers is said, and holds up no other. */
  const RegionTimeoutMs = 60_000;

  /** The params of the behaviors that read beside the state: the same objects as long as their cells come back. */
  const BesideParams = new WeakSet<object>();

  /** Whether a behavior with these params read beside the state. */
  export const readBeside = (params: Params) => BesideParams.has(params);

  export class Behavior extends PluginBehavior.WithSubscribers<Params> {
    private cache = LRUCache.create<{ data: ChannelsData; asset: Asset.Wrapper }>(25);
    public params: Params = {} as any;
    private lastLoci: StructureElement.Loci | EmptyLoci = EmptyLoci;
    private ref: string = '';
    public infoMap: Map<string, VolumeServerInfo.EntryData>;
    private updateQueue: SingleAsyncQueue;
    /** The last job queued and the pending work it holds until the queue runs dry (`PluginContext.pendingWork`). */
    private lastJob = 0;
    private streamingDone: (() => void) | undefined = undefined;
    /** Unregistered or disposed: nothing more is queued or run, its reads aborted (`stop`). */
    private stopped = false;
    private readonly reads = new AbortController();

    /** Reads beside the state (`readsBeside`): `update` never waits for the server. */
    private beside = false;
    /** Nothing is read before `start` (what its maker still sets decides the region). */
    private held = false;
    /** The region to read: its URL, and the selection's box as the params are to have it. */
    private wanted: Region | undefined = undefined;
    /** How many regions were asked for. */
    private asked = 0;
    /** What was read last, drawn until the region asked for is there. */
    private latest: ChannelsData | undefined = undefined;
    /** The focus's box a switch to it drew around, until the params have it. */
    private unwritten: Box3D | undefined = undefined;
    private isLooping = false;
    private reading: AbortController | undefined = undefined;
    /** The region `reading` reads. */
    private underWay: Region | undefined = undefined;
    private readingDone: (() => void) | undefined = undefined;
    private failure: { readonly error: Error; readonly region: Region } | undefined = undefined;
    private waiters: { resolve(): void; reject(e: Error): void }[] = [];
    /** A region read beside failed: no update of the node tells it. */
    readonly failures = new Subject<void>();
    /** The region the params ask for, whether it is read, drawn or failed. */
    region: string | undefined = undefined;

    /**
     * From now on a region is read beside the state's updates: an update draws what is there, and the node is updated
     * once the read ends. Another region asked for ends the read (the camera's next one waits for it). A hidden node reads nothing until it is shown. Its
     * params coming back (an undo, a redo) make a behavior that reads so too. `held`: from `start` on. Why: an update
     * that waits for a server holds every other update of the state behind it.
     */
    readsBeside(options?: { held?: boolean }) {
      this.beside = true;
      this.held = !!options?.held;
      if (this.params.entry) BesideParams.add(this.params);
    }

    /** Ends `held`. */
    start() {
      this.held = false;
      this.readWanted();
    }

    /** Its first region is asked for and not there yet. */
    get isWaiting() {
      return !!this.wanted && !this.latest;
    }

    /** `isWaiting`, and it is being read (a hidden one is not). */
    get isReading() {
      return this.isWaiting && !this.isHidden();
    }

    /** Whether a region is drawn: the one asked for, or while that is read or failed the one before. */
    get isDrawn() {
      return !!this.latest;
    }

    /** Why the region asked for could not be read. */
    get failed(): string | undefined {
      return this.failure?.error.message;
    }

    /** How many regions were asked for, to tell `whenRead` which failure is new. */
    get regionsAsked() {
      return this.asked;
    }

    /** Asks for the region that failed again; false when none did. */
    retry(): boolean {
      if (!this.failure) return false;
      const { region } = this.failure;
      this.failure = undefined;
      this.want(region);
      return true;
    }

    /**
     * Resolves once the region asked for is drawn, or none is read (stopped, hidden); rejects when its read failed (one
     * asked for after `since`, `regionsAsked` then).
     */
    whenRead(since = -1): Promise<void> {
      if (this.failure && this.asked > since) return Promise.reject(this.failure.error);
      if ((!this.wanted && !this.isLooping) || this.stopped || this.isHidden()) return Promise.resolve();
      return new Promise((resolve, reject) => this.waiters.push({ resolve, reject }));
    }

    private answer(e?: Error) {
      const waiters = this.waiters;
      this.waiters = [];
      for (const w of waiters) {
        if (e) w.reject(e);
        else w.resolve();
      }
      return waiters.length > 0;
    }

    /** Hidden itself or by a node above it. */
    private isHidden() {
      const { cells } = this.plugin.state.data;
      for (let cell = cells.get(this.ref); cell; cell = cells.get(cell.transform.parent)) {
        if (cell.state.isHidden) return true;
        if (cell.transform.parent === cell.transform.ref) break;
      }
      return false;
    }

    /** Whether there is a region to read, and somebody who sees it. */
    private isDue() {
      return !!this.wanted && this.beside && !this.held && !!this.ref && !this.stopped && !this.isHidden();
    }

    private want(region: Region) {
      this.wanted = region;
      this.asked++;
      this.readWanted();
    }

    /** Has the region wanted read, unless a read goes on (it goes on to this one). */
    private readWanted() {
      if (this.isLooping || !this.isDue()) return;
      this.isLooping = true;
      this.readingDone = this.plugin.pendingWork.begin('streaming', 'volume streaming');
      void this.readRegions();
    }

    /** The region wanted read, then the one wanted since, until none is: never in the queue, where a focus would wait. */
    private async readRegions() {
      // the update that asks for it ends first
      await Promise.resolve();
      while (this.isDue()) {
        const region = this.wanted!;
        const read = (this.reading = new AbortController());
        this.underWay = region;
        const { signal } = read;
        let isLate = false;
        const late = setTimeout(() => {
          isLate = true;
          read.abort(new Error('Too long'));
        }, RegionTimeoutMs);
        try {
          const data = await this.readData(region.url, signal);
          clearTimeout(late);
          if (this.stopped || signal.aborted) continue;
          this.reading = undefined;
          // (the camera may have moved on)
          if (this.wanted?.url === region.url) this.wanted = undefined;
          this.latest = data;
          await this.redraw(region);
          // drawn is answered, however long the camera goes on
          if (region.follows) this.answer();
        } catch (e) {
          clearTimeout(late);
          if (this.stopped || (signal.aborted && !isLate)) continue;
          const error = isLate
            ? new Error(`The server gave no answer in ${RegionTimeoutMs / 1000} s`)
            : e instanceof Error
              ? e
              : new Error(String(e));
          // the camera moved on: the region it is at now is read next
          if (this.wanted && this.wanted.url !== region.url) continue;
          this.wanted = undefined;
          this.failure = { error, region };
          if (!this.answer(error)) this.plugin.log.error(`Volume streaming: ${error.message}`);
          this.failures.next();
        }
      }
      this.reading = undefined;
      this.underWay = undefined;
      this.isLooping = false;
      this.readingDone?.();
      this.readingDone = undefined;
      if (!this.wanted) this.answer();
    }

    /** The node updated over what was read: a selection's box written where its params lack it, nothing else. */
    private async redraw({ url, box }: Region) {
      const update = () =>
        this.updateNode(({ entry: { params } }) => {
          if (!box || params.view.name !== 'selection-box') return;
          // a newer focus's box, written while this waited for its turn, stays
          if (this.region !== url || this.wanted) return;
          params.view.params.bottomLeft = Vec3.clone(box.min);
          params.view.params.topRight = Vec3.clone(box.max);
        });
      if (this.params.entry.params.view.name === 'camera-target') await this.keepingCamera(update);
      else await update();
    }

    /** Queues `job`, replacing a queued one; counted as `streaming` until the last job queued has run. */
    private enqueue(job: () => Promise<void>) {
      if (this.stopped) return;
      const id = ++this.lastJob;
      this.streamingDone ??= this.plugin.pendingWork.begin('streaming', 'volume streaming');
      this.updateQueue.enqueue(async () => {
        try {
          // stopped while queued: its cells are gone
          if (this.stopped) return;
          try {
            await job();
          } catch (e) {
            this.plugin.log.error(`Volume streaming: ${e instanceof Error ? e.message : e}`);
          }
        } finally {
          if (id === this.lastJob) {
            this.streamingDone?.();
            this.streamingDone = undefined;
          }
        }
      });
    }

    /** Drops the queued job and aborts the read in flight; the pending work is released now, not when they end. */
    private stop() {
      if (this.stopped) return;
      this.stopped = true;
      this.lastJob++;
      this.reads.abort();
      this.reading?.abort();
      this.streamingDone?.();
      this.streamingDone = undefined;
      this.readingDone?.();
      this.readingDone = undefined;
      this.answer();
    }

    /** The camera's moves, at most every 500 ms, as snapshots whose target or distance changed. */
    private cameraTargetChanges(camera: CameraModel): Observable<Camera.Snapshot> {
      return new Observable<void>((sub) => camera.listen(() => sub.next())).pipe(
        throttleTime(500, undefined, { leading: true, trailing: true }),
        map(() => camera.snapshot()),
        distinctUntilChanged((a, b) => this.isCameraTargetSame(a, b)),
        filter((a) => a !== undefined),
      ) as Observable<Camera.Snapshot>;
    }
    private cameraTargetSubscription?: PluginCommand.Subscription = undefined;

    channels: Channels = {};

    public get info() {
      return this.infoMap.get(this.params.entry.name)!;
    }

    private regionUrl(box?: Box3D) {
      let detail = this.params.entry.params.detailLevel;
      if (this.params.entry.params.view.name === 'auto' && this.params.entry.params.view.params.isSelection) {
        detail = this.params.entry.params.view.params.selectionDetailLevel;
      }
      if (this.params.entry.params.view.name === 'camera-target' && box) {
        detail = this.decideDetail(box, this.params.entry.params.view.params.dynamicDetailLevel);
      }

      const source: VolumeServerEntry = {
        serverUrl: this.data.serverUrl,
        source: this.info.kind,
        id: this.info.dataId,
      };
      return box ? getVolumeServerBoxUrl(source, box, detail) : getVolumeServerCellUrl(source, detail);
    }

    private async readData(url: string, signal?: AbortSignal) {
      const entry = LRUCache.get(this.cache, url);
      if (entry) return entry.data;

      const urlAsset = Asset.getUrlAsset(this.plugin.managers.asset, url);
      const asset = await this.plugin.runTask(
        this.plugin.managers.asset.resolve(urlAsset, 'binary', { signal: signal ?? this.reads.signal }),
      );
      // stopped while it was read (it ended before the abort) or parsed: nothing kept
      if (this.stopped) {
        asset.dispose();
        return;
      }
      const data = await this.parseCif(asset.data);
      if (!data || this.stopped) {
        asset.dispose();
        if (this.beside && !this.stopped) throw new Error('The server sent no readable density');
        return;
      }

      const removed = LRUCache.set(this.cache, url, { data, asset });
      if (removed) removed.asset.dispose();
      return data;
    }

    private async parseCif(data: Uint8Array): Promise<ChannelsData | undefined> {
      const parsed = await this.plugin.runTask(CIF.parseBinary(data));
      if (parsed.isError) {
        this.plugin.log.error('VolumeStreaming, parsing CIF: ' + parsed.toString());
        return;
      }
      if (parsed.result.blocks.length < 2) {
        this.plugin.log.error('VolumeStreaming: Invalid data.');
        return;
      }

      const ret: ChannelsData = {};
      for (let i = 1; i < parsed.result.blocks.length; i++) {
        const block = parsed.result.blocks[i];

        const densityServerCif = CIF.schema.densityServer(block);
        const volume = await this.plugin.runTask(volumeFromDensityServerData(densityServerCif));
        (ret as any)[block.header as any] = volume;
      }
      return ret;
    }

    private async updateParams(box: Box3D | undefined, autoIsSelection: boolean = false) {
      // a job that passed the queue's check before the stream went: its cell is gone
      if (this.stopped) return;
      await this.updateNode(({ entry: { params } }) => {
        const { view } = params;
        if (view.name !== 'off' && view.name !== 'cell') {
          view.params.bottomLeft = box?.min || Vec3.zero();
          view.params.topRight = box?.max || Vec3.zero();
        }
        if (view.name === 'auto') view.params.isSelection = autoIsSelection;
      });
    }

    /** The node updated, `write` over its params as they are at the update's turn: an edit made since stays. */
    private async updateNode(write: (params: Params) => void) {
      const state = this.plugin.state.data;
      const update = StateBuilder.atTurn(state, (root) => {
        const params = copyParams(state.tree.transforms.get(this.ref).params as Params);
        write(params);
        return root.to(this.ref).update(params);
      });

      try {
        await PluginCommands.State.Update(this.plugin, { state, tree: update, options: { doNotUpdateCurrent: true } });
      } catch (e) {
        // waited in the state's queue behind the removal of its cell: nothing to update
        if (!this.stopped) throw e;
      }
    }

    private getStructureRoot() {
      return this.plugin.state.data.select(
        StateSelection.Generators.byRef(this.ref).rootOfType(PluginStateObject.Molecule.Structure),
      )[0];
    }

    register(ref: string): void {
      this.ref = ref;

      this.subscribeObservable(this.plugin.state.data.events.cell.stateUpdated, () => {
        if (!this.beside || !this.wanted) return;
        if (!this.isHidden()) return this.readWanted();
        // nobody looks at it: read once it is shown
        this.reading?.abort(new Error('Hidden'));
        this.answer();
      });
      this.readWanted();

      this.subscribeObservable(this.plugin.state.events.object.removed, (o) => {
        if (!PluginStateObject.Molecule.Structure.is(o.obj) || !StructureElement.Loci.is(this.lastLoci)) return;
        if (this.lastLoci.structure === o.obj.data) {
          this.lastLoci = EmptyLoci;
        }
      });

      this.subscribeObservable(this.plugin.state.events.object.updated, (o) => {
        if (!PluginStateObject.Molecule.Structure.is(o.oldObj) || !StructureElement.Loci.is(this.lastLoci)) return;
        if (this.lastLoci.structure === o.oldObj.data) {
          this.lastLoci = EmptyLoci;
        }
      });

      this.subscribeObservable(this.plugin.managers.structure.focus.behaviors.current, (entry) => {
        if (!this.plugin.state.data.tree.children.has(this.ref)) return;

        const loci = entry ? entry.loci : EmptyLoci;

        switch (this.params.entry.params.view.name) {
          case 'auto':
            this.updateAuto(loci);
            break;
          case 'selection-box':
            this.updateSelectionBox(loci);
            break;
          default:
            this.lastLoci = loci;
            break;
        }
      });
    }

    unregister() {
      this.stop();
      let entry = this.cache.entries.first;
      while (entry) {
        entry.value.data.asset.dispose();
        entry = entry.next;
      }
    }

    private isCameraTargetSame(a?: Camera.Snapshot, b?: Camera.Snapshot): boolean {
      if (!a || !b) return false;
      const targetSame = Vec3.equals(a.target, b.target);
      const sqDistA = Vec3.squaredDistance(a.target, a.position);
      const sqDistB = Vec3.squaredDistance(b.target, b.position);
      const distanceSame = Math.abs(sqDistA - sqDistB) / sqDistA < 1e-3;
      return targetSame && distanceSame;
    }
    private cameraTargetDistance(snapshot: Camera.Snapshot): number {
      return Vec3.distance(snapshot.target, snapshot.position);
    }

    private _invTransform: Mat4 = Mat4();
    private getBoxFromLoci(loci: StructureElement.Loci | EmptyLoci): Box3D {
      if (Loci.isEmpty(loci) || isEmptyLoci(loci)) {
        return Box3D();
      }

      const parent = this.plugin.helpers.substructureParent.get(loci.structure, true);
      if (!parent) return Box3D();
      const root = this.getStructureRoot();
      if (!root || root.obj?.data !== parent.obj?.data) return Box3D();

      const transform = GlobalModelTransformInfo.get(root.obj?.data.models[0]!);
      if (transform) Mat4.invert(this._invTransform, transform);

      const extendedLoci = StructureElement.Loci.extendToWholeResidues(loci);
      const box = StructureElement.Loci.getBoundary(extendedLoci).box;
      if (transform && !Number.isNaN(this._invTransform[0])) {
        Box3D.transform(box, box, this._invTransform);
      }

      if (StructureElement.Loci.size(extendedLoci) === 1) {
        Box3D.expand(box, box, Vec3.create(1, 1, 1));
      }

      return box;
    }

    private updateAuto(loci: StructureElement.Loci | EmptyLoci) {
      this.enqueue(async () => {
        this.lastLoci = loci;
        if (isEmptyLoci(loci)) {
          await this.updateParams(this.info.kind === 'x-ray' ? this.data.structure.boundary.box : void 0, false);
        } else {
          await this.updateParams(this.getBoxFromLoci(loci), true);
        }
      });
    }

    private updateSelectionBox(loci: StructureElement.Loci | EmptyLoci) {
      this.enqueue(async () => {
        if (Loci.areEqual(this.lastLoci, loci)) {
          this.lastLoci = EmptyLoci;
        } else {
          this.lastLoci = loci;
        }
        const box = this.getBoxFromLoci(this.lastLoci);
        await this.updateParams(box);
      });
    }

    private updateCameraTarget(snapshot: Camera.Snapshot) {
      this.enqueue(() => this.keepingCamera(() => this.updateParams(this.boxFromCameraTarget(snapshot, true))));
    }

    /** `work`, which draws, without the canvas framing what is new. */
    private async keepingCamera(work: () => Promise<void>) {
      const origManualReset = this.plugin.canvas3d?.props.camera.manualReset;
      try {
        if (!origManualReset) this.plugin.canvas3d?.setProps({ camera: { manualReset: true } });
        await work();
      } finally {
        if (!origManualReset) this.plugin.canvas3d?.setProps({ camera: { manualReset: origManualReset } });
      }
    }

    private boxFromCameraTarget(snapshot: Camera.Snapshot, boundByBoundarySize: boolean): Box3D {
      const target = snapshot.target;
      const distance = this.cameraTargetDistance(snapshot);
      const top = Math.tan(0.5 * snapshot.fov) * distance;
      let radius = top;
      // the frame the field of view spans, not just its drawn part
      const aspect = cameraOf(this.plugin).aspect();
      if (aspect > 1) radius *= aspect;
      const relativeRadius =
        this.params.entry.params.view.name === 'camera-target' ? this.params.entry.params.view.params.radius : 0.5;
      radius *= relativeRadius;
      let radiusX, radiusY, radiusZ;
      if (boundByBoundarySize) {
        const bBoxSize = Vec3.zero();
        Box3D.size(bBoxSize, this.data.structure.boundary.box);
        radiusX = Math.min(radius, 0.5 * bBoxSize[0]);
        radiusY = Math.min(radius, 0.5 * bBoxSize[1]);
        radiusZ = Math.min(radius, 0.5 * bBoxSize[2]);
      } else {
        radiusX = radiusY = radiusZ = radius;
      }
      return Box3D.create(
        Vec3.create(target[0] - radiusX, target[1] - radiusY, target[2] - radiusZ),
        Vec3.create(target[0] + radiusX, target[1] + radiusY, target[2] + radiusZ),
      );
    }

    private decideDetail(box: Box3D, baseDetail: number): number {
      const cellVolume =
        this.info.kind === 'x-ray'
          ? Box3D.volume(this.data.structure.boundary.box)
          : this.info.header.spacegroup.size.reduce((a, b) => a * b, 1);
      const boxVolume = Box3D.volume(box);
      let ratio = boxVolume / cellVolume;
      const maxDetail = this.info.header.availablePrecisions.length - 1;
      let detail = baseDetail;
      while (ratio <= 0.5 && detail < maxDetail) {
        ratio *= 2;
        detail += 1;
      }
      // console.log(`Decided dynamic detail: ${detail}, (base detail: ${baseDetail}, box/cell volume ratio: ${boxVolume / cellVolume})`);
      return detail;
    }

    async update(params: Params) {
      const switchedToSelection =
        params.entry.params.view.name === 'selection-box' &&
        this.params &&
        this.params.entry &&
        this.params.entry.params &&
        this.params.entry.params.view &&
        this.params.entry.params.view.name !== 'selection-box';

      this.params = params;
      if (this.beside) BesideParams.add(params);
      let box: Box3D | undefined = void 0,
        emptyData = false,
        selection: Box3D | undefined = void 0;

      if (params.entry.params.view.name !== 'camera-target' && this.cameraTargetSubscription) {
        this.cameraTargetSubscription.unsubscribe();
        this.cameraTargetSubscription = undefined;
      }

      switch (params.entry.params.view.name) {
        case 'off':
          emptyData = true;
          break;
        case 'box':
          box = Box3D.create(params.entry.params.view.params.bottomLeft, params.entry.params.view.params.topRight);
          emptyData = Box3D.volume(box) < 0.0001;
          break;
        case 'selection-box': {
          if (switchedToSelection) {
            box = this.getBoxFromLoci(this.lastLoci) || Box3D();
            if (this.beside) this.unwritten = Box3D.clone(box);
          } else {
            box = Box3D.create(
              Vec3.clone(params.entry.params.view.params.bottomLeft),
              Vec3.clone(params.entry.params.view.params.topRight),
            );
            // another edit before the focus's box was written (`redraw`)
            if (Box3D.volume(box) < 0.0001 && this.unwritten && !isEmptyLoci(this.lastLoci))
              box = Box3D.clone(this.unwritten);
            else this.unwritten = undefined;
          }
          const r = params.entry.params.view.params.radius;
          emptyData = Box3D.volume(box) < 0.0001;
          selection = Box3D.clone(box);
          Box3D.expand(box, box, Vec3.create(r, r, r));
          break;
        }
        case 'camera-target': {
          const camera = cameraOf(this.plugin);
          if (!this.cameraTargetSubscription) {
            this.cameraTargetSubscription = this.subscribeObservable(this.cameraTargetChanges(camera), (e) =>
              this.updateCameraTarget(e),
            );
          }
          const snapshot = camera.snapshot();
          if (snapshot) box = this.boxFromCameraTarget(snapshot, true);
          else box = this.info.kind === 'x-ray' ? this.data.structure.boundary.box : void 0;
          break;
        }
        case 'cell':
          box = this.info.kind === 'x-ray' ? this.data.structure.boundary.box : void 0;
          break;
        case 'auto':
          box =
            params.entry.params.view.params.isSelection || this.info.kind === 'x-ray'
              ? Box3D.create(
                  Vec3.clone(params.entry.params.view.params.bottomLeft),
                  Vec3.clone(params.entry.params.view.params.topRight),
                )
              : void 0;

          if (box) {
            emptyData = Box3D.volume(box) < 0.0001;
            if (params.entry.params.view.params.isSelection) {
              const r = params.entry.params.view.params.radius;
              Box3D.expand(box, box, Vec3.create(r, r, r));
            }
          }

          break;
      }

      let data: ChannelsData | undefined = {};
      this.region = emptyData ? undefined : this.regionUrl(box);
      if (emptyData) {
        this.unwant();
        this.latest = undefined;
      } else if (this.beside) data = this.readBeside(box, selection);
      else data = await this.readData(this.regionUrl(box));

      if (!data) return false;

      const info = params.entry.params.channels as ChannelsInfo;

      if (this.info.kind === 'x-ray') {
        this.channels['2fo-fc'] = this.createChannel(
          data['2FO-FC'] || Volume.One,
          info['2fo-fc'],
          this.info.header.sampling[0].valuesInfo[0],
        );
        this.channels['fo-fc(+ve)'] = this.createChannel(
          data['FO-FC'] || Volume.One,
          info['fo-fc(+ve)'],
          this.info.header.sampling[0].valuesInfo[1],
        );
        this.channels['fo-fc(-ve)'] = this.createChannel(
          data['FO-FC'] || Volume.One,
          info['fo-fc(-ve)'],
          this.info.header.sampling[0].valuesInfo[1],
        );
      } else {
        this.channels['em'] = this.createChannel(
          data['EM'] || Volume.One,
          info['em'],
          this.info.header.sampling[0].valuesInfo[0],
        );
      }

      return true;
    }

    /** What to draw now of a region read beside: it, when it is there, else the one before while it is read. */
    private readBeside(box: Box3D | undefined, selection: Box3D | undefined): ChannelsData {
      const url = this.regionUrl(box);
      const there = LRUCache.get(this.cache, url)?.data;
      if (there) {
        this.unwant();
        this.latest = there;
      } else if (this.failure?.region.url !== url) {
        // (one that failed is read again by `retry`: an edit of a channel is no wish for it)
        this.failure = undefined;
        const follows = this.params.entry.params.view.name === 'camera-target';
        const region: Region = { url, box: selection, follows };
        if (this.wanted?.url === url) this.wanted = region;
        else {
          if (!follows || !this.underWay?.follows) this.reading?.abort(new Error('Another region is asked for'));
          this.want(region);
        }
      }
      return this.latest ?? {};
    }

    private unwant() {
      this.failure = undefined;
      if (!this.wanted) return;
      this.wanted = undefined;
      this.reading?.abort(new Error('No longer asked for'));
      this.answer();
    }

    private createChannel(data: Volume, info: ChannelsInfo['em'], stats: Grid['stats']): ChannelInfo {
      const i = info!;
      return {
        data,
        color: i.color,
        wireframe: i.wireframe,
        opacity: i.opacity,
        isoValue: i.isoValue.kind === 'relative' ? i.isoValue : Volume.IsoValue.toRelative(i.isoValue, stats),
      };
    }

    override dispose() {
      this.stop();
      super.dispose();
    }

    getDescription() {
      if (this.params.entry.params.view.name === 'selection-box') return 'Selection';
      if (this.params.entry.params.view.name === 'camera-target') return 'Camera';
      if (this.params.entry.params.view.name === 'box') return 'Static Box';
      if (this.params.entry.params.view.name === 'cell') return 'Cell';
      return '';
    }

    constructor(
      public plugin: PluginContext,
      public data: VolumeServerInfo.Data,
    ) {
      super(plugin, {} as any);

      this.infoMap = new Map<string, VolumeServerInfo.EntryData>();
      this.data.entries.forEach((info) => this.infoMap.set(info.dataId, info));
      this.updateQueue = new SingleAsyncQueue();
    }
  }
}
