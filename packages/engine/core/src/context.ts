/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { produce } from '@molstar/core/util/produce';
import { Vector } from '@molstar/core/data/immutable';
import { merge, type Observable, skip, Subscription } from 'rxjs';
import { debounceTime, filter, take, throttleTime } from 'rxjs/operators';
import {
  Canvas3D,
  Canvas3DContext,
  getCanvas3DParams,
  type PartialCanvas3DProps,
} from '@molstar/graphics/canvas3d/canvas3d';
import { EffectList } from '@molstar/graphics/canvas3d/effects/effect-list';
import { ExtensionProviders } from '@molstar/engine/extension-kinds';
import { getLightMode, type LightMode, lightModeProps } from '@molstar/graphics/canvas3d/light-mode';
import { PassRegistry } from '@molstar/graphics/canvas3d/passes/pass-set';
import type { GraphicsBackendDescriptor } from '@molstar/graphics/gl/backend';
import { resizeCanvas } from '@molstar/graphics/canvas3d/util';
import { Vec2 } from '@molstar/core/math/linear-algebra';
import { CustomProperty } from '@molstar/model/props/common/custom-property';
import { type Model, QueryWorkMeter, type Structure } from '@molstar/model/model/structure';
import { PluginStateObject as SO } from '@molstar/engine/state/objects';
import { DataBuilder } from '@molstar/engine/state/builder/data';
import { StructureBuilder } from '@molstar/engine/state/builder/structure';
import { DataFormatRegistry } from '@molstar/engine/state/formats/registry';
import { BondProviderRegistry } from '@molstar/engine/state/bonds/registry';
import { StructureSelectionQueryRegistry } from '@molstar/engine/state/queries/structure/registry';
import { PluginAnimationManager } from '@molstar/engine/state/manager/animation';
import { CameraManager } from '@molstar/engine/state/manager/camera';
import { InteractivityManager } from '@molstar/engine/state/manager/interactivity';
import { type LociLabel, LociLabelManager } from '@molstar/engine/state/manager/loci-label';
import { PluginStateSnapshotManager } from '@molstar/engine/state/manager/snapshots';
import { StructureComponentManager } from '@molstar/engine/state/manager/structure/component';
import { StructureFocusManager } from '@molstar/engine/state/manager/structure/focus';
import { StructureHierarchyManager } from '@molstar/engine/state/manager/structure/hierarchy';
import type { StructureHierarchyRef } from '@molstar/engine/state/manager/structure/hierarchy-state';
import { StructureMeasurementManager } from '@molstar/engine/state/manager/structure/measurement';
import { StructureSelectionManager } from '@molstar/engine/state/manager/structure/selection';
import { ParticleHierarchyManager } from '@molstar/engine/state/manager/particles/hierarchy';
import { VolumeHierarchyManager } from '@molstar/engine/state/manager/volume/hierarchy';
import { MarkdownExtensionManager } from '@molstar/engine/state/manager/markdown-extensions';
import { type LeftPanelTabName, PluginLayout } from '@molstar/engine/layout';
import { Representation } from '@molstar/graphics/repr/representation';
import { ParticleRepresentationRegistry } from '@molstar/graphics/repr/particles/registry';
import { StructureRepresentationRegistry } from '@molstar/graphics/repr/structure/registry';
import { VolumeRepresentationRegistry } from '@molstar/graphics/repr/volume/registry';
import { StateTransform } from '@molstar/core/state';
import { RuntimeContext, Task } from '@molstar/core/task';
import { ColorTheme } from '@molstar/graphics/theme/color';
import { SizeTheme } from '@molstar/graphics/theme/size';
import type { ThemeRegistryContext } from '@molstar/graphics/theme/theme';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { Color } from '@molstar/core/util/color';
import { fetchData } from '@molstar/core/util/data-source';
import { isDebugMode, isProductionMode } from '@molstar/core/util/debug';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { EmptyKeyInput, type KeyInput, ModifiersKeys } from '@molstar/core/util/input/input-observer';
import { LogEntry } from '@molstar/core/util/log-entry';
import { objectForEach } from '@molstar/core/util/object';
import { RxEventHelper } from '@molstar/core/util/rx-event-helper';
import { PluginAnimationLoop } from '@molstar/engine/animation-loop';
import { BuiltInPluginBehaviors } from '@molstar/engine/behavior/built-in';
import { PluginBehavior } from '@molstar/engine/behavior/behavior';
import { PluginCommandManager } from '@molstar/engine/command';
import { PluginCommands } from '@molstar/engine/commands';
import { PluginConfig, PluginConfigManager } from '@molstar/engine/config';
import type { PluginRegistryEntry, PluginSpec } from '@molstar/engine/spec';
import { registerEntries } from '@molstar/engine/registry-entry';
import { checkDefaultThemes } from '@molstar/engine/registry-check';
import { PluginState } from '@molstar/engine/state';
import { SubstructureParentHelper } from '@molstar/engine/util/substructure-parent-helper';
import { TaskManager } from '@molstar/engine/util/task-manager';
import { PluginToastManager } from '@molstar/engine/util/toast';
import { ViewportScreenshotHelper } from '@molstar/engine/util/viewport-screenshot';
import { PLUGIN_VERSION } from '@molstar/engine/version';
import { setSaccharideCompIdMapType } from '@molstar/model/model/structure/structure/carbohydrates/constants';
import { DragAndDropManager } from '@molstar/engine/state/manager/drag-and-drop';
import { ErrorContext } from '@molstar/core/util/error-context';
import { PluginContainer } from '@molstar/engine/container';
import { PluginPendingWork } from '@molstar/engine/util/pending-work';
import {
  addRepresentationsToCanvas,
  removeRepresentationsFromCanvas,
} from '@molstar/engine/behavior/static/representation';
import type { Volume } from '@molstar/model/model/volume';

export type PluginInitializedState = { kind: 'no' } | { kind: 'yes' } | { kind: 'error'; error: any };

/** `PluginSpec` keys removed in 6.0; the constructor rejects them with a pointer to registry entries. */
const REMOVED_SPEC_KEYS = ['actions', 'animations', 'customFormats'] as const;

/**
 * The entries `log.entries` keeps at least, the last ones: every evaluated transform logs its timing, so an unbounded log grew by
 * tens of MB over a long session (perf-audit-2 12/B3). The classic Log shows the last 10.
 */
const LogSize = 1000;
/** What the log grows past `LogSize` before it is cut back: a cut copies what it keeps, so not one an entry. */
const LogSlack = 250;

export class PluginContext {
  runTask = <T>(task: Task<T>, params?: { useOverlay?: boolean }) => this.managers.task.run(task, params);
  resolveTask = <T>(object: Task<T> | T | undefined) => {
    if (!object) return void 0;
    if (Task.is(object)) return this.runTask(object);
    return object;
  };

  protected subs: Subscription[] = [];
  /** What follows the attached canvas's streams: ended when it is detached (`detachCanvas3d`). */
  private canvasSubs: Subscription[] = [];
  private initCanvas3dPromiseCallbacks: [res: () => void, rej: (err: any) => void] = [() => {}, () => {}];
  private _isInitialized = false;
  private initializedPromiseCallbacks: [res: () => void, rej: (err: any) => void] = [() => {}, () => {}];

  private disposed = false;
  private container: PluginContainer | undefined = void 0;
  private ev = RxEventHelper.create();

  /**
   * The work the engine started and has not finished outside its state updates (tasks, commands, the focus
   * representation's and volume streaming's updates, scheduled immediates and timers): what a host waits on to know the
   * engine is idle, with `behaviors.state.isUpdating` and the canvas's `isIdle`.
   */
  readonly pendingWork = new PluginPendingWork();
  readonly config = new PluginConfigManager(this.spec.config); // needed to init state
  readonly state = new PluginState(this);
  readonly commands = new PluginCommandManager(this.pendingWork);

  private canvas3dInit = this.ev.behavior<boolean>(false);
  private canvas3dAttached = this.ev.behavior<Canvas3D | undefined>(undefined);
  readonly behaviors = {
    state: {
      isAnimating: this.ev.behavior<boolean>(false),
      isUpdating: this.ev.behavior<boolean>(false),
      // TODO: should there be separate "updated" event?
      //   Often, this is used to indicate that the state has updated
      //   and it might not be the best way to react to state updates.
      isBusy: this.ev.behavior<boolean>(false),
    },
    interaction: {
      hover: this.ev.behavior<InteractivityManager.HoverEvent>({
        current: Representation.Loci.Empty,
        modifiers: ModifiersKeys.None,
        buttons: 0,
        button: 0,
      }),
      click: this.ev.behavior<InteractivityManager.ClickEvent>({
        current: Representation.Loci.Empty,
        modifiers: ModifiersKeys.None,
        buttons: 0,
        button: 0,
      }),
      drag: this.ev.behavior<InteractivityManager.DragEvent>({
        current: Representation.Loci.Empty,
        modifiers: ModifiersKeys.None,
        buttons: 0,
        button: 0,
        pageStart: Vec2(),
        pageEnd: Vec2(),
      }),
      key: this.ev.behavior<KeyInput>(EmptyKeyInput),
      keyReleased: this.ev.behavior<KeyInput>(EmptyKeyInput),
      selectionMode: this.ev.behavior<boolean>(false),
    },
    labels: {
      highlight: this.ev.behavior<{ labels: ReadonlyArray<LociLabel> }>({ labels: [] }),
    },
    layout: {
      leftPanelTabName: this.ev.behavior<LeftPanelTabName>('root'),
    },
    canvas3d: {
      // TODO: remove in 4.0?
      initialized: this.canvas3dInit.pipe(
        filter((v) => !!v),
        take(1),
      ),
      /**
       * The canvas attached now, `undefined` while none is: each canvas attached (`initViewer`, `attachCanvas3d`, again
       * after `detachCanvas3d`). A behavior that follows the canvas (its camera) follows this, not `initialized`, which
       * tells only the first.
       */
      attached: this.canvas3dAttached as Observable<Canvas3D | undefined>,
    },
  } as const;

  readonly canvas3dInitialized = new Promise<void>((res, rej) => {
    this.initCanvas3dPromiseCallbacks = [res, rej];
  });

  /**
   * What the canvas reports as failed, told the user (the log: a UI's notifications): GPU memory not got, a
   * representation the canvas updated itself (a new graphics context) failing, by the cell that owns it where one
   * does (not its cell's error: its update was not the state's)
   */
  private logCanvas3dFailures() {
    const canvas3d = this.canvas3d!;
    this.canvasSubs.push(canvas3d.outOfMemory.subscribe((message) => this.log.error(message)));
    this.canvasSubs.push(
      canvas3d.representationFailed.subscribe(({ repr, error }) => {
        let name = repr.label;
        for (const cell of this.state.data.cells.values()) {
          if ((cell.obj?.data as { repr?: unknown } | undefined)?.repr !== repr) continue;
          name = cell.obj!.label;
          break;
        }
        const backend = canvas3d.graphics.capabilities.backend;
        const reason = error instanceof Error ? error.message : String(error);
        this.log.error(`'${name}' could not be drawn with ${backend}: ${reason}`);
      }),
    );
  }

  /**
   * A canvas set by a subclass itself (not `initViewer`'s, e.g. a headless one) or attached: told as initialized, so
   * what waits for it (`behaviors.canvas3d.initialized`, `.attached`, `canvas3dInitialized`: a behavior following the
   * camera) does
   */
  protected canvas3dReady() {
    this.logCanvas3dFailures();
    this.canvas3dInit.next(true);
    this.canvas3dAttached.next(this.canvas3d);
    this.pendingWork.schedule('canvas initialized', () => this.initCanvas3dPromiseCallbacks[0]());
  }

  /**
   * Attaches a canvas made outside `initViewer` (a headless renderer, a host's own context), before or after a load:
   * the representations that exist are added to it, so a canvas attached after a load draws the scene. Its streams
   * (interaction, input, failures) are followed until `detachCanvas3d`. The animation loop is not started: a host
   * without frames (Node) drives it through `animationLoop.tick`, others call `animationLoop.start()`.
   */
  attachCanvas3d(canvas3d: Canvas3D, canvas3dContext: Canvas3DContext) {
    if (this.disposed) throw new Error('Cannot attach a canvas to a disposed context');
    if (this.canvas3d) throw new Error('A canvas is already attached: detach it first');
    (this.canvas3dContext as Canvas3DContext | undefined) = canvas3dContext;
    (this.canvas3d as Canvas3D | undefined) = canvas3d;
    try {
      // a DOM context (a canvas element) can take screenshots; a headless one has its renderer's images
      if (canvas3dContext.canvas) {
        (this.helpers.viewportScreenshot as ViewportScreenshotHelper) = new ViewportScreenshotHelper(this);
      }
      this.followCanvas3d();
      this.canvas3dReady();
      addRepresentationsToCanvas(this);
    } catch (e) {
      // nothing half attached: the canvas is the caller's again, the scene as it was
      this.detachCanvas3d();
      throw e;
    }
  }

  /**
   * Detaches the canvas, keeping the scene: its representations are removed from it (not destroyed) and its streams no
   * longer followed; the loop stops. Returns the canvas and its context, not disposed: they are the caller's (a canvas
   * of `initViewer` is disposed with the plugin unless detached). Attaching again (`attachCanvas3d`) draws the scene.
   */
  detachCanvas3d(): { canvas3d: Canvas3D; canvas3dContext: Canvas3DContext | undefined } | undefined {
    const canvas3d = this.canvas3d;
    if (!canvas3d) return undefined;
    const canvas3dContext = this.canvas3dContext;
    this.animationLoop.stop();
    this.animationLoop.unfollowWake();
    for (const s of this.canvasSubs) s.unsubscribe();
    this.canvasSubs = [];
    removeRepresentationsFromCanvas(this, canvas3d);
    (this.canvas3d as Canvas3D | undefined) = undefined;
    (this.canvas3dContext as Canvas3DContext | undefined) = undefined;
    (this.helpers.viewportScreenshot as ViewportScreenshotHelper | undefined) = undefined;
    this.canvas3dInit.next(false);
    this.canvas3dAttached.next(undefined);
    return { canvas3d, canvas3dContext };
  }

  /** Forwards the attached canvas's interaction and input to the plugin's behaviors, and logs its context changes. */
  private followCanvas3d() {
    const canvas3d = this.canvas3d!;
    this.canvasSubs.push(
      canvas3d.interaction.click.subscribe((e) => {
        // a tool's own representations' clicks are its own (`InteractivityManager.clickOwners`)
        if (!this.managers.interactivity?.clickOwners.owns(e.current.repr)) this.behaviors.interaction.click.next(e);
      }),
    );
    this.canvasSubs.push(canvas3d.interaction.drag.subscribe((e) => this.behaviors.interaction.drag.next(e)));
    this.canvasSubs.push(canvas3d.interaction.hover.subscribe((e) => this.behaviors.interaction.hover.next(e)));
    this.canvasSubs.push(
      canvas3d.input.resize
        .pipe(debounceTime(50), throttleTime(100, undefined, { leading: false, trailing: true }))
        .subscribe(() => this.handleResize()),
    );
    this.canvasSubs.push(canvas3d.input.keyDown.subscribe((e) => this.behaviors.interaction.key.next(e)));
    this.canvasSubs.push(canvas3d.input.keyUp.subscribe((e) => this.behaviors.interaction.keyReleased.next(e)));
    this.canvasSubs.push(
      canvas3d.xr.isPresenting.subscribe((e) => this.log.info(`WebXR ${e ? 'enabled' : 'disabled'}`)),
    );
    this.canvasSubs.push(canvas3d.xr.requestFailed.subscribe((e) => this.log.error(`WebXR request failed: ${e}`)));
    this.canvasSubs.push(
      canvas3d.contextChanged.subscribe(({ reason }) => {
        const backend = this.canvas3d?.graphics.capabilities.backend;
        if (reason === 'fallback') this.log.warn(`Graphics context lost, continuing with ${backend}`);
        else if (reason === 'restore') this.log.info(`Graphics context restored (${backend})`);
        else this.log.info(`Graphics backend: ${backend}`);
        this.events.canvas3d.backendChanged.next(void 0);
        // what the device draws changed with it (`getUnsupportedReasons`)
        this.events.canvas3d.settingsUpdated.next(void 0);
      }),
    );
  }

  readonly initialized = new Promise<void>((res, rej) => {
    this.initializedPromiseCallbacks = [res, rej];
  });

  get isInitialized() {
    return this._isInitialized;
  }

  readonly canvas3dContext: Canvas3DContext | undefined;
  readonly canvas3d: Canvas3D | undefined;
  /**
   * The post-processing effects the plugin's canvas draws (`Canvas3D.effects`, the same list): those of the registered
   * entries (`PluginRegistryEntry.canvas3d.effects`), none where no entry lists any
   */
  readonly canvas3dEffects = new EffectList();
  /** The providers of the extension kinds its entries registered (`PluginRegistryEntry.kinds`), per kind */
  readonly extensionProviders = new ExtensionProviders();
  /**
   * The optional passes of the canvas's context (`Canvas3DContext.Attribs.passes`, the same registry) where the plugin
   * makes the context: those of the registered entries (`PluginRegistryEntry.canvas3d.passes`), none where no entry
   * lists any. A context given (`initViewerAsync`) draws with its own: this is then that context's registry (what the
   * settings show), the entries' passes not drawn
   */
  readonly canvas3dPasses = new PassRegistry();
  readonly layout = new PluginLayout(this);
  readonly animationLoop = new PluginAnimationLoop(this);

  readonly representation = {
    structure: {
      registry: new StructureRepresentationRegistry(),
      themes: {
        colorThemeRegistry: ColorTheme.createRegistry(),
        sizeThemeRegistry: SizeTheme.createRegistry(),
      } as ThemeRegistryContext,
    },
    volume: {
      registry: new VolumeRepresentationRegistry(),
      themes: {
        colorThemeRegistry: ColorTheme.createRegistry(),
        sizeThemeRegistry: SizeTheme.createRegistry(),
      } as ThemeRegistryContext,
    },
    particles: {
      registry: new ParticleRepresentationRegistry(),
      themes: {
        colorThemeRegistry: ColorTheme.createRegistry(),
        sizeThemeRegistry: SizeTheme.createRegistry(),
      } as ThemeRegistryContext,
    },
  } as const;

  readonly query = {
    structure: {
      registry: new StructureSelectionQueryRegistry(),
    },
  } as const;

  readonly dataFormats = new DataFormatRegistry();
  /** Where structures' bonds can come from, chosen by name in the structure transforms. */
  readonly bondProviders = new BondProviderRegistry();

  readonly builders = {
    data: new DataBuilder(this),
    structure: void 0 as any as StructureBuilder,
  };

  build() {
    return this.state.data.build();
  }

  readonly helpers = {
    substructureParent: new SubstructureParentHelper(this),
    viewportScreenshot: void 0 as ViewportScreenshotHelper | undefined,
  } as const;

  private readonly assetManager = this.spec.assetManager?.() ?? { manager: new DefaultAssetManager() };

  readonly managers = {
    structure: {
      hierarchy: new StructureHierarchyManager(this),
      component: new StructureComponentManager(this),
      measurement: new StructureMeasurementManager(this),
      selection: new StructureSelectionManager(this),
      focus: new StructureFocusManager(this),
    },
    volume: {
      hierarchy: new VolumeHierarchyManager(this),
    },
    particles: {
      hierarchy: new ParticleHierarchyManager(this),
    },
    interactivity: void 0 as any as InteractivityManager,
    camera: new CameraManager(this),
    animation: new PluginAnimationManager(this),
    snapshot: new PluginStateSnapshotManager(this),
    lociLabels: void 0 as any as LociLabelManager,
    toast: new PluginToastManager(this),
    asset: this.assetManager.manager,
    task: new TaskManager(this.pendingWork),
    markdownExtensions: new MarkdownExtensionManager(this),
    dragAndDrop: new DragAndDropManager(this),
  } as const;

  readonly events = {
    log: this.ev<LogEntry>(),
    task: this.managers.task.events,
    canvas3d: {
      settingsUpdated: this.ev(),
      /** after the graphics backend changed (`setGraphicsBackends`, or a fallback after a context was lost for good) */
      backendChanged: this.ev(),
    },
  } as const;

  readonly customModelProperties = new CustomProperty.Registry<Model>();
  readonly customStructureProperties = new CustomProperty.Registry<Structure>();
  readonly customVolumeProperties = new CustomProperty.Registry<Volume>();

  readonly customStructureControls = new Map<
    string,
    { new (): any /* constructible react components with <action.customControl /> */ }
  >();
  readonly customImportControls = new Map<
    string,
    { new (): any /* constructible react components with <action.customControl /> */ }
  >();
  readonly genericRepresentationControls = new Map<
    string,
    (selection: StructureHierarchyManager['selection']) => [StructureHierarchyRef[], string]
  >();

  /**
   * A helper for collecting and notifying errors
   * in async contexts such as custom properties.
   *
   * Individual extensions are responsible for using this
   * context and displaying the errors in appropriate ways.
   */
  readonly errorContext = new ErrorContext();

  /**
   * Used to store application specific custom state which is then available
   * to State Actions and similar constructs via the PluginContext.
   */
  readonly customState: unknown = Object.create(null);

  /**
   * Sets the canvas props and emits `events.canvas3d.settingsUpdated`, so a reader of `canvas3d.props` can follow.
   * Prefer this (or `PluginCommands.Canvas3D.SetSettings`) over `canvas3d.setProps`, which emits nothing. Not for
   * per-frame use: it emits on every call.
   */
  setCanvas3DProps(props: PartialCanvas3DProps) {
    if (!this.canvas3d) return;
    this.canvas3d.setProps(props);
    this.events.canvas3d.settingsUpdated.next(void 0);
  }

  /**
   * Sets the canvas props to their defaults, those of the effects it lists too (an extension's effects, not only the
   * built-in ones: `getCanvas3DParams`), and its context's display range to its default (the light mode then the
   * default one); emits `events.canvas3d.settingsUpdated` once
   */
  resetCanvas3DProps() {
    if (!this.canvas3d) return;
    this.canvas3d.setProps(PD.getDefaultValues(getCanvas3DParams(this.canvas3dEffects)));
    if (this.canvas3dContext) {
      this.setOwnContextProps({ displayRange: Canvas3DContext.Params.displayRange.defaultValue });
    }
    this.events.canvas3d.settingsUpdated.next(void 0);
  }

  /**
   * The light mode (`LightMode`): of the canvas's colour space and tone mapping and its context's display
   * range; `classic` without a canvas
   */
  get lightMode(): LightMode {
    if (!this.canvas3d || !this.canvas3dContext) return 'classic';
    return getLightMode(this.canvas3d.props, this.canvas3dContext.props.displayRange);
  }

  /**
   * Sets a light mode: its canvas props and its context's display range (`lightModeProps`), and emits
   * `events.canvas3d.settingsUpdated` once; `custom` sets nothing. A display range it asks for that the canvas can't
   * show is logged (`warnDisplayRange`)
   */
  setLightMode(mode: LightMode) {
    const props = lightModeProps(mode);
    if (!props || !this.canvas3d || !this.canvas3dContext) return;
    this.canvas3d.setProps(props.canvas);
    const before = this.canvas3dContext.props.displayRange;
    this.setOwnContextProps(props.context);
    if (props.context.displayRange !== before) this.warnDisplayRange(props.context.displayRange);
    this.events.canvas3d.settingsUpdated.next(void 0);
  }

  /**
   * The context's changes of its own (`Canvas3DContext.changed`: the display range following the screen) emitted as
   * `settingsUpdated`; those this plugin makes are emitted once, by its setter
   */
  private followContextChanges(changed: Observable<unknown>) {
    this.subs.push(
      changed.pipe(skip(1)).subscribe(() => {
        if (!this.settingContextProps) this.events.canvas3d.settingsUpdated.next(void 0);
      }),
    );
  }

  /** whether the context's props are being set by this plugin: its `changed` then not emitted again (`settingsUpdated`) */
  private settingContextProps = false;
  private setOwnContextProps(props: Partial<Canvas3DContext.Props>) {
    this.settingContextProps = true;
    try {
      this.canvas3dContext!.setProps(props);
    } finally {
      this.settingContextProps = false;
    }
  }

  /**
   * Sets the canvas context props (transparency, resolution, ...) and emits `events.canvas3d.settingsUpdated`, unless
   * `silent` (canvas props set right after emit it, the settings then read once, as they end up). A display range
   * asked for that the canvas can't show is logged (`warnDisplayRange`)
   */
  setCanvas3DContextProps(props: Partial<Canvas3DContext.Props>, options?: { silent?: boolean }) {
    if (!this.canvas3dContext) return;
    const before = this.canvas3dContext.props.displayRange;
    this.setOwnContextProps(props);
    if (props.displayRange !== undefined && props.displayRange !== before) this.warnDisplayRange(props.displayRange);
    if (!options?.silent) this.events.canvas3d.settingsUpdated.next(void 0);
  }

  /**
   * Logs a display range just asked for that the canvas can't show (`Canvas3DContext.displayRange`): extended forced,
   * or automatic on an HDR screen; not automatic on a standard screen (standard as it should be)
   */
  private warnDisplayRange(asked: string) {
    const context = this.canvas3dContext;
    if (!context || context.displayRange === 'extended') return;
    if (asked === 'extended' || (asked === 'auto' && context.hdrScreen)) {
      this.log.warn(
        'The extended display range is not available here (it needs WebGPU and a browser that shows a canvas above white): showing the standard range.',
      );
    }
  }

  async initViewerAsync(canvas: HTMLCanvasElement, container: HTMLDivElement, canvas3dContext?: Canvas3DContext) {
    return await this._initViewer(canvas, container, canvas3dContext);
  }

  async initContainerAsync(options?: { canvas3dContext?: Canvas3DContext }) {
    return await this._initContainer(options);
  }

  async mountAsync(target: HTMLElement, initOptions?: { canvas3dContext?: Canvas3DContext }) {
    return await this._mount(target, initOptions);
  }

  /** The container being made: mounts while it is made (e.g. a component mounted twice) wait for the same one. */
  private containerInit?: Promise<boolean>;

  private _initContainer(options?: { canvas3dContext?: Canvas3DContext }) {
    if (this.container) return Promise.resolve(true);
    this.containerInit ??= this._createContainer(options).finally(() => {
      this.containerInit = undefined;
    });
    return this.containerInit;
  }

  private async _createContainer(options?: { canvas3dContext?: Canvas3DContext }) {
    const container = new PluginContainer({ canvas: options?.canvas3dContext?.canvas });
    if (!(await this._initViewer(container.canvas, container.parent, options?.canvas3dContext))) {
      return false;
    }
    this.container = container;
    return true;
  }

  /**
   * Mount the plugin into the target element (assumes the target has "relative"-like positioninig).
   * If initContainer wasn't called separately before, initOptions will be passed to it.
   */
  private async _mount(target: HTMLElement, initOptions?: { canvas3dContext?: Canvas3DContext }) {
    if (this.disposed) throw new Error('Cannot mount a disposed context');

    if (!(await this._initContainer(initOptions))) return false;
    this.container?.mount(target);
    this.handleResize();
    return true;
  }

  unmount() {
    this.container?.unmount();
  }

  private async _initViewer(canvas: HTMLCanvasElement, container: HTMLDivElement, canvas3dContext?: Canvas3DContext) {
    try {
      this.layout.setRoot(container);
      if (this.spec.layout && this.spec.layout.initial) this.layout.setProps(this.spec.layout.initial);

      if (!canvas3dContext) {
        // the default ones' code is fetched where none are given: a bundle that gives its own never carries it
        const backends =
          this.config.get(PluginConfig.General.GraphicsBackends) ??
          (await import('@molstar/graphics/gl/backends/default')).getDefaultGraphicsBackends();
        this._graphicsBackends = backends;
        canvas3dContext = await Canvas3DContext.create(
          canvas,
          this.managers.asset,
          backends,
          {
            antialias: !(this.config.get(PluginConfig.General.DisableAntialiasing) ?? false),
            preserveDrawingBuffer: !(this.config.get(PluginConfig.General.DisablePreserveDrawingBuffer) ?? false),
            passes: this.canvas3dPasses,
            failIfMajorPerformanceCaveat: !(this.config.get(PluginConfig.General.AllowMajorPerformanceCaveat) ?? false),
            powerPreference: this.config.get(PluginConfig.General.PowerPreference) || 'high-performance',
            handleResize: this.handleResize,
          },
          {
            pixelScale: this.config.get(PluginConfig.General.PixelScale) || 1,
            pickScale: this.config.get(PluginConfig.General.PickScale) || 0.25,
            transparency: this.config.get(PluginConfig.General.Transparency) || 'wboit',
            resolutionMode: this.config.get(PluginConfig.General.ResolutionMode) || 'auto',
          },
        );
        // Disposed while the context was made (asynchronously): it is ours to free, and nothing is built on it.
        if (this.disposed) {
          canvas3dContext.dispose();
          return false;
        }
      }
      if (canvas3dContext.passes.set !== this.canvas3dPasses) {
        // a context given: its passes are what the canvas draws (and the settings show)
        (this as { canvas3dPasses: PassRegistry }).canvas3dPasses = canvas3dContext.passes.set;
        this.subs.push(this.canvas3dPasses.changed.subscribe(() => this.events.canvas3d.settingsUpdated.next(void 0)));
      }
      (this.canvas3dContext as Canvas3DContext) = canvas3dContext;
      // the context's changes of its own (the display range following the screen): the settings say what is in effect
      if (canvas3dContext.changed) this.followContextChanges(canvas3dContext.changed);
      (this.canvas3d as Canvas3D) = Canvas3D.create(this.canvas3dContext!, {}, {}, { effects: this.canvas3dEffects });
      this.canvas3dInit.next(true);
      this.canvas3dAttached.next(this.canvas3d);
      let props = this.spec.canvas3d;

      const backgroundColor = Color(0xfcfbf9);
      if (!props) {
        this.setCanvas3DProps({ renderer: { backgroundColor } });
      } else {
        if (props.renderer?.backgroundColor === void 0) {
          props = produce(props, (p) => {
            if (p.renderer) p.renderer.backgroundColor = backgroundColor;
            else p.renderer = { backgroundColor };
          });
        }
        this.setCanvas3DProps(props);
      }
      this.animationLoop.start();
      (this.helpers.viewportScreenshot as ViewportScreenshotHelper) = new ViewportScreenshotHelper(this);

      this.followCanvas3d();
      this.logCanvas3dFailures();
      this.subs.push(this.layout.events.updated.subscribe(() => requestAnimationFrame(() => this.handleResize())));

      this.handleResize();
      // a viewer made after a load draws what is there
      addRepresentationsToCanvas(this);

      this.pendingWork.schedule('canvas initialized', () => this.initCanvas3dPromiseCallbacks[0]());
      return true;
    } catch (e) {
      this.log.error('' + e);
      console.error(e);
      this.pendingWork.schedule('canvas initialization failed', () => this.initCanvas3dPromiseCallbacks[1](e));
      return false;
    }
  }

  private _graphicsBackends: readonly GraphicsBackendDescriptor[] = [];

  /** The backends the context was created from (none when the context was passed in), see `setGraphicsBackends` */
  get graphicsBackends(): readonly GraphicsBackendDescriptor[] {
    return this._graphicsBackends;
  }

  /**
   * Switches the graphics backend to the first of `backends` that can be created (e.g. a subset of
   * `graphicsBackends`), keeping the scene (see `Canvas3DContext.setBackend`); false, keeping the current backend, if
   * none can be created
   */
  async setGraphicsBackends(backends: readonly GraphicsBackendDescriptor[]) {
    if (!this.canvas3dContext?.setBackend) return false;
    return this.canvas3dContext.setBackend(backends);
  }

  handleResize = () => {
    const canvas = this.canvas3dContext?.canvas;
    const container = this.layout.root;
    if (container && canvas) {
      resizeCanvas(canvas, container, this.canvas3dContext.pixelScale);
      this.canvas3dContext.syncPixelScale();
      this.canvas3d?.requestResize();
    }
  };

  readonly log = {
    entries: Vector.empty<LogEntry>(),
    entry: (e: LogEntry) => this.events.log.next(e),
    error: (msg: string) => this.events.log.next(LogEntry.error(msg)),
    message: (msg: string) => this.events.log.next(LogEntry.message(msg)),
    info: (msg: string) => this.events.log.next(LogEntry.info(msg)),
    warn: (msg: string) => this.events.log.next(LogEntry.warning(msg)),
  };

  /**
   * This should be used in all transform related request so that it could be "spoofed" to allow
   * "static" access to resources.
   */
  readonly fetch = fetchData;

  /** return true is animating or updating */
  get isBusy() {
    return this.behaviors.state.isAnimating.value || this.behaviors.state.isUpdating.value;
  }

  get selectionMode() {
    return this.behaviors.interaction.selectionMode.value;
  }

  set selectionMode(mode: boolean) {
    this.behaviors.interaction.selectionMode.next(mode);
  }

  /**
   * Runs `f` as one transaction of the data state. A script that loads or changes many structures should wrap its
   * commits in it: each commit outside a transaction pays the per-change work of the managers and behaviors (the
   * structure hierarchy, measurements, the representations' visibility), so N structures cost O(N²); inside, that
   * work runs once at the end (about 2–3× faster at 200 structures, perf-audit-2 12/14/N3).
   */
  dataTransaction(
    f: (ctx: RuntimeContext) => Promise<void> | void,
    options?: { canUndo?: string | boolean; rethrowErrors?: boolean },
  ) {
    return this.runTask(this.state.data.transaction(f, options));
  }

  clear(resetViewportSettings = false) {
    if (resetViewportSettings) this.resetCanvas3DProps();
    return PluginCommands.State.RemoveObject(this, { state: this.state.data, ref: StateTransform.RootRef });
  }

  dispose(options?: { doNotForceWebGLContextLoss?: boolean; doNotDisposeCanvas3DContext?: boolean }) {
    if (this.disposed) return;

    for (const s of this.subs) {
      s.unsubscribe();
    }
    this.subs = [];
    this.queryWork.dispose();
    for (const s of this.canvasSubs) s.unsubscribe();
    this.canvasSubs = [];

    this.layout.dispose();
    this.managers.markdownExtensions.audio.dispose();
    this.animationLoop.dispose();
    this.commands.dispose();
    this.canvas3d?.dispose();
    if (!options?.doNotDisposeCanvas3DContext) {
      this.canvas3dContext?.dispose(options);
    }
    this.ev.dispose();
    this.state.dispose();
    this.helpers.substructureParent.dispose();

    objectForEach(this.managers, (m) => {
      if (m === this.managers.asset && this.assetManager.disposeWithPlugin === false) return;
      (m as any)?.dispose?.();
    });
    objectForEach(this.managers.structure, (m) => (m as any)?.dispose?.());
    objectForEach(this.managers.volume, (m) => (m as any)?.dispose?.());

    this.unmount();
    this.container = undefined;
    (this.customState as any) = {};
    this.pendingWork.dispose();

    this.disposed = true;
  }

  /** The work of the queries of the change being made to the data, which have one bound together (`query-work.ts`). */
  readonly queryWork = new QueryWorkMeter();

  private initBehaviorEvents() {
    // the effects listed or not change the canvas's settings (`getCanvas3DParams`), the passes composed or not too
    // (their settings hidden or shown)
    const settingsUpdated = () => this.events.canvas3d.settingsUpdated.next(void 0);
    this.subs.push(this.canvas3dEffects.changed.subscribe(settingsUpdated));
    this.subs.push(this.canvas3dPasses.changed.subscribe(settingsUpdated));
    this.subs.push(
      merge(this.state.data.behaviors.isUpdating, this.state.behaviors.behaviors.isUpdating).subscribe((u) => {
        if (this.behaviors.state.isUpdating.value !== u) this.behaviors.state.isUpdating.next(u);
      }),
    );

    // (one bound for the queries of a change, of what is made of this plugin's structures)
    const { isUpdating } = this.state.data.behaviors;
    this.subs.push(isUpdating.subscribe((isChanging) => this.queryWork.set(isChanging)));
    this.queryWork.left = () => {
      let left = 0;
      for (const cell of this.state.data.cells.values())
        if (cell.status === 'pending' || cell.status === 'processing') left++;
      return left;
    };
    this.subs.push(
      this.state.data.events.cell.stateUpdated.subscribe(({ cell }) => {
        if (cell.status === 'ok' && SO.Molecule.Structure.is(cell.obj)) this.queryWork.owns(cell.obj.data);
      }),
    );

    const timeoutMs = this.config.get(PluginConfig.General.IsBusyTimeoutMs) || 750;
    const isBusy = this.behaviors.state.isBusy;

    let timeout: any = void 0;
    const setBusy = () => {
      if (!isBusy.value) isBusy.next(true);
    };
    const reset = () => {
      if (timeout !== void 0) clearTimeout(timeout);
      timeout = void 0;
    };

    this.subs.push(
      merge(this.behaviors.state.isUpdating, this.behaviors.state.isAnimating).subscribe((v) => {
        const isUpdating = this.behaviors.state.isUpdating.value;
        const isAnimating = this.behaviors.state.isAnimating.value;

        if (isUpdating || isAnimating) {
          if (!isBusy.value) {
            reset();
            timeout = setTimeout(setBusy, timeoutMs);
          }
        } else {
          reset();
          isBusy.next(false);
        }
      }),
    );

    this.subs.push(
      this.behaviors.interaction.selectionMode.subscribe((v) => {
        if (!v) {
          this.managers.interactivity?.lociSelects.deselectAll();
        }
      }),
    );
  }

  private initBuiltInBehavior() {
    BuiltInPluginBehaviors.State.registerDefault(this);
    BuiltInPluginBehaviors.Representation.registerDefault(this);
    BuiltInPluginBehaviors.Camera.registerDefault(this);
    BuiltInPluginBehaviors.Misc.registerDefault(this);

    this.subs.push(
      merge(this.state.data.events.log, this.state.behaviors.events.log).subscribe((e) => this.events.log.next(e)),
    );
  }

  private async initBehaviors() {
    let tree = this.state.behaviors.build();

    for (const cat of Object.keys(PluginBehavior.Categories)) {
      tree
        .toRoot()
        .apply(
          PluginBehavior.CreateCategory,
          { label: (PluginBehavior.Categories as any)[cat] },
          { ref: cat, state: { isLocked: true } },
        );
    }

    // Init custom properties 1st
    for (const b of this.spec.behaviors) {
      const cat = PluginBehavior.getCategoryId(b.transformer);
      if (cat !== 'custom-props') continue;

      tree
        .to(PluginBehavior.getCategoryId(b.transformer))
        .apply(b.transformer, b.defaultParams, { ref: b.transformer.id });
    }
    await this.runTask(this.state.behaviors.updateTree(tree, { doNotUpdateCurrent: true, doNotLogTiming: true }));

    tree = this.state.behaviors.build();
    for (const b of this.spec.behaviors) {
      const cat = PluginBehavior.getCategoryId(b.transformer);
      if (cat === 'custom-props') continue;

      tree
        .to(PluginBehavior.getCategoryId(b.transformer))
        .apply(b.transformer, b.defaultParams, { ref: b.transformer.id });
    }
    await this.runTask(this.state.behaviors.updateTree(tree, { doNotUpdateCurrent: true, doNotLogTiming: true }));
  }

  /**
   * Registers the providers of one or more entries, in the fixed order of the registry contract, and returns an
   * idempotent function that removes exactly what this call registered.
   *
   * Checks every provider against existing registrations and against each other first; on a conflict it throws one
   * error listing all of them and changes nothing. Must be called after `init()` has created the managers, which is
   * the case for `spec.registry`, behaviors, and everything that runs later.
   */
  register(entry: PluginRegistryEntry | readonly PluginRegistryEntry[]): () => void {
    if (!this.managers.interactivity || !this.managers.lociLabels || !this.builders.structure) {
      throw new Error('PluginContext.register called before init()');
    }
    const undo = registerEntries(this, entry);
    // While `init()` runs the registrations are still arriving (spec registry, behaviors); it checks once at its end.
    if (this._isInitialized) this.checkDefaultThemes();
    return undo;
  }

  private readonly warnedDefaultThemes = new Set<string>();

  /** Development mode only: warns for registered representations whose default themes are not registered. */
  private checkDefaultThemes() {
    if (isProductionMode) return;
    try {
      checkDefaultThemes(this, this.warnedDefaultThemes);
    } catch (e) {
      this.log.error(`Default theme check failed: ${e}`);
    }
  }

  async init() {
    try {
      this.subs.push(
        this.events.log.subscribe((e) => {
          const entries = this.log.entries.push(e);
          this.log.entries = entries.size > LogSize + LogSlack ? Vector.of(entries.toArray().slice(-LogSize)) : entries;
        }),
      );

      this.initBehaviorEvents();
      this.initBuiltInBehavior();

      (this.managers.interactivity as InteractivityManager) = new InteractivityManager(this);
      (this.managers.lociLabels as LociLabelManager) = new LociLabelManager(this);
      (this.builders.structure as StructureBuilder) = new StructureBuilder(this);

      if (this.spec.registry?.length) this.register(this.spec.registry);

      await this.initBehaviors();

      this.log.message(`Mol* Plugin ${PLUGIN_VERSION}`);
      if (!isProductionMode) this.log.message(`Development mode enabled`);
      if (isDebugMode) this.log.message(`Debug mode enabled`);

      this.checkDefaultThemes();

      this._isInitialized = true;
      this.initializedPromiseCallbacks[0]();
    } catch (err) {
      this.initializedPromiseCallbacks[1](err);
      throw err;
    }
  }

  constructor(public spec: PluginSpec) {
    for (const key of REMOVED_SPEC_KEYS) {
      if ((spec as Record<string, unknown>)[key] !== undefined) {
        throw new Error(`PluginSpec.${key} was removed in 6.0; use registry entries (see the migration guide)`);
      }
    }
    setSaccharideCompIdMapType(this.config.get(PluginConfig.Structure.SaccharideCompIdMapType) ?? 'default');
  }
}
