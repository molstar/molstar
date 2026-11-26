/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The command surface: one definition per operation (`StructCommand`), `run` on `@molstar/ui`'s `CommandManager`,
// the command table (every id of the list, typed args and result) and `plugin.api`, generated from the table. Follows
// the commands design (the list by area, Params, Targets, Results, Running from a host), with the composition design (A
// feature), the plugin-context design (Commands and undo), the interaction design and the markdown design (their commands' shapes).

import type { AssetManager } from '@molstar/core/util/assets';
import type { Mat4 } from '@molstar/core/math/linear-algebra/3d';
import type {
  CommandDefinition,
  CommandEffect,
  CommandGroupHooks,
  CommandRunOptions,
} from '@molstar/ui/commands/types';
import type { CommandManager } from '@molstar/ui/commands/manager';
import type { BehaviorInfo, StructBehavior } from './behaviors.js';
import type { CanvasLook, ExportPlan, ImageRequest, ImageResult } from './canvas.js';
import type { SessionLevel } from './config.js';
import type { StructureContents } from './scene.js';
import type {
  LoadFilesResult,
  LoadDataArgs,
  LoadEntryArgs,
  LoadFilesArgs,
  LoadMvsArgs,
  LoadResult,
  LoadSvsArgs,
  LoadTrajectoryArgs,
  LoadUrlArgs,
  LoadVolumeArgs,
} from './formats.js';
import type { StructModels } from './models.js';
import type { PresetApplyMode } from './presets.js';
import type { LinkCommand } from './markdown.js';
import type { StructCommandResult, StructResult } from './reporting.js';
import type { StructOrigin } from './security.js';
import type { SavedFile, SessionOpenArgs, SessionOpenReport, SessionSaveArgs } from './session.js';
import type { FocusOptions, Granularity, Ref, Target, TargetInput, TargetReader } from './target.js';

/** The scope a run reads in: its origin, and what the read policy adds (allowed hosts). */
export interface RunScope {
  readonly origin: StructOrigin;
  /** The hosts the person allowed for this open (the prompt's Allow once). */
  readonly allowedHosts?: ReadonlySet<string>;
  readonly [more: string]: unknown;
}

/** What a command's `run`, `when` and params see: the plugin's, the same for every run (a run's own is its options). */
export interface StructCommandContext {
  readonly models: StructModels;
  readonly targets: TargetReader;
  /**
   * The assets this run reads through, judged by its own scope (its origin): set per run when the security feature is
   * composed. A `view` or `read` run beside the lane reads through it, never as the lane.
   */
  readonly assets?: AssetManager;
}

/** What a dry run answers: what would change, changing nothing. */
export interface SceneDiff {
  added: readonly Ref[];
  removed: readonly Ref[];
  changed: readonly Ref[];
}

/**
 * What a command's `run` returns: `@molstar/ui`'s `CommandResult`, its `data` the caller's typed `value`; `label` names
 * the run's history step (default: the command's title; a preset's is "Preset: <title>").
 */
export type StructCommandReturn<R> = StructCommandResult & { data?: R; label?: string };

/**
 * A Struct* command: `@molstar/ui`'s `CommandDefinition` over the plugin's context, with what the plugin needs beside
 * it. Its `run` returns ui's `CommandResult` with typed `data`, and fails by throwing a coded error (`failed`, its code
 * the result's `detail`); it gets the run's options as a fourth argument. The base's `view` ("open where it lives") is
 * the viewer's, mapped by the viewer spec, never in a plugin definition.
 */
export interface StructCommand<P extends object = object, R = unknown>
  extends Omit<CommandDefinition<StructCommandContext>, 'run' | 'view'> {
  /** What a run may change (`@molstar/ui`'s): decides undo and concurrency (the plugin-context design, Commands and undo). */
  effect: CommandEffect;
  /** May run from a link in a description (the security design); view and read only. */
  safe?: boolean;
  /** Default true; false: the run cannot stop, its task shows no Cancel. */
  cancellable?: boolean;
  /** Its result changes the scene's shape (the scene panel re-derives groups). */
  reshapesScene?: boolean;
  /** Takes an optional `view` (camera, image commands; the plugin-context design, Views). */
  view?: boolean;
  dryRun?(args: P, ctx: StructCommandContext, signal: AbortSignal): Promise<SceneDiff | ExportPlan>;
  /**
   * A `view` run that rebuilds the document's data (showing a snapshot step): run in one engine transaction, not checked
   * against its effect, and the redo list dropped. `snapshot.apply`, `next`, `previous` and `seek` declare it.
   */
  replacesData?: boolean;
  /** Runs with the same key in one gesture coalesce into one undo step (a drag). */
  coalesce?: string;
  /** Features or extensions the command needs (lazy ones load first); `page` for the viewer's. */
  needs?: readonly string[];
  /** Kept in the record of runs (default true). */
  record?: boolean;
  /** `options`: who asked (`origin`: the read scope, the `safe` check), the gesture, `onProgress` (updates the task). */
  run(
    args: P,
    ctx: StructCommandContext,
    signal: AbortSignal,
    options: StructRunOptions,
  ): Promise<StructCommandReturn<R>>;
}

/** A command's typed record (the commands design, Consequences: `defineCommands` returning a typed record). */
export declare function defineCommands<const T extends Record<string, StructCommand>>(commands: T): T;

/**
 * A Struct* run's options: `@molstar/ui`'s `CommandRunOptions` (`signal`, `dryRun`, `origin`, `gesture`, `onProgress`,
 * passed to the command as `run`'s fourth argument; `callerSignal` is the manager's, set for a run made inside
 * another) with `origin` narrowed to Struct*'s origins. Not `confirm`: a
 * destructive command takes it in its args.
 */
export interface StructRunOptions extends CommandRunOptions {
  /** Who asked (the security design): a load runs its reads in a scope carrying it; a link runs only `safe` commands. */
  origin?: StructOrigin;
  /** The read scope a run carries past its origin (a file's confirmed hosts); default `{ origin }`. */
  scope?: RunScope;
}

/**
 * What a group's `fn` gets: its signal, a `run` bound to the group (its runs pass the group's lane and take its
 * signal and origin unless they give their own), and `group` to nest one the same way.
 */
export interface StructGroupScope {
  readonly signal: AbortSignal;
  run<K extends string, O extends StructRunOptions = StructRunOptions>(
    id: K,
    ...rest: RunRest<K, O>
  ): Promise<StructResult<RunResult<K, O>>>;
  group<R>(
    label: string,
    fn: (scope: StructGroupScope) => Promise<R>,
    options?: { origin?: StructOrigin },
  ): Promise<StructResult<R>>;
}

export type { CommandGroupHooks };

// --- The command table ---------------------------------------------------------------------------------------------

type Cmd<A, R = void> = { args: A; result: R };
type NoArgs = Record<never, never>;
type ColorInput = string | number;
type Copy = { copy?: boolean };

/** A Seq* or plugin edit that names a structure and its chains. */
type SequenceChains = { structure: Ref; chains: readonly string[]; apart?: boolean };

export type VolumeReprType = 'isosurface' | 'direct-volume' | 'slice' | 'dots' | 'segments';
export type StreamChannels = Readonly<Record<string, { on: boolean; level?: number }>>;

export type ParticleReprType = 'spacefill' | 'orientation' | 'fibers' | 'target';
/** What a particle target is read from: an asset of the session, an entry id, or a URL. */
export type ParticleTargetSource = { file: string } | { pdb: string } | { url: string; format?: string };

/**
 * Every built-in command id with its args and result. Extensions' commands are declared by their extensions (`<id>.*`)
 * and run through the untyped form of `run`. Extended per area: each area adds its rows with `declare module` on this
 * interface (`examples/composition.ts`), shown here as one table.
 */
export interface StructCommandTable {
  // data: each load takes exactly one source; `copy` loads what is already loaded again.
  'data.load-entry': Cmd<LoadEntryArgs & Copy, LoadResult>;
  'data.load-url': Cmd<LoadUrlArgs & Copy, LoadResult>;
  'data.load-data': Cmd<LoadDataArgs & Copy, LoadResult>;
  /** The one files dispatcher (sessions, MolViewSpec, SeqViewSpec, scripts, data). */
  'data.load-files': Cmd<LoadFilesArgs & Copy, LoadFilesResult>;
  'data.load-trajectory': Cmd<LoadTrajectoryArgs & Copy, LoadResult>;
  'data.load-volume': Cmd<LoadVolumeArgs & Copy, LoadResult>;
  'data.load-mvs': Cmd<LoadMvsArgs & Copy, LoadResult>;
  'data.load-svs': Cmd<LoadSvsArgs & Copy, LoadResult>;
  'data.run-action': Cmd<{ action: string; params?: object } & Copy, LoadResult>;

  // session
  'session.open': Cmd<SessionOpenArgs, SessionOpenReport>;
  'session.save': Cmd<SessionSaveArgs, SavedFile>;
  /** Deferred (F-SESS-11): lossy, what it cannot say listed in the report. */
  'session.export-mvs': Cmd<NoArgs, SavedFile>;
  'session.clear': Cmd<{ confirm?: boolean }>;
  'session.restore-light': Cmd<NoArgs, SessionOpenReport>;
  /** The light restore's slot only (safe, view; debounced by the store): what `core.behavior.keep-light` runs. */
  'session.keep-light': Cmd<NoArgs>;
  'session.share-link': Cmd<{ entry?: string; view?: boolean }, { url: string }>;
  'session.open-remote': Cmd<{ server?: string; id: string }, SessionOpenReport>;
  'session.save-remote': Cmd<{ server?: string; title?: string }, { id: string }>;
  'session.list-remote': Cmd<{ server?: string }, readonly { id: string; title: string; time: number }[]>;
  'session.remove-remote': Cmd<{ server?: string; id: string }>;

  // snapshot: list edits are saved, not undone; apply, play, seek are viewing.
  'snapshot.add': Cmd<{ title?: string; description?: string; include?: readonly SessionLevel[] }, { key: string }>;
  'snapshot.retake': Cmd<{ key: string }>;
  'snapshot.remove': Cmd<{ key: string }>;
  'snapshot.restore-removed': Cmd<NoArgs>;
  'snapshot.move': Cmd<{ key: string; to: number }>;
  'snapshot.rename': Cmd<{ key: string; title: string }>;
  /** The `#key` links in other descriptions renamed with it. */
  'snapshot.set-key': Cmd<{ key: string; to: string }>;
  'snapshot.set-description': Cmd<{ key: string; description: string }>;
  /** No `key`: the list's delay; `ms: null` returns a step to it. */
  'snapshot.set-duration': Cmd<{ key?: string; ms: number | null }>;
  'snapshot.clear': Cmd<{ confirm?: boolean }>;
  /** Its on-load commands, read through the link table, come back for the host to run as `link`; `replacesData`. */
  'snapshot.apply': Cmd<{ key: string }, { onLoad: readonly LinkCommand[] }>;
  'snapshot.next': Cmd<NoArgs, { onLoad: readonly LinkCommand[] }>;
  'snapshot.previous': Cmd<NoArgs, { onLoad: readonly LinkCommand[] }>;
  'snapshot.play': Cmd<{ restart?: boolean; delayMs?: number }>;
  'snapshot.stop': Cmd<NoArgs>;
  'snapshot.seek': Cmd<{ key?: string; time?: number }>;
  'snapshot.set-transition': Cmd<{ key: string; transition: object | null }>;
  'snapshot.play-transition': Cmd<{ key?: string }>;

  // scene
  /** Any scene node by ref: the rows' eye. */
  'scene.set-visibility': Cmd<{ node: Ref; visible: boolean }>;
  'scene.describe': Cmd<{ hidden?: boolean }, string>;

  // structure
  'structure.apply-preset': Cmd<
    { target?: TargetInput; preset: string; params?: object; mode?: PresetApplyMode },
    { nodes: readonly Ref[] }
  >;
  'structure.apply-style': Cmd<{ target?: TargetInput; style: string }>;
  'structure.set-assembly': Cmd<{ structure: Ref; assembly: string }>;
  'structure.set-model': Cmd<{ structure: Ref; model: number }>;
  'structure.set-symmetry': Cmd<{ structure: Ref; symmetry: string; params?: object }>;
  'structure.set-bonds': Cmd<{ structure: Ref; provider: string; params?: object }>;
  'structure.show-unit-cell': Cmd<{ structure: Ref; visible: boolean }>;
  'structure.transform': Cmd<{ structure: Ref; matrix: Mat4 }>;
  'structure.reset-transform': Cmd<{ structure: Ref }>;
  'structure.remove': Cmd<{ structure: Ref }>;
  'structure.compute-properties': Cmd<{ structure: Ref; properties: readonly string[] }>;

  // preset (saved presets: storage)
  'preset.save-current': Cmd<{ target: TargetInput; title: string }, { id: string }>;
  'preset.remove-saved': Cmd<{ id: string }>;
  'preset.export': Cmd<{ id: string }, SavedFile>;

  // component
  /** A duplicate (the same structure and normalized target) returns the existing one, `changed: false`. */
  'component.add': Cmd<{ target: TargetInput; label?: string; structures?: readonly Ref[] }, { ref: Ref }>;
  'component.modify': Cmd<{ ref: Ref; by: 'union' | 'subtract' | 'intersect'; target?: TargetInput }>;
  'component.rename': Cmd<{ ref: Ref; label: string }>;
  'component.set-visibility': Cmd<{ ref: Ref; visible: boolean }>;
  'component.remove': Cmd<{ ref: Ref }>;
  'component.list': Cmd<{ structure?: Ref }, readonly { ref: Ref; label: string; target: Target }[]>;

  // contents
  'contents.get': Cmd<{ structure: Ref }, StructureContents>;
  'contents.set-visibility': Cmd<{ structure: Ref; target: TargetInput; visible: boolean }>;

  // representation; a layer of the same place and kind is replaced, other kinds stack.
  'representation.set': Cmd<{ target: TargetInput; type: string; params?: object }>;
  /** The changed path; a slider coalesces to one step by `ref` + `path`. */
  'representation.update': Cmd<{ ref: Ref; path: string; value: unknown }>;
  'representation.remove': Cmd<{ ref: Ref }>;
  'representation.set-visibility': Cmd<{ ref: Ref; visible: boolean }>;
  /** "Color [target] [color]": compiled into a color layer. */
  'representation.color': Cmd<{ target: TargetInput; color: ColorInput }>;
  'representation.color-by': Cmd<{ target: TargetInput; theme: string; params?: object }>;
  'representation.set-palette': Cmd<{ palette: string | readonly ColorInput[] }>;
  'representation.add-layer': Cmd<
    { target: TargetInput; kind: StyleLayerKind; value: unknown; scope?: Ref },
    { ref: Ref }
  >;
  'representation.update-layer': Cmd<{ ref: Ref; value?: unknown; target?: TargetInput }>;
  'representation.move-layer': Cmd<{ ref: Ref; to: number }>;
  'representation.remove-layer': Cmd<{ ref: Ref }>;
  'representation.clear-layers': Cmd<{ target?: TargetInput; structure?: Ref }>;
  'representation.wiggle': Cmd<{ ref: Ref; on: boolean; params?: object }>;
  /** The selection bar's Hide: a transparency layer. */
  'representation.hide': Cmd<{ target: TargetInput }>;

  // look (the scene's look defaults)
  'look.set': Cmd<{ values: object }>;
  'look.reset': Cmd<NoArgs>;
  'look.get': Cmd<NoArgs, object>;

  // annotation
  'annotation.list': Cmd<{ structure: Ref }, readonly { id: string; title: string }[]>;
  'annotation.apply': Cmd<{ structure: Ref; id: string }>;
  /** The offer once per structure in the run (`annotation.behavior.offer-on-load` runs it); view. */
  'annotation.offer': Cmd<{ structure: Ref }>;

  // selection: the live selection is view; named selections commit.
  /** The group argument: set, add, remove, intersect. */
  'selection.set': Cmd<
    { target: TargetInput; op?: 'set' | 'add' | 'remove' | 'intersect'; granularity?: Granularity },
    { count: number; target: Target }
  >;
  'selection.add': Cmd<{ target: TargetInput; granularity?: Granularity }, { count: number; target: Target }>;
  'selection.remove': Cmd<{ target: TargetInput; granularity?: Granularity }, { count: number; target: Target }>;
  /** A gesture's Cmd/Ctrl+click: removed when all selected, else added. */
  'selection.toggle': Cmd<{ target: TargetInput; granularity?: Granularity }, { count: number; target: Target }>;
  /** Shift+click: from the last picked; a plain add with none. */
  'selection.extend': Cmd<{ target: TargetInput; granularity?: Granularity }, { count: number; target: Target }>;
  'selection.all': Cmd<NoArgs, { count: number }>;
  /** Offers Restore. */
  'selection.clear': Cmd<NoArgs>;
  'selection.previous': Cmd<NoArgs, { count: number }>;
  /** An entry of the selection history; Restore is `0`. */
  'selection.restore': Cmd<{ index: number }, { count: number }>;
  'selection.invert': Cmd<NoArgs, { count: number }>;
  'selection.around': Cmd<{ radius?: number; wholeResidues?: boolean }, { count: number }>;
  'selection.expand': Cmd<{ by?: Granularity }, { count: number }>;
  'selection.set-mode': Cmd<{ mode: 'interact' | 'select' }>;
  /** `select` first; another gesture joins when its pick reads a level at run time (its level config until then). */
  'selection.set-granularity': Cmd<{
    gesture?: 'hover' | 'select' | 'measure' | 'focus' | 'lasso';
    level: Granularity;
  }>;
  /** An existing name is replaced (undoable). */
  'selection.save-named': Cmd<{ name: string; target?: TargetInput }, { name: string }>;
  'selection.apply-named': Cmd<{ name: string }, { count: number }>;
  'selection.remove-named': Cmd<{ name: string }>;

  // focus
  'focus.set': Cmd<{ target: TargetInput } & Partial<FocusOptions> & { radius?: number }>;
  'focus.clear': Cmd<NoArgs>;
  'focus.again': Cmd<{ index?: number }>;
  'focus.history': Cmd<NoArgs, readonly Target[]>;
  /** "Keep this view": the focus made a component with its look. */
  'focus.keep': Cmd<{ label?: string }, { ref: Ref }>;

  // highlight (transient)
  'highlight.set': Cmd<{ channel: string; target: TargetInput }>;
  'highlight.clear': Cmd<{ channel?: string }>;
  /** A plot's box: one owner, two tones. */
  'highlight.mark': Cmd<{ owner: string; target: TargetInput; tone?: 'primary' | 'secondary'; dim?: boolean }>;
  /** Closing a pane clears its owner's marks. */
  'highlight.unmark': Cmd<{ owner: string; target?: TargetInput }>;

  // hover (transient): a surface without a canvas pointer sets the hover.
  'hover.set': Cmd<{ target: TargetInput | null; surface?: string }>;
  'hover.clear': Cmd<{ surface?: string }>;

  // audio (the markdown design): one player per plugin.
  'audio.play': Cmd<{ src: string }>;
  'audio.toggle': Cmd<{ src?: string }>;
  'audio.pause': Cmd<NoArgs>;
  'audio.stop': Cmd<NoArgs>;
  'audio.close': Cmd<NoArgs>;

  // camera: each takes an optional `view` (default the focused view, the only one in v6).
  'camera.frame': Cmd<{ view?: string; target?: TargetInput; durationMs?: number }>;
  'camera.reset': Cmd<{ view?: string; target?: TargetInput; durationMs?: number }>;
  'camera.back': Cmd<{ view?: string }>;
  'camera.orient': Cmd<{ view?: string; target?: TargetInput; durationMs?: number }>;
  /** `fov` in degrees. */
  'camera.set-projection': Cmd<{ view?: string; projection: 'perspective' | 'orthographic'; fov?: number }>;
  'camera.snapshot': Cmd<{ view?: string }, CameraState>;
  'camera.set': Cmd<{ view?: string; camera: Partial<CameraState>; durationMs?: number }>;

  // measurement: a point that is not a single atom is `struct.measurement.needs-atoms`; the engine's update failing
  // (a label with no font in Node) is `struct.measurement.failed`.
  'measurement.add-distance': Cmd<{ a?: TargetInput; b?: TargetInput }, { ref: Ref }>;
  'measurement.add-angle': Cmd<{ a?: TargetInput; b?: TargetInput; c?: TargetInput }, { ref: Ref }>;
  'measurement.add-dihedral': Cmd<{ a?: TargetInput; b?: TargetInput; c?: TargetInput; d?: TargetInput }, { ref: Ref }>;
  'measurement.add-label': Cmd<{ target?: TargetInput }, { ref: Ref }>;
  'measurement.add-orientation': Cmd<{ target?: TargetInput }, { ref: Ref }>;
  'measurement.add-plane': Cmd<{ target?: TargetInput }, { ref: Ref }>;
  'measurement.set-visibility': Cmd<{ ref: Ref; visible: boolean }>;
  'measurement.remove': Cmd<{ ref: Ref }>;
  'measurement.list': Cmd<NoArgs, readonly { ref: Ref; label: string }[]>;
  'measurement.set-options': Cmd<{ values: object }>;

  // tool (a mode that claims canvas clicks)
  'tool.set': Cmd<{ tool: 'measure' | 'clip' | 'move' | (string & {}) }>;
  'tool.clear': Cmd<NoArgs>;

  // superposition
  'superposition.by-chains': Cmd<{ reference?: Ref; structures?: readonly Ref[] }>;
  'superposition.by-tm-align': Cmd<{ reference?: Ref; structures?: readonly Ref[] }>;
  'superposition.by-database': Cmd<{ reference?: Ref; structures?: readonly Ref[] }>;
  'superposition.by-ligands': Cmd<{ reference?: Ref; structures?: readonly Ref[] }>;
  'superposition.by-atoms': Cmd<{ reference?: Ref; target?: TargetInput }>;
  'superposition.remove': Cmd<{ structure?: Ref }>;
  'superposition.list': Cmd<NoArgs, readonly { structure: Ref; rmsd: number }[]>;

  // trajectory: frame, playback, options are view; periodic boxes commit.
  'trajectory.set-frame': Cmd<{ structure?: Ref; frame: number }>;
  'trajectory.play': Cmd<{ structure?: Ref }>;
  'trajectory.stop': Cmd<{ structure?: Ref }>;
  'trajectory.set-options': Cmd<{ mode?: 'loop' | 'palindrome' | 'once'; secondsPerPass?: number }>;
  'trajectory.get': Cmd<{ structure?: Ref }, { frame: number; frames: number; playing: boolean }>;
  'trajectory.set-periodic': Cmd<{ structure: Ref; on: boolean; params?: object }>;

  // volume: a volume and each of its representations are scene nodes, by ref.
  'volume.add-representation': Cmd<{ volume: Ref; type: VolumeReprType; params?: object }, { ref: Ref }>;
  /** A type change keeps what carries over. */
  'volume.set-representation': Cmd<{ ref: Ref; type?: VolumeReprType; params?: object }>;
  /** A volume or one representation. */
  'volume.set-isovalue': Cmd<{ ref: Ref; value: number; unit: 'sigma' | 'absolute' }>;
  'volume.set-visibility': Cmd<{ ref: Ref; visible: boolean }>;
  'volume.remove': Cmd<{ ref: Ref }>;
  /** The Density row's eye is `{ on }`; `retry` fetches again after a failure. */
  'volume.set-streaming': Cmd<{
    structure: Ref;
    on?: boolean;
    view?: 'auto' | 'selection' | 'camera-target' | 'cell';
    radius?: number;
    detail?: number;
    channels?: StreamChannels;
    retry?: boolean;
  }>;
  'volume.color-from': Cmd<{ ref: Ref; source: Ref | null }>;
  'volume.transform': Cmd<{ ref: Ref; matrix: Mat4 }>;
  'volume.list': Cmd<NoArgs, readonly { ref: Ref; label: string }[]>;

  // particles: a list (`particles`) and each of its representations are scene nodes, by ref; a list loads by `data.load-*`.
  'particles.add-representation': Cmd<{ list: Ref; type: ParticleReprType; params?: object }, { ref: Ref }>;
  /** A type change keeps what carries over; `params` holds `colorTheme` and `sizeTheme` too. */
  'particles.set-representation': Cmd<{ ref: Ref; type?: ParticleReprType; params?: object }>;
  /** Each target by id or name; `source: null` returns it to the format's own. Refused (`blocked`) for a list read by tiles. */
  'particles.set-targets': Cmd<{
    ref: Ref;
    targets: readonly { target: number | string; source: ParticleTargetSource | null }[];
  }>;
  /** The format's read params (the source form); the list is read again, its node and representations kept. */
  'particles.set-source': Cmd<{ ref: Ref; params: object }>;
  /** 0-based; one request in flight, the latest wins. */
  'particles.set-frame': Cmd<{ ref: Ref; frame: number }>;
  'particles.play': Cmd<{ ref: Ref }>;
  'particles.stop': Cmd<{ ref: Ref }>;
  'particles.set-options': Cmd<{ ref: Ref; mode?: 'loop' | 'palindrome' | 'once'; secondsPerPass?: number }>;
  'particles.set-unit-cell': Cmd<{ ref: Ref; visible?: boolean; color?: ColorInput; opacity?: number }>;
  /** A list read by tiles: follow the camera, particles per step, the cap drawn (0: none), occlusion culling. */
  /** Each following list's tiles in the view's camera, within the budget; transient, unrecorded. */
  'particles.stream-tiles': Cmd<{ view?: string }>;
  'particles.set-tiles': Cmd<{
    ref: Ref;
    follow?: boolean;
    budget?: number;
    maxParticles?: number;
    occlusion?: boolean;
  }>;
  /** The camera on the list, or on one particle (its index; a nested one by its path). */
  'particles.focus': Cmd<{ ref: Ref; particle?: number }>;
  'particles.transform': Cmd<{ ref: Ref; matrix: Mat4 }>;
  'particles.reset-transform': Cmd<{ ref: Ref }>;
  'particles.set-visibility': Cmd<{ ref: Ref; visible: boolean }>;
  'particles.remove': Cmd<{ ref: Ref }>;
  'particles.list': Cmd<NoArgs, readonly { ref: Ref; label: string; count: number; frames: number }[]>;

  // shape
  'shape.set-visibility': Cmd<{ ref: Ref; visible: boolean }>;
  'shape.update': Cmd<{ ref: Ref; params: object }>;
  'shape.remove': Cmd<{ ref: Ref }>;

  // state (the raw state tree)
  'state.get': Cmd<{ ref?: Ref }, object>;
  /** One step; `force` retries a failed cell (not a step); an Update of a failed cell is refused. */
  'state.update': Cmd<{ ref: Ref; path?: string; params: object; force?: boolean }>;
  'state.apply': Cmd<{ parent: Ref; transformer: string; params?: object }, { ref: Ref }>;
  'state.run-action': Cmd<{ ref: Ref; action: string; params?: object }>;
  'state.remove': Cmd<{ ref: Ref }>;
  'state.set-visibility': Cmd<{ selector: string; visible: boolean }>;

  // clipping
  'clipping.add': Cmd<{ target?: TargetInput; params?: object }, { ref: Ref }>;
  'clipping.update': Cmd<{ ref: Ref; params: object }>;
  'clipping.remove': Cmd<{ ref: Ref }>;
  'clipping.clear': Cmd<NoArgs>;
  'clipping.list': Cmd<NoArgs, readonly { ref: Ref; label: string }[]>;
  'clipping.keep-whole': Cmd<{ ref: Ref; on: boolean }>;
  'clipping.release': Cmd<{ ref: Ref }>;
  'clipping.show-cut': Cmd<{ ref: Ref; on: boolean }>;

  // move (the handles; the transform is `structure.transform`, `volume.transform`)
  'move.start': Cmd<{ ref: Ref }>;
  'move.end': Cmd<NoArgs>;

  // animation
  'animation.play': Cmd<{ name?: string; params?: object }>;
  'animation.stop': Cmd<NoArgs>;
  'animation.set': Cmd<{ name: string; params?: object }>;

  // sequence: chains, tracks, colors commit; follow, legend, style are view.
  'sequence.set-chains': Cmd<SequenceChains>;
  'sequence.follow': Cmd<{ on: boolean }>;
  'sequence.set-legend': Cmd<{ visible: boolean }>;
  'sequence.set-style': Cmd<{ style: 'none' | 'text' | 'tracks' }>;
  'sequence.add-track': Cmd<{ structure?: Ref; track: string; params?: object }>;
  'sequence.remove-track': Cmd<{ structure?: Ref; track: string }>;
  'sequence.set-colors': Cmd<{ structure?: Ref; theme: string; params?: object }>;

  // canvas: `set` is the look (commit); backend and XR are the device's.
  'canvas.set': Cmd<{ view?: string; look: CanvasLookPatch }>;
  /** Drawn over the look's background, never saved, no undo step; `null` draws the look's own. */
  'canvas.set-shown-background': Cmd<{ view?: string; color: ColorInput | null }>;
  'canvas.set-backend': Cmd<{ backend: 'auto' | 'webgpu' | 'webgl2' | 'webgl1' }>;
  'canvas.toggle-xr': Cmd<{ on: boolean }>;

  // view: the shell's navigation (`needs: ['page']`); never a step.
  'view.open': Cmd<{ view: string; section?: string; context?: object }>;
  'view.show-section': Cmd<{ view: string; section: string }>;
  'view.back': Cmd<NoArgs>;
  'view.close': Cmd<{ pane: string }>;
  'view.pop-out': Cmd<{ pane: string }>;
  'view.dock': Cmd<{ pane: string }>;
  'view.expand': Cmd<{ on?: boolean }>;
  'view.fullscreen': Cmd<{ on?: boolean }>;
  'view.reset-layout': Cmd<NoArgs>;
  'view.show-tabs': Cmd<{ on?: boolean }>;
  'view.next-theme': Cmd<NoArgs>;

  // export (output)
  'export.image': Cmd<ImageRequest, ImageResult>;
  'export.copy-image': Cmd<ImageRequest>;
  'export.viewport': Cmd<{ view?: string }, SavedFile>;
  /** A view effect. */
  'export.load-viewport': Cmd<{ file: File | Uint8Array }>;

  // history
  'history.undo': Cmd<NoArgs>;
  'history.redo': Cmd<NoArgs>;
  /** History's Undo to and Redo to. */
  'history.go': Cmd<{ step: number }>;

  // settings (preferences; no undo step)
  'settings.get': Cmd<{ area?: string }, object>;
  /** An area per group of the Settings page: `device`, `layout`, a feature's group (keys: `behavior.update`). */
  'settings.set': Cmd<{ area: 'device' | 'layout' | (string & {}); values: object }>;

  // storage
  'storage.list': Cmd<NoArgs, readonly { store: string; id?: string; bytes: number; time: number }[]>;
  /** Forgetting `settings` resets the running values. */
  'storage.forget': Cmd<{ store: string; id?: string }>;
  /** Forget everything: the only one that asks. */
  'storage.clear': Cmd<{ confirm?: boolean }>;

  // behavior (preferences; no undo step): the composition design, Behaviors
  'behavior.list': Cmd<NoArgs, readonly BehaviorInfo[]>;
  /** A host's behavior (code): never from a link or a session; its log line names the id. */
  'behavior.register': Cmd<{ behavior: StructBehavior; params?: object }>;
  'behavior.update': Cmd<{ id: string; params: object }>;
  'behavior.set-enabled': Cmd<{ id: string; on: boolean }>;
  'behavior.unregister': Cmd<{ id: string }>;
  /** Back to the composition's on/off and params; no `id`: every behavior. */
  'behavior.reset': Cmd<{ id?: string }>;

  // help
  'help.show': Cmd<{ topic?: string }>;
}

/** The style layer kinds (the themes design): no size layers in v6. */
export type StyleLayerKind = 'color' | 'transparency' | 'emissive' | 'substance' | 'clipping';

export interface CameraState {
  position: readonly [number, number, number];
  target: readonly [number, number, number];
  up: readonly [number, number, number];
  /** The field of view, in degrees. */
  fov: number;
  projection: 'perspective' | 'orthographic';
  near: number;
  far: number;
  radius: number;
}

/** A patch of the look, by section. */
export type CanvasLookPatch = { [S in keyof CanvasLook]?: Partial<CanvasLook[S]> };

export type StructCommandId = keyof StructCommandTable;
export type ArgsOf<K extends StructCommandId> = StructCommandTable[K]['args'];
export type ResultOf<K extends StructCommandId> = StructCommandTable[K]['result'];
/** A dry run's value: the export's plan, else what the scene would gain, lose and change. */
export type DryRunOf<K extends StructCommandId> = K extends 'export.image' ? ExportPlan : SceneDiff;

/** `run`'s args and options: required args when a command has a required field; untyped for extensions' ids. */
export type RunRest<K extends string, O extends StructRunOptions> = K extends StructCommandId
  ? NoArgs extends ArgsOf<K>
    ? [args?: ArgsOf<K>, options?: O]
    : [args: ArgsOf<K>, options?: O]
  : [args?: object, options?: O];

export type RunResult<K extends string, O extends StructRunOptions> = K extends StructCommandId
  ? O extends { dryRun: true }
    ? DryRunOf<K>
    : ResultOf<K>
  : unknown;

/**
 * `plugin.commands`: `@molstar/ui`'s `CommandManager` itself (its `describe` as it is), its `run` and `group` typed by
 * the command table.
 */
export type StructCommandManager = Omit<CommandManager<StructCommandContext>, 'run' | 'group'> & {
  /** Run with given args, no invocation: the menu's checks (params, `when`, `needs`, formats, `check`), then the run. */
  run<K extends string, O extends StructRunOptions = StructRunOptions>(
    id: K,
    ...rest: RunRest<K, O>
  ): Promise<StructResult<RunResult<K, O>>>;
  /**
   * Several runs as one history step, all or nothing, one outcome: the group takes the lane; runs through its bound
   * `run` pass it inline; given a running lane run's signal (`options.signal`) it joins that run instead (a preset
   * composing others). Any other lane run from inside a lane run is `blocked`. `hooks` default to the plugin's
   * checkpoint, installed when it makes its manager.
   */
  group<R>(
    label: string,
    fn: (scope: StructGroupScope) => Promise<R>,
    hooks?: CommandGroupHooks,
    options?: { signal?: AbortSignal; origin?: StructOrigin },
  ): Promise<StructResult<R>>;
};

// --- plugin.api: generated from the table ---------------------------------------------------------------------------

type Camel<S extends string> = S extends `${infer H}-${infer T}` ? `${H}${Capitalize<Camel<T>>}` : S;
type AreaOf<K> = K extends `${infer A}.${string}` ? A : never;

export type ApiFn<K extends StructCommandId> =
  NoArgs extends ArgsOf<K>
    ? (args?: ArgsOf<K>, options?: StructRunOptions) => Promise<StructResult<ResultOf<K>>>
    : (args: ArgsOf<K>, options?: StructRunOptions) => Promise<StructResult<ResultOf<K>>>;

/** `plugin.api.<area>.<fn>`: `plugin.api.data.loadEntry(args)` is `run('data.load-entry', args)`. */
export type StructApi = {
  readonly [A in AreaOf<StructCommandId>]: {
    readonly [K in StructCommandId as K extends `${A}.${infer V}` ? Camel<V> : never]: ApiFn<K>;
  };
};
