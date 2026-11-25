/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `plugin.models`: one set of reactive models, read-only from outside, each owned by one draft. Follows the draft
// the plugin-context design (The models), with each row's owner: the scene-model design, the selection design, the interaction design, the events design,
// the canvas design, the themes design, the presets design, the formats design, the session design, the markdown design, the reporting design.

import type { ReadonlyState } from '@molstar/core/reactive';
import type { HistoryModel } from '@molstar/ui/history/history-model';
import type { LogModel } from '@molstar/ui/log/log-model';
import type { BehaviorsModel } from './behaviors.js';
import type { AnimationModel, CameraModel, DeviceSettings, ExportModel } from './canvas.js';
import type { DragEvent, InputState } from './events.js';
import type { AnnotationsModel, FormatsModel, LoadActionsModel, SessionSummaryModel } from './formats.js';
import type { HighlightModel, HoverModel } from './interaction.js';
import type { AudioModel } from './markdown.js';
import type { PresetsModel } from './presets.js';
import type { TasksModel } from './reporting.js';
import type { CellsModel, ParticlesModel, PropertiesModel, SceneModel, VolumesModel } from './scene.js';
import type { SnapshotsModel } from './session.js';
import type { FocusModel, Ref, SelectionModel } from './target.js';
import type { LooksModel, RegistriesModel, ThemesModel } from './themes.js';

/** `plugin.models.settings`: the composition's settings (by group) and the device preferences. */
export interface SettingsModel {
  readonly device: ReadonlyState<DeviceSettings>;
  group(area: string): ReadonlyState<Readonly<Record<string, unknown>>>;
  /** The UI theme shown now: the viewer's preference, resolved by it; `light` headless. */
  readonly uiTheme: ReadonlyState<'light' | 'dark'>;
}

/** Rows and players over engine cells. */
export type MeasurementsModel = ReadonlyState<
  readonly {
    ref: Ref;
    kind: 'distance' | 'angle' | 'dihedral' | 'label' | 'orientation' | 'plane';
    label: string;
    visible: boolean;
  }[]
>;

export interface TrajectoryModel {
  frame(structure: Ref): ReadonlyState<{ frame: number; frames: number; playing: boolean } | undefined>;
  readonly options: ReadonlyState<{ mode: 'loop' | 'palindrome' | 'once'; secondsPerPass: number }>;
}

/**
 * `plugin.models`. Extended per area: each area adds its models with `declare module` on this interface
 * (`examples/composition.ts`), shown here as one interface; its feature's `models` gives them.
 */
export interface StructModels {
  readonly scene: SceneModel;
  readonly cells: CellsModel;
  readonly properties: PropertiesModel;
  readonly selection: SelectionModel;
  readonly focus: FocusModel;
  readonly hover: HoverModel;
  /** The drag in progress or none. */
  readonly drag: ReadonlyState<DragEvent | undefined>;
  /** The modifiers and buttons held now. */
  readonly input: ReadonlyState<InputState>;
  readonly highlight: HighlightModel;
  readonly camera: CameraModel;
  readonly looks: LooksModel;
  readonly themes: ThemesModel;
  readonly registries: RegistriesModel;
  readonly export: ExportModel;
  readonly presets: PresetsModel;
  readonly formats: FormatsModel;
  readonly loadActions: LoadActionsModel;
  readonly annotations: AnnotationsModel;
  readonly snapshots: SnapshotsModel;
  readonly audio: AudioModel;
  readonly session: SessionSummaryModel;
  /** Undo and redo: `@molstar/ui`'s `HistoryModel`. */
  readonly history: HistoryModel;
  readonly tasks: TasksModel;
  /** `@molstar/ui`'s `LogModel`, bounded by `config.reporting.log.max`. */
  readonly log: LogModel;
  readonly settings: SettingsModel;
  /** The registered behaviors, in order. */
  readonly behaviors: BehaviorsModel;
  readonly measurements: MeasurementsModel;
  readonly trajectory: TrajectoryModel;
  readonly animation: AnimationModel;
  readonly volumes: VolumesModel;
  /** With the particles feature: its lists. */
  readonly particles?: ParticlesModel;
  /** Any commit or task in flight. */
  readonly busy: ReadonlyState<boolean>;
  /** Extensions' models, under their id. */
  readonly ext: Readonly<Record<string, Readonly<Record<string, unknown>>>>;
}
