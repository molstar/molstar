/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Export view's other models (viewer › Export), DOM-free: the camera's facts, the session, the state, the upload,
// the geometry and the models as their commands (split from `export-model.ts`, the Image section's).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { fovNormalizedCameraPosition } from '@molstar/core/util/camera';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { SessionLevel, StructFile, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import type { ExportPorts } from './export-model.js';

/** A PNG as a `data:` URL. */
export function pngDataUrl(png: Uint8Array): string {
  let bin = '';
  for (let i = 0; i < png.length; i += 0x8000) bin += String.fromCharCode(...png.subarray(i, i + 0x8000));
  return `data:image/png;base64,${btoa(bin)}`;
}

/** The camera's facts (viewer › Export › Camera), v5's rows: read-only, live. */
export interface CameraFacts {
  readonly rows: readonly (readonly [string, string])[];
  /** MolViewSpec's camera: the position normalized by the field of view (v5's "Copy MVS JSON"). */
  readonly mvs: string;
}

type Cam = {
  position: readonly number[];
  target: readonly number[];
  up: readonly number[];
  fov: number;
  projection: 'perspective' | 'orthographic';
  radius: number;
};

const r2 = (v: number) => Math.round(v * 100) / 100;
const list = (v: ArrayLike<number>) => Array.from(v, r2).join(', ');

export function cameraFacts(c: Cam): CameraFacts {
  const target = Vec3.ofArray(c.target as number[]);
  const position = Vec3.ofArray(c.position as number[]);
  const fovNorm = fovNormalizedCameraPosition(target, position, c.projection, (c.fov * Math.PI) / 180);
  const direction = Vec3.normalize(Vec3(), Vec3.sub(Vec3(), target, position));
  const json = (v: ArrayLike<number>) => `[${list(v)}]`;
  return {
    rows: [
      ['Position', list(position)],
      ['FoV norm. position', list(fovNorm)],
      ['Target', list(target)],
      ['Direction', list(direction)],
      ['Up', list(c.up)],
      ['Distance', `${r2(Vec3.distance(position, target))} Å`],
      ['Radius', `${r2(c.radius)} Å`],
      ['Field of view', `${r2(c.fov)}° (${c.projection})`],
    ],
    mvs: `{\n  "position": ${json(fovNorm)},\n  "target": ${json(target)},\n  "up": ${json(c.up)}\n}`,
  };
}

/**
 * What a saved session holds (v5's Save options, `session.save`'s `include` and its root): the levels, all by default
 * (v5's canvas3d and interactivity are the scene's, its camera the camera's); v5's image (a thumbnail of the view). Its
 * name is the form's first field, labelled as the rest. No duration: a step's display time is a snapshot's (Snapshots),
 * and a session saved here carries the default one (viewer › Export › Session & state).
 */
export const SessionParams = {
  name: PD.Text('', {
    label: 'Name',
    description: 'The file’s and the session’s name',
    placeholder: 'From the loaded entries',
  }),
  include: PD.MultiSelect<SessionLevel>(
    ['data', 'scene', 'behaviors', 'sequences', 'selections', 'camera'],
    [
      ['data', 'Data'],
      ['scene', 'Scene (look, interactivity)'],
      ['behaviors', 'Behaviors'],
      ['sequences', 'Sequences'],
      ['selections', 'Selections'],
      ['camera', 'Camera'],
    ],
    { label: 'Include', description: 'What of the scene goes into the file' },
  ),
  thumbnail: PD.Boolean(true, { label: 'Thumbnail', description: 'A picture of the view in the file (v5’s image)' }),
};

/** The Models section's options (Prism's): the format, and the selection only or every structure. */
export const ModelsParams = {
  format: PD.Select<'mmcif' | 'bcif'>(
    'mmcif',
    [
      ['mmcif', 'mmCIF'],
      ['bcif', 'BinaryCIF'],
    ],
    { label: 'Format' },
  ),
  selection: PD.Boolean(false, { label: 'Selection', description: 'Only what is selected; off: every structure' }),
};

/** Geometry's format (the geo-export extension's `export.geometry`): a format picked once, a select (ui styles §5). */
export const GeometryParams = {
  format: PD.Select<'glb' | 'stl' | 'obj' | 'usdz'>(
    'glb',
    [
      ['glb', 'glTF'],
      ['stl', 'STL'],
      ['obj', 'OBJ'],
      ['usdz', 'USDZ'],
    ],
    { label: 'Format' },
  ),
};

export class ExportFilesModel {
  readonly session = new ParamsFormModel(SessionParams, PD.getDefaultValues(SessionParams));
  readonly uploadName = new State('');
  readonly uploadDescription = new State('');
  readonly modelFormat = new State<'mmcif' | 'bcif'>('mmcif');
  readonly modelSelection = new State(false);
  /** Models' options as one form (a labelled Format select, a Selection switch): its edits write the two above. */
  readonly models = new ParamsFormModel(ModelsParams, PD.getDefaultValues(ModelsParams), {
    onChange: (v) => {
      this.modelFormat.set(v.format);
      this.modelSelection.set(v.selection);
    },
  });
  /** Geometry's format (the geo-export extension's `export.geometry`, where composed). */
  readonly geometryFormat = new State<'glb' | 'stl' | 'obj' | 'usdz'>('glb');
  /** Geometry's options as a form (a labelled Format select): its edits write the format above. */
  readonly geometry = new ParamsFormModel(GeometryParams, PD.getDefaultValues(GeometryParams), {
    onChange: (v) => this.geometryFormat.set(v.format),
  });

  constructor(
    private readonly plugin: StructPlugin,
    private readonly ports: ExportPorts,
  ) {}

  /** Why a command cannot run now (its `when`, the manager's `describe`), or none. */
  reason(id: string): string | undefined {
    const d = this.plugin.commands.describe(id);
    if (!d) return 'Not in this viewer';
    return d.available ? undefined : d.reason;
  }

  /**
   * `reason`, live: asked again with each change of what the commands' `when`s read: the commands' context, the scene's
   * roots (a load, a clear), the views (one attached), the runs (the lane busy). The footer greys by it.
   */
  reasonOf(id: string): ReadonlyState<string | undefined> {
    const { commands, models, views } = this.plugin;
    return derive([commands.context, models.scene.roots, views, commands.runs] as const, () => this.reason(id));
  }

  async #save(r: StructResult<StructFile>): Promise<string> {
    if (!r.ok) return r.message;
    const file = r.value!;
    await this.ports.save(file);
    return `Saved ${file.name}`;
  }

  /**
   * The session (an archive: the scene with its data) or the state (a tree: how to build it again), with v5's Save
   * options: the thumbnail (the view through `export.image`, 256 px on its long side; none without a view).
   */
  async saveSession(form: 'archive' | 'tree') {
    const v = this.session.values.value;
    const title = v.name.trim();
    const thumbnail = v.thumbnail ? await this.#thumbnail() : undefined;
    return this.#save(
      await this.plugin.commands.run(
        'session.save',
        {
          form,
          include: v.include,
          ...(title ? { title } : {}),
          ...(thumbnail ? { thumbnail } : {}),
        },
        { origin: 'person' },
      ),
    );
  }

  /** The view as a small PNG data URL (v5's image), through the one image path; none without a view. */
  async #thumbnail(): Promise<string | undefined> {
    const view = this.plugin.views.value[0];
    if (!view || !this.plugin.commands.get('export.image')) return undefined;
    const [w, h] = view.size.value;
    const k = 256 / Math.max(w, h, 1);
    const r = await this.plugin.commands.run(
      'export.image',
      {
        size: { width: Math.max(32, Math.round(w * k)), height: Math.max(32, Math.round(h * k)) },
        format: 'png',
      },
      { quiet: true },
    );
    if (!r.ok || !(r.value instanceof Uint8Array)) return undefined;
    return pngDataUrl(r.value);
  }

  async upload(): Promise<string> {
    const r = await this.plugin.commands.run(
      'session.upload',
      { name: this.uploadName.value, description: this.uploadDescription.value },
      { origin: 'person' },
    );
    return r.ok ? `Uploaded the state: ${(r.value as { url: string }).url}` : r.message;
  }

  /** What the canvas shows as a 3D file (`export.geometry`: GLB, STL, OBJ, USDZ). */
  async exportGeometry() {
    // an extension's command: not in the plugin's typed table (the viewer does not depend on the extension)
    const commands = this.plugin.commands as unknown as {
      run(id: string, args: object, options: object): Promise<StructResult<StructFile>>;
    };
    return this.#save(
      await commands.run('export.geometry', { format: this.geometryFormat.value }, { origin: 'person' }),
    );
  }

  async exportModels() {
    return this.#save(
      await this.plugin.commands.run(
        'export.models',
        { format: this.modelFormat.value, selection: this.modelSelection.value },
        { origin: 'person' },
      ),
    );
  }

  async copyCamera(mvs: string): Promise<string> {
    if (!this.ports.copyText) return 'No clipboard here';
    await this.ports.copyText(mvs);
    return 'Copied the camera as MolViewSpec JSON';
  }
}
