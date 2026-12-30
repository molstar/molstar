/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The section's model, DOM-free (the package's `_spec`, From the viewer): the package is made, what is in it is listed, and
// only then is it saved, the same bytes.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { StructFile, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { AppCommandId } from './ids.js';
import { AppExportParams } from './params.js';
import type { AppPackage } from './types.js';

export interface AppPorts {
  save(file: StructFile): Promise<void> | void;
}

/** A size as a person says it: `171 kB`, `9.9 MB`. */
export const sizeWord = (bytes: number): string =>
  bytes < 999_500 ? `${Math.max(1, Math.round(bytes / 1e3))} kB` : `${(bytes / 1e6).toFixed(1)} MB`;

export class AppModel {
  readonly #made = new State<AppPackage | undefined>(undefined);
  /** The package as it was made; gone once the scene or the form changed: what is listed is what is saved. */
  readonly made: ReadonlyState<AppPackage | undefined> = this.#made.asReadonly;
  readonly form = new ParamsFormModel(AppExportParams(), undefined, { onChange: () => this.clear() });
  /** Why it cannot be made now. */
  readonly reason: ReadonlyState<string | undefined>;
  readonly #stop: (() => void)[];

  constructor(
    private readonly plugin: StructPlugin,
    private readonly ports: AppPorts,
  ) {
    const { commands, models } = plugin;
    this.reason = derive([models.scene.roots, commands.runs, commands.context] as const, () => {
      const d = commands.describe(AppCommandId);
      return !d || d.available ? undefined : d.reason;
    });
    this.#stop = [models.history.steps, models.snapshots.steps, models.scene.roots].map((s) =>
      (s as ReadonlyState<unknown>).listen(() => this.clear()),
    );
  }

  async make(): Promise<string> {
    this.clear();
    const { format, title } = this.form.values.value;
    // (an extension's command is not in the plugin's typed table)
    const commands = this.plugin.commands as unknown as {
      run(id: string, args: object, options: object): Promise<StructResult<AppPackage>>;
    };
    const r = await commands.run(AppCommandId, { format, title }, { origin: 'person' });
    if (!r.ok) return '';
    this.#made.set(r.value);
    return r.message ?? '';
  }

  async save(): Promise<string> {
    const file = this.#made.value?.file;
    if (!file) return '';
    await this.ports.save(file);
    return `Saved ${file.name}`;
  }

  clear() {
    this.#made.set(undefined);
  }

  dispose() {
    for (const s of this.#stop) s();
  }
}
