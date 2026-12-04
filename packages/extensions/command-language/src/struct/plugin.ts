/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import {
  codedError,
  type StructCommand,
  type StructExtension,
  type StructExtensionContext,
  type StructModels,
} from '@molstar/struct-plugin';
import type { StructSceneModel } from '@molstar/struct-plugin/models/scene';
import { type Diagnostic, formatDiagnostic } from '../language/diagnostics.js';
import { createScriptSession, type ScriptSession } from '../language/env.js';
import { type Dialect, DialectNames } from '../language/ir.js';
import { compileScript, dialectOfFile, runScript, type ScriptOutput, type ScriptResult } from '../language/script.js';
import { ConsoleModel, scriptTexts } from './console-model.js';
import { registerRepresentations } from './engine.js';
import { StructScriptHost } from './host.js';
import { envOf, keepObjects, NamesModel } from './names.js';
import { type EngineTree, Ops } from './ops.js';
import { commandPrefixes } from './prefixes.js';
import {
  CommandLanguageId,
  CommandLanguageTitle,
  ConsoleTabId,
  type ScriptFile,
  ScriptFormats,
  type ScriptRunArgs,
} from './stub.js';

// The command language's Struct* plugin part, loaded (_spec §11.1): the dialects' IR run on the plugin's commands.
// `script.run` is a lane command composing others in one group (one step, all or nothing: every error of the text said
// before anything runs; a runtime failure names its line, the group rolls back what ran before it); `script.open` is
// the script formats' command (the file into the Console's composer, nothing run: EC-289); `script.names` a read. The
// engine is read through the engine hook only (the tree the host walks), never written.

/** The extension's models (`plugin.models.ext['command-language']`). */
export interface CommandLanguageModels {
  readonly names: NamesModel;
  readonly console: ConsoleModel;
  readonly session: ScriptSession;
}

/** What `script.run` gives back: what each command printed and said, and what did not read. */
export interface ScriptRunValue {
  readonly outputs: readonly ScriptOutput[];
  readonly ran: number;
  readonly diagnostics: readonly Diagnostic[];
}

/** The models of a plugin's command language. */
export function commandLanguageModels(models: StructModels): CommandLanguageModels | undefined {
  return (models as unknown as { ext?: Record<string, CommandLanguageModels | undefined> }).ext?.[CommandLanguageId];
}

/** The engine's tree per plugin (its models are the key): set by the engine hook. */
const Engines = new WeakMap<object, EngineTree>();

/** What may follow an image in a script (it saves the scene the commands leave): reads, prints, other images. */
const Trailing = new Set(['export.image', 'read', 'print']);

const sceneOf = (ctx: StructExtensionContext) => (ctx.models as unknown as { scene: StructSceneModel }).scene;

/** A camera model's main view, if composed. */
function cameraNow(ctx: StructExtensionContext) {
  const camera = (ctx.models as unknown as { camera?: { view(id?: string): { value: object } } }).camera;
  return () => camera?.view().value as ReturnType<Ops['cameraNow']>;
}

/** The main view's camera now, if a camera is composed. */
async function snapshotCamera(ctx: StructExtensionContext): Promise<object | undefined> {
  if (ctx.commands.registered('camera.snapshot') === undefined) return undefined;
  const r = await ctx.commands.run('camera.snapshot', {}, { quiet: true });
  return r.ok ? (r.value as object) : undefined;
}

/** The camera back as it was, where the commands moved it. */
async function restoreCamera(ctx: StructExtensionContext, before: object | undefined): Promise<void> {
  if (!before) return;
  const now = await snapshotCamera(ctx);
  if (JSON.stringify(now) === JSON.stringify(before)) return;
  await ctx.commands.run('camera.set', { camera: before, durationMs: 0 }, { quiet: true });
}

/** `script.run`'s params (the stub declares none: their shapes and words come with the chunk, not the app's start). */
const ScriptRunParams = () => ({
  dialect: PD.Select<Dialect>('pymol', [
    ['pymol', 'PyMOL'],
    ['vmd', 'VMD'],
  ]),
  source: PD.Text('', { description: 'The commands: one a line, or separated by ; (help lists them)' }),
  files: PD.Value<readonly ScriptFile[]>([], {
    isHidden: true,
    description: 'Files the commands load or run by name (load model.pdb, @style.pml)',
  }),
});

/** The step's name: the dialect and the first line, cut. */
function labelOf(args: ScriptRunArgs): string {
  const first = args.source.trim().split('\n')[0] ?? '';
  return `${DialectNames[args.dialect]}: ${first.length > 40 ? `${first.slice(0, 39)}…` : first}`;
}

export function commandLanguageCommands(ctx: StructExtensionContext): StructCommand[] {
  const scene = () => sceneOf(ctx);
  const models = () => commandLanguageModels(ctx.models)!;
  const filesOf = (args: ScriptRunArgs) => new Map((args.files ?? []).map((f) => [f.name, f]));
  const compileArgs = (args: ScriptRunArgs) => {
    const m = models();
    const env = { ...envOf(scene(), m.names.value, [...filesOf(args).keys()]), scripts: scriptTexts(args.files ?? []) };
    return compileScript(args.source, args.dialect, env, m.session);
  };

  const run: StructCommand<ScriptRunArgs, ScriptRunValue> = {
    id: 'script.run',
    title: 'Run PyMOL or VMD commands',
    category: 'Commands',
    icon: 'terminal',
    alias: ['run pymol commands', 'run vmd commands', 'run commands'],
    effect: 'commit',
    reshapesScene: true,
    params: ScriptRunParams,
    // Every error of the text, before anything runs (EC-228): one refusal naming each line.
    check(args) {
      const a = args as unknown as ScriptRunArgs;
      if (!a.source?.trim())
        return { message: 'There are no commands.', code: 'command-language.invalid', field: 'source' };
      const compiled = compileArgs(a);
      const errors = compiled.diagnostics.filter((d) => d.severity === 'error');
      if (errors.length) {
        return {
          message: errors.map((d) => formatDiagnostic(a.source, { ...d, hint: undefined } as Diagnostic)).join('\n'),
          code: 'command-language.invalid',
          field: 'source',
          data: { diagnostics: compiled.diagnostics },
        };
      }
      // an image saves the scene the commands leave, after the step commits (an output is not undone): so it comes last
      const image = compiled.commands.findIndex((c) => c.kind === 'export.image');
      const after = image < 0 ? undefined : compiled.commands.slice(image + 1).find((c) => !Trailing.has(c.kind));
      if (after) {
        return {
          message: `An image is saved once the commands are done, so it shows the scene they leave: put ${compiled.commands[image].source ?? 'it'} last.`,
          code: 'command-language.invalid',
          field: 'source',
        };
      }
      const lone = compiled.commands.length === 1 ? compiled.commands[0] : undefined;
      if (lone?.kind === 'history') {
        return {
          message: `${lone.source} is the plugin's own Undo and Redo, not a command of a step.`,
          code: 'command-language.invalid',
          field: 'source',
        };
      }
      return undefined;
    },
    async run(args, _c, signal, options) {
      const engine = Engines.get(ctx.models);
      if (!engine) throw codedError('command-language.failed', 'The command language is not loaded.');
      const m = models();
      let failed: ScriptResult | undefined;
      let result: ScriptResult | undefined;
      let outputs: StructScriptHost['outputs'] = [];
      // the camera is view state, which a group's rollback leaves: put back here on a failure
      const cameraBefore = await snapshotCamera(ctx);
      const r = await ctx.commands.group(
        labelOf(args),
        async (group) => {
          const ops = new Ops(engine, scene(), m.names, group.run, cameraNow(ctx), ctx.config);
          const host = new StructScriptHost(ops, filesOf(args), scriptTexts(args.files ?? []));
          outputs = host.outputs;
          keepObjects(scene(), m.names);
          result = await runScript(host, args.source, args.dialect, {
            session: m.session,
            signal: options.signal ?? signal,
          });
          if (!result.ok) {
            failed = result;
            const d = result.diagnostics.find((x) => x.severity === 'error');
            throw new Error(d?.message ?? 'The commands failed.');
          }
        },
        undefined,
        {
          signal: options.signal ?? signal,
          ...(options.origin ? { origin: options.origin } : {}),
          // the run's read scope: a URL-origin run's inner reads are judged by it (plugin › Security)
          ...(options.scope ? { scope: options.scope } : {}),
        },
      );
      if (!r.ok) {
        // the names, rep defaults and display went back with the scene: a checkpoint level (`names.ts`)
        await restoreCamera(ctx, cameraBefore);
        const outcome = failed ?? result;
        const found = outcome?.diagnostics.find((x) => x.severity === 'error');
        // a line the group stopped (its run aborted) says why the group failed (a read the scope refused)
        const d =
          found && found.message === 'Aborted.' && r.message && r.message !== 'Aborted.'
            ? { ...found, message: r.message }
            : found;
        const ran = outcome?.ran ?? 0;
        const undone = ran
          ? ` The ${ran === 1 ? 'line' : `${ran} lines`} before ${ran === 1 ? 'it was' : 'it were'} undone.`
          : '';
        const message = d ? `${formatDiagnostic(args.source, { ...d, hint: undefined })}${undone}` : r.message;
        throw codedError('command-language.failed', message, d?.hint, undefined, {
          outputs: outcome?.outputs ?? [],
          ran,
          diagnostics: outcome?.diagnostics ?? [],
        } satisfies ScriptRunValue);
      }
      const done = result!;
      // the images, now the step is made (an output is not undone): the scene the commands left
      const saved: ScriptOutput[] = [];
      for (const o of outputs) {
        const out = await ctx.commands.run(o.id, o.args, {
          quiet: true,
          ...(options.origin ? { origin: options.origin } : {}),
          ...(options.signal ? { signal: options.signal } : {}),
        });
        const where = { at: o.at, source: o.source };
        saved.push(
          out.ok
            ? { ...where, kind: 'did', text: out.message || 'Saved the image.' }
            : { ...where, kind: 'warning', text: `The image was not saved: ${out.message}` },
        );
      }
      const said = saved.length ? [...done.outputs, ...saved] : done.outputs;
      const did = said.filter((o) => o.kind === 'did' || o.kind === 'value').map((o) => o.text);
      const changes = done.commands.some((c) => c.kind !== 'read' && c.kind !== 'print');
      const line = did.join(' ') || `Ran ${done.ran} command${done.ran === 1 ? '' : 's'}.`;
      return {
        changed: changes,
        message: line,
        label: labelOf(args),
        data: { outputs: said, ran: done.ran, diagnostics: done.diagnostics },
      };
    },
  };

  const open: StructCommand<{ file?: ScriptFile; data?: string; name?: string }> = {
    id: 'script.open',
    title: 'Open a script in the console',
    category: 'Commands',
    icon: 'terminal',
    effect: 'view',
    params: () => ({
      file: PD.Value<ScriptFile | undefined>(undefined, { isHidden: true }),
      name: PD.Text('script.pml'),
    }),
    // A script from Open files, a drop or a host: into the Console's composer, run by Enter only (EC-289).
    async run(args) {
      const file =
        args.file ??
        (args.data !== undefined
          ? { name: args.name ?? 'script.pml', bytes: new TextEncoder().encode(args.data) }
          : undefined);
      if (!file) throw codedError('command-language.invalid', 'There is no script to open.');
      if (!dialectOfFile(file.name)) {
        throw codedError('command-language.invalid', `${file.name} is not a .pml, .tcl or .vmd script.`);
      }
      models().console.addFiles([file]);
      // the Console, where the viewer has one (a view run, beside the load's step)
      if (ctx.commands.registered('view.open') !== undefined)
        void ctx.commands.run('view.open', { view: ConsoleTabId }, { quiet: true });
      return { changed: false, message: `${file.name} is in the Console: Enter runs it.` };
    },
  };

  const names: StructCommand<
    Record<never, never>,
    { objects: { name: string; molecule: number }[]; names: string[] }
  > = {
    id: 'script.names',
    title: 'List the objects and named selections of the commands',
    category: 'Commands',
    icon: 'terminal',
    alias: ['named selections', 'molecule ids'],
    effect: 'read',
    async run() {
      const env = envOf(scene(), models().names.value);
      const objects = env.objects.map((o) => `${o.molecule} ${o.name}`);
      const named = [...env.names.entries()].map(([k, s]) => `${k}: ${s.text}`);
      return {
        message: [
          `Objects (VMD molecule ids): ${objects.join(', ') || 'none'}${env.top ? `; top: ${env.top}` : ''}.`,
          `Named selections: ${named.join(', ') || 'none'}.`,
        ].join('\n'),
        data: {
          objects: env.objects.map(({ name, molecule }) => ({ name, molecule })),
          names: [...env.names.keys()],
        },
      };
    },
  };

  return [run, open, names] as unknown as StructCommand[];
}

/** The loaded plugin part (its stub is `CommandLanguage`, `src/struct-plugin.ts`). */
export const CommandLanguageLoaded: StructExtension = {
  id: CommandLanguageId,
  title: CommandLanguageTitle,
  version: '1',
  formats: ScriptFormats,
  engineHook(ctx) {
    registerRepresentations(ctx);
    Engines.set(ctx.models, ctx.engine as unknown as EngineTree);
    return () => {
      Engines.delete(ctx.models);
    };
  },
  models(ctx) {
    const names = new NamesModel();
    const session = createScriptSession();
    const console = new ConsoleModel({
      commands: ctx.commands,
      scene: sceneOf(ctx),
      names,
      session,
      log: ctx.models.log,
    });
    return { names, console, session } satisfies CommandLanguageModels;
  },
  // what the commands named goes back with a step's Undo and a failed run (_spec §11.1)
  init(ctx) {
    const m = commandLanguageModels(ctx.models);
    return m ? ctx.checkpoint.add(m.names.level) : undefined;
  },
  commands: commandLanguageCommands,
  menu: {
    prefixes: (ctx) => {
      const m = commandLanguageModels(ctx.models);
      return m ? commandPrefixes(m.console) : [];
    },
  },
};
