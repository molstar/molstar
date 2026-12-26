/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { download } from '@molstar/core/util/download';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import {
  codedError,
  type StructCommand,
  type StructExtension,
  type StructExtensionContext,
  type StructModels,
} from '@molstar/struct-plugin';
import { type Diagnostic, formatDiagnostic } from '../language/diagnostics.js';
import { createScriptSession, type ScriptSession } from '../language/env.js';
import { type Dialect, DialectNames, Dialects } from '../language/ir.js';
import { compileScript, dialectOfFile, runScript, type ScriptOutput, type ScriptResult } from '../language/script.js';
import { ConsoleModel, scriptTexts } from './console-model.js';
import { registerRepresentations } from './engine.js';
import { readAhead } from './ahead.js';
import { Aims } from './aims.js';
import { isCamera, type ScriptImage, type StructScriptHost } from './host.js';
import { envOf, keepObjects, NamesModel } from './names.js';
import type { EngineTree } from './ops.js';
import { commandPrefixes } from './prefixes.js';
import {
  Engines,
  failureOf,
  filesOf,
  hostIn,
  liveCamera,
  sceneOf,
  takenBack,
  withoutAskingAgain,
  wordsIn,
} from './running.js';
import { ShownModel } from './scene/shown.js';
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
  /** The page's script (_spec §12). */
  readonly shown: ShownModel;
}

/** What `script.run` gives back: what each command printed and said, and what did not read. */
export interface ScriptRunValue {
  readonly outputs: readonly ScriptOutput[];
  readonly ran: number;
  readonly diagnostics: readonly Diagnostic[];
  /** The images the commands made; a browser has downloaded them. */
  readonly files?: readonly ScriptImage[];
}

/** The models of a plugin's command language. */
export function commandLanguageModels(models: StructModels): CommandLanguageModels | undefined {
  return (models as unknown as { ext?: Record<string, CommandLanguageModels | undefined> }).ext?.[CommandLanguageId];
}

/** `script.run`'s params (the stub declares none: their shapes and words come with the chunk, not the app's start). */
const ScriptRunParams = () => ({
  dialect: PD.Select<Dialect>(
    'pymol',
    Dialects.map((d) => [d, DialectNames[d]]),
  ),
  source: PD.Text('', { description: 'The commands: one a line, or separated by ; (help lists them)' }),
  files: PD.Value<readonly ScriptFile[]>([], {
    isHidden: true,
    description: 'Files the commands load or run by name (load model.pdb, @style.pml)',
  }),
  folder: PD.Value<string | undefined>(undefined, { isHidden: true }),
  download: PD.Boolean(true, { isHidden: true }),
});

/** The step's name: the dialect and the first line, cut. */
function labelOf(args: ScriptRunArgs): string {
  const first = args.source.trim().split('\n')[0] ?? '';
  return `${DialectNames[args.dialect]}: ${first.length > 40 ? `${first.slice(0, 39)}…` : first}`;
}

export function commandLanguageCommands(ctx: StructExtensionContext): StructCommand[] {
  const scene = () => sceneOf(ctx);
  const models = () => commandLanguageModels(ctx.models)!;
  const words = () => wordsIn(ctx, models().names);
  const compileArgs = (args: ScriptRunArgs) => {
    const m = models();
    const env = {
      ...envOf(scene(), m.names.value, [...filesOf(args).keys()], words()),
      folder: args.folder,
      scripts: scriptTexts(args.files ?? []),
    };
    return compileScript(args.source, args.dialect, env, m.session);
  };

  const run: StructCommand<ScriptRunArgs, ScriptRunValue> = {
    id: 'script.run',
    title: 'Run PyMOL, VMD or ChimeraX commands',
    category: 'Commands',
    icon: 'terminal',
    alias: ['run pymol commands', 'run vmd commands', 'run chimerax commands', 'run commands'],
    effect: 'commit',
    reshapesScene: true,
    params: ScriptRunParams,
    actsOn: (args) => args.source,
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
          ...(errors[0].hint ? { hint: errors[0].hint } : {}),
          data: { diagnostics: compiled.diagnostics },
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
    before: (args, c, signal) => readAhead(ctx, c, compileArgs(args).commands, signal),
    async run(args, _c, signal, options) {
      const m = models();
      let failed: ScriptResult | undefined;
      let result: ScriptResult | undefined;
      let images: readonly ScriptImage[] = [];
      let ran: StructScriptHost | undefined;
      // the camera is view state, which a group's rollback leaves: given once the text is through
      const own = options.signal ?? signal;
      const camera = liveCamera(ctx, own);
      const before = camera?.read();
      const saysView = compileArgs(args).commands.some(isCamera);
      // a page's text moves the camera by its camera lines alone, and by the first load into an empty scene
      const isPages = args.folder !== undefined;
      const held = saysView || isPages ? camera?.hold() : undefined;
      const takeBack = takenBack(ctx);
      const r = await ctx.commands.group(
        labelOf(args),
        async (group) => {
          const { host } = hostIn(ctx, m.names, args, group.run, signal, options);
          ran = host;
          images = host.images;
          if (camera && before)
            host.camera = {
              ...camera,
              aims: new Aims(before, [], undefined, () => JSON.stringify([camera.lens().mode, camera.lens().fov])),
              framesLoads: (saysView || isPages) && !host.ops.objects().length,
            };
          keepObjects(scene(), m.names);
          result = await withoutAskingAgain(ctx, options.prepared, () =>
            runScript(host, args.source, args.dialect, { session: m.session, signal: options.signal ?? signal }),
          );
          if (!result.ok) {
            failed = result;
            const d = result.diagnostics.find((x) => x.severity === 'error');
            throw new Error(d?.message ?? 'The commands failed.');
          }
          await host.giveView();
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
        await takeBack();
        held?.release();
        // (held, only what the text did itself moved it)
        if (before && (!held || ran?.hasMoved)) await camera!.put(before);
        throw failureOf(args.source, failed ?? result, r.message, ran);
      }
      held?.release();
      const done = result!;
      // given out now the step is made: a run that failed gives no file
      const said = done.outputs;
      if (args.download !== false && typeof document !== 'undefined')
        for (const { name, type, bytes } of images) download(new Blob([bytes as BlobPart], { type }), name);
      const did = said.filter((o) => o.kind === 'did' || o.kind === 'value').map((o) => o.text);
      const line = did.join(' ') || `Ran ${done.ran} command${done.ran === 1 ? '' : 's'}.`;
      return {
        changed: done.changed,
        message: line,
        label: labelOf(args),
        data: {
          outputs: said,
          ran: done.ran,
          diagnostics: done.diagnostics,
          ...(images.length ? { files: images } : {}),
        },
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
    async run(args, _c, signal, options) {
      const file =
        args.file ??
        (args.data !== undefined
          ? { name: args.name ?? 'script.pml', bytes: new TextEncoder().encode(args.data) }
          : undefined);
      if (!file) throw codedError('command-language.invalid', 'There is no script to open.');
      if (!dialectOfFile(file.name)) {
        throw codedError('command-language.invalid', `${file.name} is not a .pml, .tcl, .vmd or .cxc script.`);
      }
      models().console.addFiles([file]);
      // the Console, where the viewer has one (a view run, beside the load's step)
      if (ctx.commands.registered('view.open') !== undefined)
        void ctx.commands.run('view.open', { view: ConsoleTabId }, { signal: options?.signal ?? signal, quiet: true });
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
      const env = envOf(scene(), models().names.value, [], words());
      const objects = env.objects.map((o) => `${o.molecule} ${o.name}`);
      const count = (name: string) => ctx.targets.resolve(ctx.models.selection.namedTarget(name)!).count.atoms;
      const named = [...env.names.entries()].map(([k, s]) => `${k} (${count(k)} atoms)`);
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
      words: () => wordsIn(ctx, names),
      names,
      session,
      log: ctx.models.log,
    });
    return { names, console, session, shown: new ShownModel() } satisfies CommandLanguageModels;
  },
  // what the commands named goes back with a step's Undo and a failed run (_spec §11.1)
  init(ctx) {
    const m = commandLanguageModels(ctx.models);
    if (!m) return undefined;
    // while the Console reads ChimeraX's text, the structures show the numbers it names them by
    const scene = sceneOf(ctx);
    let stop: (() => void) | undefined;
    const follow = (d: Dialect) => {
      stop?.();
      stop = d === 'chimerax' ? scene.useNumbers() : undefined;
    };
    follow(m.console.dialect.value);
    const offs = [
      ctx.checkpoint.add(m.names.level),
      ctx.checkpoint.add(m.shown.level),
      m.console.dialect.listen(follow),
      () => stop?.(),
    ];
    return () => {
      for (const off of offs) off();
    };
  },
  commands: commandLanguageCommands,
  menu: {
    prefixes: (ctx) => {
      const m = commandLanguageModels(ctx.models);
      return m ? commandPrefixes(m.console) : [];
    },
  },
};
