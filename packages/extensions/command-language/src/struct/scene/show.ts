/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructCommand, StructExtensionContext } from '@molstar/struct-plugin';
import type { Diagnostic } from '../../language/diagnostics.js';
import type { Unit } from '../../language/dialect.js';
import { createScriptSession, EmptyEnv, type ScriptSession } from '../../language/env.js';
import { type Dialect, DialectNames } from '../../language/ir.js';
import {
  cloneSession,
  type CompiledScript,
  compileScript,
  DialectImpls,
  runScript,
  type ScriptOutput,
  type ScriptResult,
} from '../../language/script.js';
import { readAhead } from '../ahead.js';
import { Aims } from '../aims.js';
import { scriptTexts } from '../console-model.js';
import { keepObjects } from '../names.js';
import type { CommandLanguageModels } from '../plugin.js';
import type { StructScriptHost } from '../host.js';
import { failureOf, hostIn, liveCamera, takenBack, withoutAskingAgain, wordsIn } from '../running.js';
import type { ScriptFile } from '../stub.js';
import type { Said, Shown, ShownModel } from './shown.js';

// `script.show` (_spec §12): a text as the whole scene, one step. What of it the scene has already stays: more lines at
// its end run alone; a change after its last load goes back to where that load ended; anything else runs from the start.

export interface ShowArgs {
  readonly language: Dialect;
  readonly text: string;
  /** The same list for the same files. */
  readonly files: readonly ScriptFile[];
  /** What says that the words are others (they are added before). */
  readonly words?: unknown;
  /** Where a file that is not given is read. */
  readonly folder?: string;
  /** From its start, whatever is there. */
  readonly anew?: boolean;
}

export interface ShowResult {
  /** `same`: nothing ran. `added`: the lines at the end. `after-loads`: what follows the last load. `whole`: all. */
  readonly how: 'same' | 'added' | 'after-loads' | 'whole';
  /** The first line that is not as it was; none: the files or the words are others. */
  readonly line?: number;
  readonly said: readonly (Omit<Said, 'unit'> & { readonly line: number })[];
}

/** The start of every script: the scene as the page first had it. */
const Start = 'start';

const isPrefix = (a: readonly string[], b: readonly string[]) => a.length <= b.length && a.every((x, i) => x === b[i]);

const lineAt = (text: string, offset: number) => text.slice(0, offset).split('\n').length;

/** The text from a place on, every line and column where it was. */
const from = (text: string, at: number) => text.slice(0, at).replace(/[^\n]/g, ' ') + text.slice(at);

interface Plan extends Pick<ShowResult, 'how' | 'line'> {
  readonly units: readonly Unit[];
}

function planOf(model: ShownModel, args: ShowArgs): Plan {
  const { units } = DialectImpls[args.language].split(args.text);
  const text = units.map((u) => u.source);
  const now = model.value;
  if (!now || now.language !== args.language) return { units, how: 'whole', line: 1 };
  if (now.files !== args.files || now.words !== args.words) return { units, how: 'whole' };
  const at = text.findIndex((t, i) => t !== now.units[i]);
  const first = at < 0 ? text.length : at;
  if (first === text.length && first === now.units.length) return { units, how: 'same' };
  const line = lineAt(args.text, units[first]?.at.from ?? args.text.length);
  if (first === now.units.length && !args.anew) return { units, how: 'added', line };
  const { loaded } = model;
  if (args.anew) return { units, how: 'whole', line };
  const isAfter = !!loaded && isPrefix(loaded.units, text) && isPrefix(loaded.units, now.units);
  return { units, how: isAfter ? 'after-loads' : 'whole', line };
}

/** The whole text against nothing, as it is from the start: every error of it, before anything runs. */
function compileWhole(ctx: StructExtensionContext, models: CommandLanguageModels, args: ShowArgs): CompiledScript {
  const env = {
    ...EmptyEnv,
    files: args.files.map((f) => f.name),
    folder: args.folder,
    scripts: scriptTexts(args.files),
    words: wordsIn(ctx, models.names),
  };
  return compileScript(args.text, args.language, env);
}

export function showCommand(
  ctx: StructExtensionContext,
  models: () => CommandLanguageModels,
): StructCommand<ShowArgs, ShowResult> {
  const resultOf = (args: ShowArgs, plan: Plan): ShowResult => ({
    how: plan.how,
    ...(plan.line === undefined ? {} : { line: plan.line }),
    said: (models().shown.value?.said ?? []).map(({ unit, ...s }) => ({
      ...s,
      line: lineAt(args.text, plan.units[unit]?.at.from ?? 0),
    })),
  });
  const labelOf = (args: ShowArgs) => `${DialectNames[args.language]} script`;

  return {
    id: 'script.show',
    title: 'Show a script as the scene',
    category: 'Commands',
    icon: 'terminal',
    effect: 'commit',
    reshapesScene: true,
    coalesce: 'script.show',
    params: () => ({
      language: PD.Text('pymol'),
      text: PD.Text('', { description: 'The whole scene, in commands' }),
      files: PD.Value<readonly ScriptFile[]>([], { isHidden: true }),
      words: PD.Value<unknown>(undefined, { isHidden: true }),
      folder: PD.Value<string | undefined>(undefined, { isHidden: true }),
      anew: PD.Boolean(false, { isHidden: true }),
    }),
    check(given) {
      const args = given as unknown as ShowArgs;
      const compiled = compileWhole(ctx, models(), args);
      const errors: Diagnostic[] = compiled.diagnostics.filter((d) => d.severity === 'error');
      const history = compiled.commands.find((c) => c.kind === 'history');
      if (history && !errors.length)
        errors.push({
          severity: 'error',
          code: 'unsupported',
          message: `${history.source} is the reader's: a script says the scene as it is.`,
          at: history.at,
        });
      if (!errors.length) return undefined;
      const [{ message, hint }] = errors;
      return { message, code: 'command-language.invalid', field: 'text', hint, data: { diagnostics: errors } };
    },
    /** What this run will load, read before it waits: a newer update may still pass it. */
    before(args, c, signal) {
      const plan = planOf(models().shown, args);
      if (plan.how === 'same' || plan.how === 'after-loads') return Promise.resolve(undefined);
      const { commands } = compileWhole(ctx, models(), args);
      const kept = plan.how === 'added' ? models().shown.value!.units.length : 0;
      const from = plan.units[kept]?.at.from ?? 0;
      return readAhead(
        ctx,
        c,
        commands.filter((x) => x.at.from >= from),
        signal,
      );
    },
    unchanged(args) {
      const plan = planOf(models().shown, args);
      if (plan.how !== 'same') return undefined;
      return { changed: false, message: 'The scene is this script already', data: resultOf(args, plan) };
    },
    async run(args, _c, signal, options) {
      const m = models();
      const { shown } = m;
      const plan = planOf(shown, args);
      if (plan.how === 'same')
        return { changed: false, message: 'The scene is this script already', data: resultOf(args, plan) };
      const { units } = plan;
      const sources = units.map((u) => u.source);
      const own = options.signal ?? signal;
      const whole = compileWhole(ctx, m, args);
      const loads = whole.commands.filter((c) => c.kind === 'load');
      const lastLoad = units.reduce((last, u, i) => (loads.some((c) => c.at.from === u.at.from) ? i : last), -1);
      // the older mark stays until this run is through
      const mark = shown.loaded?.mark === 'loaded' ? 'loaded too' : 'loaded';
      let loaded = plan.how === 'whole' ? undefined : shown.loaded;
      const camera = liveCamera(ctx, own);
      const now = camera?.read();
      const held = camera?.hold();
      const takeBack = takenBack(ctx);
      let result: ScriptResult | undefined;
      let ran: StructScriptHost | undefined;
      const r = await ctx.commands.group(
        labelOf(args),
        async (group) => {
          const { host, ops } = hostIn(ctx, m.names, args, group.run, signal, options);
          ran = host;
          host.writesFiles = false;
          let { given } = shown;
          if (plan.how !== 'added') {
            const back = plan.how === 'whole' ? Start : shown.loaded!.mark;
            const isBack = await ops.goBack(() => ctx.checkpoint.backTo(back));
            if (!isBack) {
              ctx.checkpoint.mark(Start);
              shown.camera = now;
              given = undefined;
            }
          }
          keepObjects(ops.scene, m.names);
          const before = shown.value;
          const at = before?.units.length ?? 0;
          await host.beginSelection(before?.selection, plan.how === 'added');
          if (camera && shown.camera) {
            const lens = () => JSON.stringify([camera.lens().mode, camera.lens().fov]);
            const aims = new Aims(shown.camera, before?.aims ?? [], given, lens);
            host.camera = { ...camera, aims, framesLoads: true };
          }
          const text = from(args.text, units[at]?.at.from ?? args.text.length);
          const session = before ? cloneSession(before.session) : createScriptSession();
          const newest = ctx.models.history.steps.value[0]?.id ?? -1;
          const since = plan.how === 'added' && before ? before.since : newest;
          const have = (n: number, outputs: readonly ScriptOutput[], s: ScriptSession): Shown => ({
            language: args.language,
            units: sources.slice(0, n),
            files: args.files,
            words: args.words,
            session: s,
            since,
            aims: host.camera?.aims.all ?? [],
            selection: host.textSelection,
            said: [...(before?.said ?? []), ...saidOf(outputs, units, n, whole.diagnostics)],
          });
          // its variables as they are at the last load, for who goes back there
          const atLoad =
            lastLoad < at
              ? undefined
              : compileScript(text.slice(0, units[lastLoad].at.to), args.language, host.env(), session).session;
          const run = () =>
            runScript(host, text, args.language, {
              session,
              signal: own,
              after: (cmd, next, outputs) => {
                if (!atLoad || cmd.at.from !== units[lastLoad].at.from || next?.at.from === cmd.at.from) return;
                shown.set(have(lastLoad + 1, outputs, atLoad));
                ctx.checkpoint.mark(mark);
                loaded = { mark, units: sources.slice(0, lastLoad + 1) };
              },
            });
          result = await withoutAskingAgain(ctx, options.prepared, run);
          if (!result.ok) throw new Error(result.diagnostics.find((d) => d.severity === 'error')?.message);
          shown.set(have(units.length, result.outputs, session));
        },
        undefined,
        {
          signal: own,
          ...(options.origin ? { origin: options.origin } : {}),
          ...(options.scope ? { scope: options.scope } : {}),
        },
      );
      if (!r.ok) await takeBack();
      held?.release();
      const aims = ran?.camera?.aims;
      if (!r.ok) {
        // (an added function may have moved it)
        if (now && ran?.hasMoved) await camera!.put(now);
        throw failureOf(args.text, result, r.message, ran);
      }
      // the camera is the text's where its aims are others: else where a person has it, not written at all
      if (aims) {
        if (!aims.isGiven) await camera!.put(aims.view);
        shown.given = aims.all;
      }
      shown.loaded = loaded;
      return { changed: true, message: 'Showed the script', label: labelOf(args), data: resultOf(args, plan) };
    },
  };
}

/** What was said of the first `n` commands, each with its command's place. */
function saidOf(
  outputs: readonly ScriptOutput[],
  units: readonly Unit[],
  n: number,
  diagnostics: readonly Diagnostic[],
): Said[] {
  return outputs.flatMap(({ at, kind, text, source }) => {
    const unit = units.findIndex((u) => at.from >= u.at.from && at.from <= u.at.to);
    if (unit >= n) return [];
    const hint = kind === 'warning' && diagnostics.find((d) => d.message === text && d.at.from === at.from)?.hint;
    return [{ unit: Math.max(0, unit), kind, text, source, ...(hint ? { hint } : {}) }];
  });
}
