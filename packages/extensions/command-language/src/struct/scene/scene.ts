/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { arrayEqual } from '@molstar/core/util/array';
import { deepEqual } from '@molstar/core/util/object';
import {
  codedError,
  type StructPlugin,
  type StructCommand,
  type StructExtensionContext,
  type StructResult,
  type StructRunById,
} from '@molstar/struct-plugin';
import { unrecorded } from '@molstar/struct-plugin/extension';
import type { Scene, SceneHost, ShowWhen, ViewIssue, ViewResult } from '@molstar/struct-plugin/mvs';
// (each by its own path: `/default`'s every feature would make its lazy code part of the page's bundle, and what that
// shares with the start would grow the start)
import { Measurement } from '@molstar/struct-plugin/features/measurement';
import { Superposition } from '@molstar/struct-plugin/features/superposition';
import { Tools } from '@molstar/struct-plugin/features/tools';
import { Trajectory } from '@molstar/struct-plugin/features/trajectory';
import { QueryLanguages } from '@molstar/struct-plugin/selection/languages';
import { DialectNames } from '../../language/ir.js';
import type { GivenFile, Script } from '../scripts.js';
import { envOf } from '../names.js';
import { CommandLanguageLoaded, commandLanguageCommands, commandLanguageModels } from '../plugin.js';
import type { ScriptFile } from '../stub.js';
import { hintOf, inTurn, Invalid, issuesOf, pageFolder, readGiven } from './given.js';
import { type ShowArgs, showCommand, type ShowResult } from './show.js';

// A page's scene in one of the three languages (_spec §12), over `script.show`: the page's files read, its words added,
// the run it asks for, and what the page is told.

const Owner = 'command-language.page';

/** What a script says that a scene's plugin has not of itself. */
const Needs = {
  features: [QueryLanguages, Tools, Measurement, Superposition, Trajectory],
  // (the app's own has no `script.show`: its stub declares what it brings)
  extensions: [
    {
      ...CommandLanguageLoaded,
      commands: (ctx: StructExtensionContext) => [
        ...commandLanguageCommands(ctx),
        showCommand(ctx, () => commandLanguageModels(ctx.models)!) as unknown as StructCommand,
      ],
    },
  ],
};

export class ScriptScene implements Scene<Script> {
  /** The one asked for last: an older one under way ends. */
  #asked: AbortController | undefined;
  /** The files of the script shown, as given and as bytes: the same again are the same list. */
  #files: { readonly given: readonly GivenFile[]; readonly read: readonly ScriptFile[] } = { given: [], read: [] };
  #words: { readonly given: Script['words']; readonly remove?: () => void } = { given: undefined };

  #plugin: StructPlugin | undefined;

  constructor(private readonly host: SceneHost) {}

  /** The script's words for a structure: its name, VMD's molecule, ChimeraX's number. */
  about(ref: string): string | undefined {
    const models = this.#plugin && commandLanguageModels(this.#plugin.models);
    const { language } = models?.shown.value ?? {};
    const own = models?.names.value.objects[ref];
    if (!own || !language) return undefined;
    if (language === 'vmd') return `, molecule ${own.molecule} (${own.name}) in the script`;
    if (language === 'pymol') return `, ${own.name} in the script`;
    const { objects } = envOf(this.#plugin!.models.scene, models.names.value, []);
    const { number } = objects.find((o) => o.name === own.name) ?? {};
    return number ? `, #${number} in the script` : undefined;
  }

  /** The language, how much of it, and the names it saved: a name is on no node. */
  get beside(): readonly string[] {
    const plugin = this.#plugin;
    const now = plugin && commandLanguageModels(plugin.models)?.shown.value;
    if (!now) return [];
    const { units, language } = now;
    const { selection } = plugin.models;
    const count = (name: string) => plugin.targets.resolve(selection.namedTarget(name)!).count.atoms;
    return [
      `script: ${units.length} ${DialectNames[language]} command${units.length === 1 ? '' : 's'}`,
      ...selection.named.value.map(({ name }) => `name: ${name}, ${count(name)} atom${count(name) === 1 ? '' : 's'}`),
    ];
  }

  async show(values: readonly Script[], when: ShowWhen): Promise<ViewResult> {
    const [script] = values;
    if (values.length !== 1)
      throw codedError('struct.mount.not-a-scene', `A scene is one script, not ${values.length}: join their texts`);
    const { language, text } = script;
    if (!text.trim())
      return failed(`There are no commands in this ${DialectNames[language]} script`, `Write ${language}('…')`);
    const plugin = await this.host.plugin(Needs);
    this.#plugin = plugin;
    const files = await this.#filesOf(script.files ?? []);
    const wrong = this.#readsWrong(plugin, script, files);
    // (one under way still stands)
    if (wrong) return { ok: false, issues: issuesOf(wrong, text) };
    this.#asked?.abort();
    const { signal } = (this.#asked = new AbortController());
    return inTurn(plugin, () => this.#showNow(plugin, script, files, when, signal));
  }

  /** What of a text does not read, known before anything is done; with other words, only its run knows. */
  #readsWrong(plugin: StructPlugin, { language, text, words }: Script, files: readonly ScriptFile[]) {
    if (!commandLanguageModels(plugin.models) || !deepEqual(words, this.#words.given)) return undefined;
    const args: ShowArgs = { language, text, files, words: this.#words.given, folder: pageFolder() };
    const command = plugin.commands.registered('script.show') as unknown as StructCommand<ShowArgs> | undefined;
    const no = command?.check?.(args as never, plugin as never);
    if (!no || typeof no === 'string') return undefined;
    const { code = Invalid, message, hint, data } = no;
    return { message, ...(hint ? { hint } : {}), detail: { code, data } };
  }

  async #showNow(
    plugin: StructPlugin,
    script: Script,
    files: readonly ScriptFile[],
    when: ShowWhen,
    signal: AbortSignal,
  ): Promise<ViewResult> {
    if (signal.aborted) return Overtaken;
    const { language, text } = script;
    const problem = await this.#addWords(plugin, script);
    if (problem) return { ok: false, issues: [problem] };
    if (signal.aborted) return Overtaken;
    const { history } = plugin.models;
    const args: ShowArgs = { language, text, files, words: this.#words.given, folder: pageFolder() };
    const run = plugin.commands.run as unknown as StructRunById;
    const since = commandLanguageModels(plugin.models)?.shown.value?.since ?? -1;
    const isTouched = history.steps.value.some((s) => s.id > since && s.origin.kind === 'person');
    const ask = async (anew: boolean) =>
      (await run(
        'script.show',
        anew ? { ...args, anew } : args,
        // (what a page says is no step: plugin › History, Outside it)
        unrecorded({
          origin: this.host.origin,
          scope: { origin: readsOf(this.host.origin, when.readAs) },
          signal,
        }),
      )) as StructResult<ShowResult>;
    let r = await ask(false);
    // a line added to what a person changed (a structure closed that it names): the script from its start
    if (!r.ok && isTouched && r.detail?.code === 'command-language.failed' && !signal.aborted) r = await ask(true);
    if (signal.aborted) return Overtaken;
    if (!r.ok) return { ok: false, issues: issuesOf(r, text) };
    const { how, line, said } = r.value!;
    const issues = said.filter((s) => s.kind === 'warning').map((s) => hintOf(s.line, s.text, s.hint));
    if (how === 'whole' || how === 'after-loads') {
      if (isTouched)
        issues.push({
          code: 'command-language.changes-lost',
          message: `${line === undefined ? 'Its files or words' : `Line ${line}`} changed, so the script ran again and what the reader had changed is gone`,
          hint: "Append lines, or use parts, to keep the reader's changes",
          isHint: true,
        });
    }
    return { ok: true, issues };
  }

  async #filesOf(given: readonly GivenFile[]): Promise<readonly ScriptFile[]> {
    const last = this.#files.given;
    if (given.length !== last.length || !given.every((f, i) => isSameFile(f, last[i]))) {
      this.#files = { given, read: await readGiven(given) };
    }
    return this.#files.read;
  }

  /** The script's own words in the place of the last one's. */
  async #addWords(plugin: StructPlugin, { words }: Script): Promise<ViewIssue | undefined> {
    if (words === this.#words.given || (words && deepEqual(words, this.#words.given))) return undefined;
    const command = this.host.origin === 'url' && words?.find((w) => 'run' in w);
    if (command)
      return {
        code: Invalid,
        message: `The command '${command.name}' is not added: this page's address says the script (origin: 'url')`,
      };
    this.#words.remove?.();
    this.#words = { given: undefined };
    if (!words) return undefined;
    try {
      this.#words = { given: words, remove: await plugin.targets.addWords(Owner, words) };
      return undefined;
    } catch (e) {
      return { code: (e as { code?: string }).code ?? Invalid, message: (e as Error).message };
    }
  }
}

/** One read at each render from the same text or bytes is the same. */
function isSameFile(a: GivenFile, b: GivenFile): boolean {
  if (a === b) return true;
  if (!('data' in a) || !('data' in b) || a.name !== b.name) return false;
  if (typeof a.data === 'string' || typeof b.data === 'string') return a.data === b.data;
  return arrayEqual(a.data, b.data);
}

const Overtaken: ViewResult = { ok: true, issues: [], overtaken: true };

const failed = (message: string, hint?: string): ViewResult => ({
  ok: false,
  issues: [{ code: Invalid, message, ...(hint ? { hint } : {}) }],
});

/** Whose reads the script's addresses are: a file's, unless the page says more; never more than who asks. */
function readsOf(origin: 'host' | 'url', readAs: ShowWhen['readAs']) {
  if (!readAs) return 'file';
  return origin === 'url' ? 'url' : readAs;
}
