/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The conformance suite (plugin › Commands › Conformance): every registered command, run headless, against what the
// commands design promises: params checked (an unknown key is `invalid`, EC-246), `when` and `describe` agree, a run
// never throws and returns an outcome, the effect matches what changed, a `commit` that changed something is one step
// and its undo restores the document. Framework-free: it returns findings; a test asserts there are none. A lane's
// checks join `ConformanceChecks` at its merge (the security part's `safe` flag check).

import { transientCells } from '../engine/transient-cells.js';
import { StateTree } from '@molstar/core/state';
import type { RunOutcome } from '@molstar/ui/commands/types';
import type { StructPluginInternals } from '../plugin.js';
import { definitionOf } from './adapter.js';
import { checkSafeFlag } from '../security/links.js';
import type { StructCommand } from './types.js';

export interface ConformanceFinding {
  readonly command: string;
  readonly check: string;
  readonly message: string;
}

/** One command under test: its definition, the args it runs with, and the plugin. */
export interface ConformanceSubject {
  readonly plugin: StructPluginInternals;
  readonly command: StructCommand;
  readonly args: object;
}

/** A check: a message for each way the command fails it. */
export type ConformanceCheck = (subject: ConformanceSubject) => Promise<readonly string[]> | readonly string[];

/** The document as data: the engine's tree and each level's saved state, compared by value. */
function documentOf(plugin: StructPluginInternals): string {
  // the document only: transient cells are a drawing (plugin › Engine › Transient cells)
  const state = plugin.host.engine.state.data;
  const tree = StateTree.toJSON(transientCells(state)?.withoutTransient(state.tree) ?? state.tree);
  // a fold (`cell:collapsed`) is the state tree page's view, saved with the session but never a step (plugin › Tools ›
  // State tree): the runner's revision does not see a flag write either
  for (const t of tree.transforms) {
    if (!t.state?.isCollapsed) continue;
    delete t.state.isCollapsed;
    if (!Object.keys(t.state).length) delete t.state;
  }
  const levels = plugin.runner.levels.list.map((l) => [l.id, l.checkpoint()]);
  return JSON.stringify([tree, levels]);
}

/** EC-246: an unknown key is `invalid`, naming the allowed ones (a command with params only). */
const paramsChecked: ConformanceCheck = async ({ plugin, command }) => {
  if (!command.params) return [];
  const r = await plugin.commands.run(command.id, { 'conformance-unknown-key': 1 });
  return !r.ok && r.code === 'invalid' && r.field === 'conformance-unknown-key'
    ? []
    : [`an unknown key ran or failed otherwise (${r.ok ? 'ok' : r.code})`];
};

/** `describe` and a run agree: not available is `blocked` with the same reason. */
const whenAgrees: ConformanceCheck = async ({ plugin, command, args }) => {
  const described = plugin.commands.describe(command.id);
  if (!described || described.available) return [];
  const r = await plugin.commands.run(command.id, args);
  return !r.ok && r.code === 'blocked' && r.message === described.reason
    ? []
    : [`describe says "${described.reason}" but the run ${r.ok ? 'ran' : `was ${r.code}`}`];
};

/** A run returns an outcome and never throws; a success's `changed: false` adds no step (EC-9). */
const resultsAndEffect: ConformanceCheck = async ({ plugin, command, args }) => {
  const out: string[] = [];
  const before = documentOf(plugin);
  const steps = plugin.models.history.steps.value.length;
  let r: RunOutcome;
  // the document as each step the run adds is recorded: a queued commit's end (a declared view run's check)
  let atStep: string | undefined;
  const offSteps = plugin.models.history.steps.listen(() => {
    atStep = documentOf(plugin);
  });
  try {
    r = await plugin.commands.run(command.id, args);
  } catch (e) {
    return [`the run threw: ${e instanceof Error ? e.message : String(e)}`];
  } finally {
    offSteps();
  }
  if (typeof r?.ok !== 'boolean') return ['the run returned no outcome'];
  await plugin.settle();
  const changed = documentOf(plugin) !== before;
  const stepped = plugin.models.history.steps.value.length !== steps;
  const effect = command.effect;
  if (effect !== 'commit' && effect !== 'history' && stepped) {
    // only a view command that declares it queues commits may add a step (plugin › Commands › Conformance): undoing
    // the steps it queued must restore the document, each undo accepted
    if (effect !== 'view' || !command.queues) out.push(`a ${effect} run added a step it did not declare (\`queues\`)`);
    else {
      // as its last queued step left it (nothing of its own after), and undone as before (nothing of its own before)
      if (atStep !== undefined && documentOf(plugin) !== atStep)
        out.push('a view run changed the document outside the steps it queued');
      for (let n = plugin.models.history.steps.value.length - steps; n > 0; n--) {
        const undo = await plugin.commands.run('history.undo');
        if (!undo.ok) {
          out.push(`the undo of a step it queued was refused: ${undo.message}`);
          break;
        }
      }
      if (!out.length && documentOf(plugin) !== before)
        out.push('a view run changed the document outside the steps it queued');
    }
  } else if (effect !== 'commit' && effect !== 'history' && changed) out.push(`a ${effect} run changed the document`);
  if (effect === 'commit' && r.ok && r.result.changed === false && (stepped || changed))
    out.push('`changed: false` but it changed the document or added a step');
  if (effect === 'commit' && r.ok && changed && !stepped) out.push('it changed the document but added no step');
  if (effect === 'commit' && !r.ok && r.code !== 'blocked' && r.code !== 'invalid' && documentOf(plugin) !== before)
    out.push('a failed run left a change behind (all or nothing)');
  // Undo of a commit that changed something restores the document as it was.
  if (effect === 'commit' && r.ok && stepped) {
    const undo = await plugin.commands.run('history.undo');
    if (!undo.ok) out.push(`its undo was refused: ${undo.message}`);
    else if (documentOf(plugin) !== before) out.push('its undo did not restore the document');
  }
  return out;
};

/**
 * The `safe` flag (plugin › Commands › Links): a safe command views or reads, never `settings.*` or `storage.*`; a
 * `commit` one only when it changes nothing but visibility (no such command is flagged yet: the suite names one when
 * it lands).
 */
const safeFlag: ConformanceCheck = ({ command }) => {
  const problem = checkSafeFlag(command);
  return problem ? [problem] : [];
};

/** The checks every command passes; each lane's join here at its merge. */
export const ConformanceChecks: readonly ConformanceCheck[] = [paramsChecked, whenAgrees, resultsAndEffect, safeFlag];

export interface ConformanceOptions {
  /** Args by command id (a command with required params needs a case); default `{}`, its params' defaults. */
  readonly cases?: Readonly<Record<string, object>>;
  /** Ids left out, each with why (a command that waits for its signal). */
  readonly skip?: Readonly<Record<string, string>>;
  readonly checks?: readonly ConformanceCheck[];
}

/** Every registered command through every check, one after another; the findings, none when it conforms. */
export async function checkConformance(
  plugin: StructPluginInternals,
  options: ConformanceOptions = {},
): Promise<ConformanceFinding[]> {
  const findings: ConformanceFinding[] = [];
  const checks = options.checks ?? ConformanceChecks;
  for (const def of plugin.commands.commands.value) {
    const command = definitionOf(def);
    if (!command || options.skip?.[def.id] !== undefined) continue;
    for (const check of checks) {
      const messages = await check({ plugin, command, args: options.cases?.[def.id] ?? {} });
      for (const message of messages) findings.push({ command: def.id, check: check.name, message });
    }
  }
  return findings;
}
