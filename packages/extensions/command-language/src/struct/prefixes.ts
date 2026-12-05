/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { CommandMenuItem, CommandMenuPrefix } from '@molstar/ui/commands/types';
import { applyCompletion, complete } from '../language/completion.js';
import { describeCommand } from '../language/describe.js';
import { formatDiagnostic } from '../language/diagnostics.js';
import { type Dialect, DialectNames, Dialects } from '../language/ir.js';
import { hasErrors } from '../language/script.js';
import type { ConsoleModel } from './console-model.js';

// The language in the command menu (_spec §11.3; plugin › Commands › Menu, palette prefixes): `pymol `, `vmd `, and
// `!` for the default dialect. A line's rows are its parse: what it will do (Enter runs it as one step, as the
// person's: never in the Console's transcript) or what does not read (a row that keeps the menu open), then
// completions that edit the line. `undo` and `redo` alone run the plugin's own history.

/** Rows show this many completions at most. */
const MaxCompletions = 8;

/** The rows for a line typed after a prefix. */
export function prefixRows(model: ConsoleModel, prefix: string, dialect: Dialect, text: string): CommandMenuItem[] {
  const name = DialectNames[dialect];
  if (!text.trim()) {
    return [
      {
        id: `${dialect}:help`,
        label: `Type a ${name} command`,
        detail:
          dialect === 'pymol'
            ? 'show sticks, resn HEM · color red, chain A · help'
            : 'mol addrep top · mol color Chain · help',
        icon: 'terminal',
        run: () => true,
      },
    ];
  }
  const compiled = model.preview(text, dialect);
  const errors = compiled.diagnostics.filter((d) => d.severity === 'error');
  const c = complete(text, dialect, model.env());
  const completions: CommandMenuItem[] = c.items
    .filter((i) => i.insert !== text.slice(c.from, c.to))
    .slice(0, MaxCompletions)
    .map((i) => ({
      id: `${dialect}:complete:${i.label}`,
      label: i.label,
      ...(i.detail ? { detail: i.detail } : {}),
      run: () => ({ text: `${prefix}${applyCompletion(text, c, i)}` }),
    }));
  if (errors.length) {
    const first: CommandMenuItem = {
      id: `${dialect}:error`,
      label: formatDiagnostic(text, { ...errors[0], hint: undefined } as (typeof errors)[number]),
      detail: errors[0].hint ?? '',
      icon: 'circle-alert',
      // A line that does not read stays in the menu to be fixed.
      run: () => true,
    };
    // While the line is being typed (the error is about its end), the completions come first.
    const atEnd = errors[0].at.to >= text.trimEnd().length;
    return atEnd && completions.length ? [...completions, first] : [first, ...completions];
  }
  const lone = compiled.commands.length === 1 ? compiled.commands[0] : undefined;
  const label = compiled.commands.map(describeCommand).filter(Boolean).join('; ') || 'Nothing to run';
  const warnings = compiled.diagnostics.filter((d) => d.severity !== 'error').map((d) => d.message);
  const commands = model.options.commands;
  const runRow: CommandMenuItem = {
    id: `${dialect}:run`,
    label,
    detail: warnings.join(' ') || `${name} · Enter runs it`,
    icon: 'terminal',
    run: () => {
      if (lone?.kind === 'history') void commands.run(`history.${lone.action}`, {}, { origin: 'person' });
      else if (!hasErrors(compiled.diagnostics)) {
        void commands.run('script.run', { dialect, source: text }, { origin: 'person' });
      }
    },
  };
  return [runRow, ...completions];
}

/** The prefixes: `pymol `, `vmd `, and `!` for the default dialect. */
export function commandPrefixes(model: ConsoleModel): CommandMenuPrefix[] {
  const word = (dialect: Dialect): CommandMenuPrefix => ({
    char: `${dialect} `,
    title: `${DialectNames[dialect]} command`,
    placeholder: `A ${DialectNames[dialect]} command`,
    items: (text) => prefixRows(model, `${dialect} `, dialect, text),
  });
  return [
    word('pymol'),
    word('vmd'),
    {
      char: '!',
      title: 'Command in the default dialect',
      placeholder: 'A command in your default dialect (PyMOL or VMD)',
      items: (text) => {
        const dialect = model.defaultDialect.value;
        // The choice is made here, where it is used (no setting elsewhere to look for); it lasts for the session.
        const choose = (d: Dialect, label: string): CommandMenuItem => ({
          id: `command-language:dialect:${d}`,
          label,
          detail: 'For this session',
          icon: 'terminal',
          run: () => {
            model.setDefaultDialect(d);
            // another text than the one shown: the menu reads its rows again, now in the dialect chosen
            return { text: '! ' };
          },
        });
        if (!dialect) return Dialects.map((d) => choose(d, `Read ! as ${DialectNames[d]}`));
        const rows = prefixRows(model, '!', dialect, text);
        if (text.trim()) return rows;
        const other = Dialects.find((d) => d !== dialect)!;
        return [...rows, choose(other, `Read ! as ${DialectNames[other]} instead of ${DialectNames[dialect]}`)];
      },
    },
  ];
}
