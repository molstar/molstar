/** @jsxImportSource @molstar/ui/dom */
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Keys and gestures listed (commands §6.6): what Help draws of an app's bindings, by itself for an app that has its
// bindings and no command manager. Each key a cap, "or" between the ways, where a gesture works after it.

import { ViewHeading } from '../components/view/blocks.js';
import { classes } from './_generated/help-view.module.css.js';
import type { InputBinding, InputBindingGroup, InputBindingTable, InputWay } from './keys-model.js';

/** The ways to do what a binding does, its own first. */
export function waysOf(b: InputBinding): readonly InputWay[] {
  const { or } = b;
  if (!or?.length) return [b];
  return typeof or[0] === 'string' ? [b, { input: or as readonly string[] }] : [b, ...(or as readonly InputWay[])];
}

/** Groups of bindings, a heading over each. */
export function BindingGroups(props: { groups: readonly InputBindingGroup[]; or?: string }) {
  return (
    <>
      {props.groups.map((g) => (
        <BindingGroup title={g.title} bindings={g.bindings} or={props.or ?? 'or'} />
      ))}
    </>
  );
}

/** Bindings that belong together: what each does, then the ways to do it. */
export function BindingGroup(props: { title: string; bindings: readonly InputBinding[]; or: string }) {
  return (
    <section class={classes.group} aria-label={props.title}>
      <ViewHeading>{props.title}</ViewHeading>
      <dl class={classes.list}>
        {props.bindings.map((b) => (
          <div class={`msui-row msui-row-plain ${classes.row}`}>
            <dt class={classes.action}>{b.action}</dt>
            <dd class={classes.input}>
              {waysOf(b).map((w, i) => (
                <>
                  {i > 0 ? <span class={classes.or}>{props.or}</span> : null}
                  <KeyCaps input={w.input} />
                  {w.on ? <span class={classes.on}>{w.on}</span> : null}
                </>
              ))}
            </dd>
          </div>
        ))}
      </dl>
    </section>
  );
}

/** Bindings by mode: the input, then what it does in each mode (a dash for nothing). */
export function BindingTable(props: { table: InputBindingTable; input: string }) {
  const t = props.table;
  return (
    <section class={classes.group} aria-label={t.title}>
      <ViewHeading>{t.title}</ViewHeading>
      <table class={classes.table}>
        <thead>
          <tr>
            <th scope="col">{props.input}</th>
            {t.modes.map((m) => (
              <th scope="col">{m}</th>
            ))}
          </tr>
        </thead>
        <tbody>
          {t.rows.map((r) => (
            <tr>
              <th scope="row">
                <KeyCaps input={r.input} />
              </th>
              {r.actions.map((a) => (
                <td class={a ? undefined : classes.or}>{a ?? '–'}</td>
              ))}
            </tr>
          ))}
        </tbody>
      </table>
    </section>
  );
}

/** An input as caps: a key or a gesture each. */
export function KeyCaps(props: { input: readonly string[] }) {
  return (
    <kbd class={classes.keys}>
      {props.input.map((k) => (
        <kbd class={classes.key}>{k}</kbd>
      ))}
    </kbd>
  );
}
