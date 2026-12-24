/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Button } from '../components/button/button.js';
import { Icon } from '../components/icon/icon.js';
import { ScrollArea } from '../components/scroll-area/scroll-area.js';
import { Show } from '../dom/index.js';
import { classes } from './_generated/log-view.module.css.js';
import { LogKindIcons } from './log-icons.js';
import type { LogAction, LogEntry } from './log-model.js';
import type { LogViewLabels } from './log-view.js';

/**
 * An entry read whole (log §3, An entry whole): its text and detail wrapped and selectable, where it comes from, its
 * action and its close, under the list. It follows the entry on show (a repeat's count, another entry) in place.
 */
export function LogEntryWhole(props: {
  entry: ReadonlyState<LogEntry | undefined>;
  id: string;
  labels: LogViewLabels;
  onAction?(action: LogAction, entry: LogEntry): void;
  onClose(): void;
}) {
  const { entry, labels: l } = props;
  const text = (of: (e: LogEntry) => string | undefined) => derive(entry, (e) => (e && of(e)) ?? '');
  const detail = text((e) => e.detail);
  const action = text((e) => e.action?.label);
  return (
    // a press elsewhere (a message's) gives it the focus (log §3): its name, then its words, said once
    <ScrollArea class={classes.wholeBox}>
      <section
        class={classes.whole}
        id={props.id}
        tabIndex={-1}
        aria-label={l.entry}
        aria-describedby={`${props.id}-text ${props.id}-detail`}
        data-log-whole=""
        data-kind={text((e) => e.kind)}
      >
        <div class={classes.wholeHead}>
          <Show when={derive(entry, (e) => e?.kind)}>
            {(kind) => <Icon name={LogKindIcons[kind]} class={classes.kind} />}
          </Show>
          <p class={classes.wholeText} id={`${props.id}-text`}>
            {text((e) => e.text)}
          </p>
          <Button variant="ghost" size="sm" icon={<Icon name="x" />} title={l.close} onClick={() => props.onClose()} />
        </div>
        <p class={classes.wholeDetail} id={`${props.id}-detail`} hidden={derive(detail, (d) => !d)}>
          {detail}
        </p>
        <p class={classes.wholeFacts}>{text((e) => l.facts(e))}</p>
        {props.onAction ? (
          <Show when={derive(action, (a) => !!a)}>
            {() => (
              <Button
                size="sm"
                class={classes.wholeAction}
                onClick={() => {
                  const e = entry.value;
                  if (e?.action) props.onAction?.(e.action, e);
                }}
              >
                {action}
              </Button>
            )}
          </Show>
        ) : null}
      </section>
    </ScrollArea>
  );
}
