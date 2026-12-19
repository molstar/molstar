/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { Button } from '../components/button/button.js';
import { Icon } from '../components/icon/icon.js';
import { ScrollArea } from '../components/scroll-area/scroll-area.js';
import {
  bind,
  type Child,
  deepActiveElement,
  type MaybeReactive,
  observeResize,
  setAttr,
  uniqueId,
} from '../dom/index.js';
import { classes } from './_generated/stage-card.module.css.js';
import { DefaultStageLabels, type StageLabels } from './stage-labels.js';
import { StaysAttribute } from './stage-idle.js';
import type { StageModel } from './stage-model.js';

export interface StageCardProps {
  /** The stage it is on (its `compact`: it starts folded there). */
  stage: StageModel;
  /** Its title, and its accessible name. */
  title: MaybeReactive<string>;
  /** Its body: it wraps, and scrolls where the room is short. */
  children: Child;
  /** Under the body (a step's arrows): one line of the block's buttons. */
  footer?: Child;
  /** Close pressed: the app takes it away. None: no Close. */
  onClose?(): void;
  /**
   * What the person chose, folded or open; undefined before they did: folded while the stage is compact. Given, the app
   * keeps it (a card made anew for each step stays as it was left).
   */
  folded?: State<boolean | undefined>;
  /** While the chrome is idle it stays (default true): it is read, not worked. */
  stays?: MaybeReactive<boolean>;
  labels?: Partial<StageLabels>;
}

/**
 * A card over the stage (stage §2, The card), for the last of its `lead`: a title, a body that wraps and scrolls, an
 * optional footer, Fold and Close. Its width is a share of the stage, its height the room the lead has above the bottom
 * row; folded, it is its title alone.
 */
export function StageCard(props: StageCardProps) {
  const labels = { ...DefaultStageLabels, ...props.labels };
  const choice = props.folded ?? new State<boolean | undefined>(undefined);
  const folded = derive([choice, props.stage.compact], (c, compact) => c ?? compact);
  const body = uniqueId('msui-stage-card');
  const named = uniqueId('msui-stage-card-title');
  let viewport: HTMLElement | undefined;
  const close = () => {
    const stage = card.closest('[data-msui-stage]');
    props.onClose?.();
    // gone with the focus on its Close: to the canvas that takes keys, never the page
    queueMicrotask(() => {
      const doc = card.ownerDocument;
      const now = deepActiveElement(doc);
      const canvas = stage?.querySelector<HTMLElement>('[data-msui-stage-canvas]');
      if (!card.isConnected && canvas && canvas.tabIndex >= 0 && (!now || now === doc.body)) canvas.focus();
    });
  };
  const card = (
    <section class={classes.card} data-stage-card="" aria-labelledby={named}>
      <header class={classes.header}>
        <div id={named} class={classes.title} data-tip-overflow="">
          {props.title}
        </div>
        <Button
          variant="ghost"
          icon={derive(folded, (f) => <Icon name={f ? 'chevron-right' : 'chevron-down'} />)}
          title={derive(folded, (f) => (f ? labels.unfold : labels.fold))}
          aria-expanded={derive(folded, (f) => !f)}
          aria-controls={body}
          onClick={() => choice.set(!folded.value)}
        />
        {props.onClose ? <Button variant="ghost" icon="x" title={labels.close} onClick={close} /> : null}
      </header>
      <ScrollArea
        id={body}
        class={classes.body}
        contentClass={classes.content}
        viewportRef={(el) => {
          viewport = el;
        }}
      >
        {props.children}
      </ScrollArea>
      {props.footer === undefined ? null : <footer class={classes.footer}>{props.footer}</footer>}
    </section>
  ) as HTMLElement;
  const area = viewport?.closest<HTMLElement>(`.${classes.body}`);
  const footer = card.querySelector<HTMLElement>(`.${classes.footer}`);
  // what scrolls is reached by the keyboard; what does not is no stop
  if (viewport) {
    const el = viewport;
    const reach = () => setAttr(el, 'tabindex', el.scrollHeight > el.clientHeight + 1 ? '0' : undefined);
    const observer = observeResize(el, reach);
    if (el.firstElementChild) observer?.observe(el.firstElementChild);
  }
  bind(props.stays ?? true, (s) => setAttr(card, StaysAttribute, s));
  bind(folded, (f) => {
    setAttr(card, 'data-folded', f);
    if (area) area.hidden = f;
    if (footer) footer.hidden = f;
  });
  // another title is another text: read from its start
  bind(props.title, () => {
    if (viewport?.scrollTop) viewport.scrollTop = 0;
  });
  return card;
}
