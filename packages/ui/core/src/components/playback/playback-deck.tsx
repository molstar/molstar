/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The deck that holds the playback rows, and a row's leading icon (playback §3).

import type { Child } from '../../dom/index.js';
import { Icon, type IconName } from '../icon/icon.js';
import { classes } from './_generated/playback.module.css.js';
import type { PlaybackLabels } from './labels.js';
import { labelsOf } from './playback-parts.js';

/**
 * The playback controls in one surface, a row each (`StepperRow`, `TimelineRow`, rows of the app's own with
 * `data-row`), a hairline between them; named `labels.deck`. With no row to show, it is not there.
 */
export function PlaybackDeck(props: { children?: Child; labels?: Partial<PlaybackLabels>; class?: string }) {
  return (
    <section
      class={props.class ? `${classes.deck} ${props.class}` : classes.deck}
      aria-label={labelsOf(props.labels).deck}
    >
      {props.children}
    </section>
  );
}

/** A row's leading icon, in a button's slot. */
export function Lead(props: { icon: IconName }) {
  return (
    <span class={classes.lead} aria-hidden="true">
      <Icon name={props.icon} />
    </span>
  );
}
