/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a file asks before it opens and whether it can be asked (viewer › Stage › Hosts), apart from what draws it.

import type { StructPlugin } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';

export type Prompt = StructPlugin['models']['hostsPrompt'];
export type HostsRequest = NonNullable<Prompt['pending']['value']>;

/** The plugin's prompt; none without the security feature. */
export const hostsPromptOf = (plugin: StructPlugin): Prompt | undefined =>
  (plugin.models as { hostsPrompt?: Prompt }).hostsPrompt;

/** Whether `el` is on the page, no part around it hidden: a person can be asked there. */
export const onScreen = (el: HTMLElement): boolean =>
  el.isConnected && (el.checkVisibility?.({ visibilityProperty: true, opacityProperty: true }) ?? true);
