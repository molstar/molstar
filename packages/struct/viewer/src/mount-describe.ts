/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `view.describe()` (viewer › Hosts › A scene in a page), a chunk of its own: what the scene has now, a line each, and the
// view's own problems; or what there is.

import type { StructPlugin } from '@molstar/struct-plugin';
import {
  type Area,
  type DescribeOptions,
  headOf,
  problemLine,
  readAsked,
  sceneLines,
  whatThereIs,
} from '@molstar/struct-plugin/extension';
import type { Scene, ViewResult } from '@molstar/struct-plugin/mvs';

export async function describe(
  plugin: StructPlugin | undefined,
  last: ViewResult | undefined,
  isLoading: boolean,
  said?: Pick<Scene<never>, 'about' | 'beside'>,
  options?: DescribeOptions,
  /** What says a scene here: its parts, its nodes. */
  areas?: () => Promise<readonly Area[]>,
): Promise<string> {
  const asked = readAsked(options);
  if (typeof asked === 'string') return asked;
  if (asked.can !== undefined) {
    const more = (await areas?.()) ?? [];
    const head = plugin
      ? `${headOf('this view')} (\`view\`: what mount returned, or the element's own, element.molstar.app)`
      : `${headOf('this view')}; its commands are told once a scene is shown`;
    return whatThereIs(plugin, asked.can, head, { plugin: '(await view.plugin)', more });
  }
  const problems = (last?.issues ?? []).map(problemLine);
  if (!plugin) return ['Nothing is shown yet', ...problems].join('\n');
  return [...(await sceneLines(plugin, isLoading, said)), ...problems].join('\n');
}
