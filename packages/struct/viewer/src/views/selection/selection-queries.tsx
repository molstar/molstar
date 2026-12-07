/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Selection tab's header action (viewer › Selection, Queries): "Queries" opens the command menu on the Select group
// (`view.open-commands { group: 'select' }`), where v5's selection queries are by category with the shared Mode. In the
// start bundle with the tab's header (a label and a press; the panel's chunk loads on its own).

import { Button } from '@molstar/ui/components/button/button';
import { Icon } from '@molstar/ui/components/icon/icon';
import type { Child } from '@molstar/ui/dom';
import type { StructViewer } from '../../viewer.js';

/** The Select group's id (the plugin's `SelectionGroups`): the queries, By chain, By entity, under the shared Mode. */
export const SelectGroup = 'select';

/** "Queries": the command menu at Select (its icon the command menu's). */
export function SelectionQueriesButton(viewer: StructViewer): Child {
  return (
    <Button
      variant="ghost"
      size="xs"
      icon={<Icon name="command" />}
      title="Select by a query: the command menu at Select"
      data-selection-queries=""
      onClick={() => void viewer.run('view.open-commands', { group: SelectGroup })}
    >
      Queries
    </Button>
  );
}
