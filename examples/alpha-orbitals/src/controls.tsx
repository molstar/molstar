/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createRoot } from 'react-dom/client';
import { AlphaOrbitalsExample } from '@molstar/alpha-orbitals-example';
import { ParameterControls } from '@molstar/plugin-ui-v5/controls/parameters';
import { useBehavior } from '@molstar/plugin-ui-v5/hooks/use-behavior';
import { PluginContextContainer } from '@molstar/plugin-ui-v5/plugin';

export function mountControls(orbitals: AlphaOrbitalsExample, parent: Element) {
  createRoot(parent).render(
    <PluginContextContainer plugin={orbitals.plugin}>
      <Controls orbitals={orbitals} />
    </PluginContextContainer>,
  );
}

function Controls({ orbitals }: { orbitals: AlphaOrbitalsExample }) {
  const params = useBehavior(orbitals.params);
  const values = useBehavior(orbitals.state);

  return (
    <ParameterControls params={params as any} values={values} onChangeValues={(vs: any) => orbitals.state.next(vs)} />
  );
}
