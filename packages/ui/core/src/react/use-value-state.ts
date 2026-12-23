/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */
import { State, type ReadonlyState } from '@molstar/core/reactive';
import { useState } from 'react';
import { useCommit } from './host.js';

/**
 * A value React holds (`useState`, a prop) as a state for a part's props (react §4): the part follows it in place, where
 * a plain value that changes renders the part again. Set as the render is committed; the state is the same all along.
 */
export function useValueState<T>(value: T): ReadonlyState<T> {
  const [state] = useState(() => new State(value));
  useCommit(() => state.set(value), [state, value]);
  return state.asReadonly;
}
