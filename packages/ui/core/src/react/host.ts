/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */
import { type RefObject, useEffect, useLayoutEffect, useRef } from 'react';

/** Before the paint in a page; on a server, where React 18 warns of a layout effect, one that never runs (react §5). */
export const useCommit: typeof useLayoutEffect = typeof document === 'undefined' ? useEffect : useLayoutEffect;

/**
 * The page's classes on a host element, written by name (react §4): the UI writes its own there (`msui-root`), which a
 * `className` that changes would take away. React is given the first render's alone (a server's markup has it).
 */
export function useClasses(ref: RefObject<HTMLElement>, className: string | undefined): void {
  const set = useRef<readonly string[]>([]);
  useCommit(() => {
    const names = className?.split(/\s+/).filter(Boolean) ?? [];
    ref.current?.classList.remove(...set.current.filter((name) => !names.includes(name)));
    ref.current?.classList.add(...names);
    set.current = names;
  }, [className]);
}
