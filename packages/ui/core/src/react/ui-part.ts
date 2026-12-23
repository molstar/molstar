/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */
import { sameShallow } from '@molstar/core/util/object';
import { type CSSProperties, createElement, type ReactElement, type ReactNode, useRef, useState } from 'react';
import type { Component } from '../dom/index.js';
import { render } from '../dom/render.js';
import '../styles/base.js';
import { adoptStyles, releaseStyles, type StyleRoot } from '../styles/registry.js';
import { useClasses, useCommit } from './host.js';

type Props = Readonly<Record<string, unknown>>;

/** A part's props, its content left out where React's children may give it. */
type GivenProps<P> = P extends unknown
  ? 'children' extends keyof P
    ? Omit<P, 'children'> & { readonly children?: P['children'] }
    : P
  : never;

/** React's nodes, for a part whose content may be an element. */
type PartContent<P> = 'children' extends keyof P ? (HTMLElement extends P['children'] ? ReactNode : never) : never;

export interface UiPartProps<P extends object> {
  /** A part of the library (`Slider`, `Tree<Row>`), or one of the page's own written with `@molstar/ui/dom`. */
  part: Component<P>;
  /**
   * The part's props. What changes while it is shown is given as a state (`useValueState` for a value React holds): the
   * part follows it in place. Any other value that changes renders the part again. A function may be new each render:
   * the last render's is called.
   */
  props: GivenProps<NoInfer<P>>;
  /**
   * The part's content, React's own (react §4): laid where the part puts it, with React's context, state and events; the
   * part follows its states around it.
   */
  children?: PartContent<NoInfer<P>>;
  className?: string;
  style?: CSSProperties;
}

interface Mounted {
  readonly part: unknown;
  readonly props: Props;
  dispose(): void;
}

/**
 * A part of the UI in a React tree (react §4), in a `div` of its own: rendered as the component mounts, with the UI's
 * styles adopted where it is (the document, a shadow root), and gone with it, its listeners and its use of the styles
 * too.
 */
export function UiPart<P extends object>(given: UiPartProps<P>): ReactElement {
  const { part, props, className, style } = given;
  const children = given.children as ReactNode;
  const host = useRef<HTMLDivElement>(null);
  const latest = useRef<Props>({});
  const mounted = useRef<Mounted | undefined>(undefined);
  const again = useRef({ inARow: 0, warned: false });
  const [first] = useState(className);
  useClasses(host, className);
  // The children's element is React's, and the part lays it where its content goes. Once made it is kept, children or
  // not: React would take it out of the host, where it no longer is. The children come once the part holds it, so their
  // effects, their focus and a part among them find where they lie.
  const slot = useRef<HTMLDivElement>(null);
  const [slotted, setSlotted] = useState(children !== undefined);
  if (children !== undefined && !slotted) setSlotted(true);
  const [placed, setPlaced] = useState(false);
  // Every commit: what the functions call, and whether what is mounted is still what was asked for.
  useCommit(() => {
    const next = (children === undefined ? props : { ...props, children: slot.current }) as Props;
    latest.current = next;
    const was = mounted.current;
    if (was && was.part === part && sameProps(was.props, next)) {
      again.current.inARow = 0;
      return;
    }
    if (was) {
      warnOften(again.current, was.part === part ? changedProps(was.props, next) : ['part']);
      was.dispose();
    }
    mounted.current = undefined;
    // (a part that shows no content shows none of it)
    slot.current?.remove();
    mounted.current = mount(host.current!, part as Component<any>, latest);
  });
  useCommit(
    () => () => {
      mounted.current?.dispose();
      mounted.current = undefined;
    },
    [],
  );
  useCommit(() => setPlaced(slotted), [slotted]);
  return createElement(
    'div',
    { ref: host, className: first, style },
    slotted ? createElement('div', { ref: slot, style: Contents }, placed ? children : undefined) : undefined,
  );
}

/** The children's element makes no box: they are laid out as the part's own content. */
const Contents: CSSProperties = { display: 'contents' };

function mount(host: HTMLElement, part: Component<any>, latest: { readonly current: Props }): Mounted {
  const props = latest.current;
  const given: Record<string, unknown> = {};
  for (const key of Object.keys(props)) {
    given[key] =
      typeof props[key] === 'function'
        ? (...args: unknown[]) => (latest.current[key] as ((...args: unknown[]) => unknown) | undefined)?.(...args)
        : props[key];
  }
  const root = host.getRootNode() as StyleRoot;
  adoptStyles(root);
  // As a `UiElement` (styles §9): a root of the UI unless it is in one.
  host.classList.toggle('msui-root', !host.parentElement?.closest('.msui-root'));
  let remove: () => void;
  try {
    remove = render(() => part(given), host);
  } catch (e) {
    releaseStyles(root);
    throw e;
  }
  return {
    part,
    props,
    dispose: () => {
      remove();
      releaseStyles(root);
    },
  };
}

/** The props whose value is another: two functions are the same (the last is called), inline records by their values. */
function changedProps(a: Props, b: Props): string[] {
  return [...new Set([...Object.keys(a), ...Object.keys(b)])].filter(
    (key) => !(typeof a[key] === 'function' && typeof b[key] === 'function') && !sameShallow(a[key], b[key]),
  );
}

const sameProps = (a: Props, b: Props) => changedProps(a, b).length === 0;

/** A part rendered again on commits in a row is almost surely given what is made inline: said once. */
function warnOften(again: { inARow: number; warned: boolean }, changed: readonly string[]) {
  if (++again.inARow < 3 || again.warned) return;
  again.warned = true;
  console.warn(
    `UiPart: rendered again on every render, for: ${changed.join(', ')}. Give a value that changes as a state (useValueState), and memoize what is made in the render.`,
  );
}
