/** @vitest-environment jsdom */
/** @jsxImportSource react */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { act, createContext, type ReactNode, StrictMode, useContext, useLayoutEffect, useState } from 'react';
import { createRoot, hydrateRoot, type Root } from 'react-dom/client';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { Row } from '../../components/field/row.js';
import { Slider } from '../../components/field/slider.js';
import { defineElements } from '../../dom/element.js';
import { type Child, type MaybeReactive, onCleanup } from '../../dom/index.js';
import { createElement as h } from '../../dom/render.js';
import { UiElement } from '../../elements/ui-element.js';
import { UiElementHost } from '../element-host.js';
import { UiPart } from '../ui-part.js';
import { useScopeEffect } from '../use-scope-effect.js';
import { useValueState } from '../use-value-state.js';

(globalThis as typeof globalThis & { IS_REACT_ACT_ENVIRONMENT: boolean }).IS_REACT_ACT_ENVIRONMENT = true;

let container: HTMLDivElement;
let root: Root;
beforeEach(() => {
  container = document.createElement('div');
  document.body.append(container);
  root = createRoot(container);
});
afterEach(async () => {
  await act(async () => root.unmount());
  container.remove();
});
const show = (node: ReactNode) => act(async () => root.render(node));

let made = 0;
let gone = 0;
beforeEach(() => {
  made = gone = 0;
});
interface NameProps {
  name: MaybeReactive<string>;
  labels?: Readonly<Record<string, string>>;
  list?: readonly object[];
  onPick?(name: string): void;
}
/** A part: a button that tells what it was called with. */
function Name(props: NameProps): Child {
  made++;
  onCleanup(() => gone++);
  return h('button', { onClick: () => props.onPick?.('picked'), children: props.name });
}
const button = () => container.querySelector('button')!;

const styleSheets = () => document.head.querySelectorAll('[data-msui-styles]').length;

describe('UiPart', () => {
  it('renders a part with the styles, a root of the UI, and leaves nothing', async () => {
    await show(<UiPart part={Name} props={{ name: 'one' }} className="wide" style={{ width: 10 }} />);
    const host = container.firstElementChild as HTMLElement;
    expect(host.className).toBe('wide msui-root');
    expect(host.style.width).toBe('10px');
    expect(button().textContent).toBe('one');
    expect(styleSheets()).toBe(1);
    await show(null);
    expect([made, gone, styleSheets()]).toEqual([1, 1, 0]);
  });

  it('in Strict Mode: mounted, gone and mounted again, one at a time', async () => {
    await show(
      <StrictMode>
        <UiPart part={Name} props={{ name: 'one' }} />
      </StrictMode>,
    );
    expect([made, gone, styleSheets()]).toEqual([2, 1, 1]);
    expect(container.querySelectorAll('button').length).toBe(1);
    await show(null);
    expect([gone, styleSheets()]).toEqual([2, 0]);
  });

  it("calls the last render's function and renders nothing again for it, nor for equal inline records", async () => {
    const calls: string[] = [];
    const Page = ({ n }: { n: number }) => (
      <UiPart part={Name} props={{ name: 'one', labels: { a: 'A' }, onPick: (x) => calls.push(`${x} ${n}`) }} />
    );
    await show(<Page n={1} />);
    await show(<Page n={2} />);
    await act(async () => button().click());
    expect(calls).toEqual(['picked 2']);
    expect(made).toBe(1);
  });

  it('follows a state in place; a plain value that changes renders it again', async () => {
    const name = new State('one');
    await show(<UiPart part={Name} props={{ name }} />);
    await act(async () => name.set('two'));
    expect([button().textContent, made]).toEqual(['two', 1]);
    await show(<UiPart part={Name} props={{ name: 'three' }} />);
    expect([button().textContent, made, gone]).toEqual(['three', 2, 1]);
  });

  it('a value React holds as a state: followed in place', async () => {
    let set!: (name: string) => void;
    const Page = () => {
      const [name, setName] = useState('one');
      set = setName;
      return <UiPart part={Name} props={{ name: useValueState(name) }} />;
    };
    await show(<Page />);
    await act(async () => set('two'));
    expect([button().textContent, made]).toEqual(['two', 1]);
  });

  it('warns once of a part rendered again on every render, naming what is new', async () => {
    const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
    for (let i = 0; i < 6; i++) await show(<UiPart part={Name} props={{ name: 'one', list: [{}] }} />);
    expect(warn).toHaveBeenCalledTimes(1);
    expect(warn.mock.calls[0][0]).toContain('for: list.');
  });

  it('a class that changes keeps the UI root, a part in a root is none, in a shadow root styled there', async () => {
    await show(<UiPart part={Name} props={{ name: 'one' }} className="a b" />);
    await show(<UiPart part={Name} props={{ name: 'one' }} className="b c" />);
    expect([...(container.firstElementChild as HTMLElement).classList].sort()).toEqual(['b', 'c', 'msui-root']);
    await show(
      <div className="msui-root">
        <UiPart part={Name} props={{ name: 'one' }} />
      </div>,
    );
    expect(container.querySelectorAll('.msui-root').length).toBe(1);
    const shadow = container.appendChild(document.createElement('div')).attachShadow({ mode: 'open' });
    const inner = createRoot(shadow);
    await act(async () => inner.render(<UiPart part={Name} props={{ name: 'in' }} />));
    expect(shadow.querySelector('[data-msui-styles]')).not.toBeNull();
    await act(async () => inner.unmount());
    expect(shadow.querySelector('[data-msui-styles]')).toBeNull();
  });

  it("takes a library part's props by its type", async () => {
    await show(<UiPart part={Slider} props={{ value: 2, min: 0, max: 4, onChange: (v) => v.toFixed() }} />);
    expect(container.querySelector<HTMLInputElement>('input[type="range"]')!.value).toBe('2');
    // @ts-expect-error a slider has bounds
    const wrong = <UiPart part={Slider} props={{ value: 2, onChange: () => {} }} />;
    expect(wrong).toBeTruthy();
  });

  it("a server's markup is the host alone, and the page takes it", async () => {
    const at = document.createElement('div');
    at.innerHTML = '<div class="wide"></div>';
    document.body.append(at);
    const error = vi.spyOn(console, 'error').mockImplementation(() => {});
    let page!: Root;
    await act(async () => {
      page = hydrateRoot(at, <UiPart part={Name} props={{ name: 'one' }} className="wide" />);
    });
    expect(at.querySelector('button')!.textContent).toBe('one');
    expect(error).not.toHaveBeenCalled();
    await act(async () => page.unmount());
    at.remove();
  });
});

/** A part with content: under a heading that follows a state. */
function Framed(props: { title: MaybeReactive<string>; color?: string; children?: Child }): Child {
  made++;
  onCleanup(() => gone++);
  return h('section', {
    'data-color': props.color,
    children: [h('h2', { children: props.title }), h('p', { children: props.children })],
  });
}

describe("a part's React children", () => {
  const Tone = createContext('none');
  const inP = () => container.querySelector('section > p')!;

  it('are where the part puts them, with their context, state and events, while it follows its states', async () => {
    const title = new State('one');
    const clicks: string[] = [];
    const Count = () => {
      const [n, setN] = useState(0);
      return <button onClick={() => setN(n + 1)}>{`${useContext(Tone)} ${n}`}</button>;
    };
    const page = (tone: string) => (
      <StrictMode>
        <Tone.Provider value={tone}>
          <div onClick={() => clicks.push('page')}>
            <UiPart part={Framed} props={{ title }}>
              <Count />
              text
            </UiPart>
          </div>
        </Tone.Provider>
      </StrictMode>
    );
    await show(page('warm'));
    expect(inP().textContent).toBe('warm 0text');
    const el = button();
    await act(async () => el.click());
    await act(async () => title.set('two'));
    await show(page('cold'));
    expect(container.querySelector('h2')!.textContent).toBe('two');
    expect(inP().textContent).toBe('cold 1text');
    expect(button()).toBe(el);
    // React's own bubbling, through the part
    expect(clicks).toEqual(['page']);
    expect(made - gone).toBe(1);
    await show(null);
    expect([made - gone, container.innerHTML]).toEqual([0, '']);
  });

  it('keep their state as the part is rendered again; come and go with a condition', async () => {
    const page = (color: string, children?: ReactNode) => (
      <UiPart part={Framed} props={{ title: 'one', color }}>
        {children}
      </UiPart>
    );
    await show(page('red', <input />));
    const input = container.querySelector('input')!;
    await show(page('blue', <input />));
    expect(container.querySelector('section')!.dataset.color).toBe('blue');
    expect(inP().querySelector('input')).toBe(input);
    expect(made).toBe(2);
    await show(page('blue', false));
    expect(inP().textContent).toBe('');
    await show(page('blue'));
    await show(page('blue', 'again'));
    expect(inP().textContent).toBe('again');
    expect(container.querySelectorAll('section').length).toBe(1);
  });

  it('are laid out in the part when their effects run, a part among them no root of its own', async () => {
    const at: (string | undefined)[] = [];
    const Seen = () => {
      const [el, setEl] = useState<HTMLElement | null>(null);
      useLayoutEffect(() => void (el && at.push(el.closest('section') ? 'in' : 'out')), [el]);
      return <i ref={setEl} />;
    };
    await show(
      <UiPart part={Framed} props={{ title: 'one' }}>
        <Seen />
        <input autoFocus />
        <UiPart part={Name} props={{ name: 'inner' }} />
      </UiPart>,
    );
    expect(at).toEqual(['in']);
    expect(document.activeElement).toBe(container.querySelector('input'));
    expect(inP().querySelector('button')!.textContent).toBe('inner');
    expect(container.querySelectorAll('.msui-root').length).toBe(1);
    await show(null);
    expect([made - gone, styleSheets()]).toEqual([0, 0]);
  });

  it("are typed by the part: content it needs may be React's, a part without any takes none", async () => {
    await show(
      <UiPart part={Row} props={{ head: 'Name' }}>
        <input />
      </UiPart>,
    );
    expect(container.querySelector('input')).not.toBeNull();
    // @ts-expect-error a slider has no content
    const wrong = <UiPart part={Slider} props={{ value: 2, min: 0, max: 4, onChange: () => {} }} children="text" />;
    expect(wrong).toBeTruthy();
  });
});

describe('useScopeEffect', () => {
  it('runs what needs a scope, and lets go of it and of what it returned', async () => {
    const said: string[] = [];
    const Page = ({ n }: { n: number }) => {
      useScopeEffect(() => {
        onCleanup(() => said.push(`scope ${n}`));
        return () => said.push(`own ${n}`);
      }, [n]);
      return null;
    };
    await show(<Page n={1} />);
    await show(<Page n={1} />);
    expect(said).toEqual([]);
    await show(<Page n={2} />);
    expect(said).toEqual(['own 1', 'scope 1']);
  });
});

class Card extends UiElement<string> {
  static readonly tag = 'msui-test-react-card';
  protected render(model: string): Child {
    return model;
  }
}
defineElements([Card]);

describe('UiElementHost', () => {
  it('sets a class, and one that changes keeps the UI root', async () => {
    await show(<UiElementHost tag="msui-test-react-card" properties={{ model: 'a' }} className="one" />);
    const el = container.querySelector('msui-test-react-card')!;
    expect([...el.classList].sort()).toEqual(['msui-root', 'one']);
    await show(<UiElementHost tag="msui-test-react-card" properties={{ model: 'a' }} className="two" />);
    expect([...el.classList].sort()).toEqual(['msui-root', 'two']);
  });
});
