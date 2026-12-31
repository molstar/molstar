/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/** The guide's and its app's styles. The guide follows the Storybook's theme; the app has its own look, as an app does. */
export const Styles = `
lesson-slides, talk-slides, variants-slides, publish-slides, export-slides, needs-slides, own-data-slides, antibody-slides, viewer-slides, example-page { display: block; --ink: #14212b; --dim: #55646f; --paper: #fff; --line: #d9dfe3; --lift: #f1f4f5;
  --accent: #14695f; --s: #9a4d08; --n: #14695f; --k: #6b4fa0;
  --serif: 'Iowan Old Style', 'Palatino Linotype', Palatino, Georgia, serif; --mono: ui-monospace, 'SF Mono', Menlo, Consolas, monospace; }
[data-msui-theme='dark'] :is(lesson-slides, talk-slides, variants-slides, publish-slides, export-slides, needs-slides, own-data-slides, antibody-slides, viewer-slides, example-page) { --ink: #e9eef1; --dim: #a3b1bb; --paper: #10181e; --line: #2b3942; --lift: #1a252d;
  --accent: #7fe0cf; --s: #ffc27a; --n: #7fe0cf; --k: #c3adf0; }
.gt { position: relative; height: 100vh; height: 100dvh; display: grid; grid-template-rows: minmax(0, 1fr) auto auto; overflow: hidden;
  background: var(--paper); color: var(--ink); font: 400 clamp(16px, 1.25vw, 22px)/1.5 ui-sans-serif, system-ui, sans-serif; }
.gt * { box-sizing: border-box; }
.gt h1, .gt h2, .gt h3, .gt p, .gt figure, .gt blockquote, .gt pre { margin: 0; }
.gt-stage { position: relative; min-height: 0; }
.gt-slide { position: absolute; inset: 0; display: flex; flex-direction: column; justify-content: safe center; gap: 2em; padding: 4vh 5vw; overflow: auto; }
.gt-slide > * { flex: none; }
.gt-slide h2 { font: 600 clamp(26px, 3.4vw, 60px)/1.08 var(--serif); letter-spacing: -0.015em; text-wrap: balance; outline: none; }
.gt h3 { font: 600 1.2em/1.25 var(--serif); margin-bottom: 0.4em; }
.gt code { font-family: var(--mono); font-size: 0.9em; }
.gt-lead { font-size: 1.25em; color: var(--dim); max-width: 44ch; text-wrap: pretty; } .gt-cover .gt-lead { max-width: 32ch; text-wrap: balance; }
.gt-text .gt-slide { font-size: 1.22em; } .gt-text .gt-slide h2 { margin-bottom: 0.25em; }
.gt-stack { display: flex; flex-direction: column; gap: 1.5em; max-width: 72em; align-items: flex-start; }
.gt-stack > .gt-cols { width: 100%; }
.gt-cols { display: grid; grid-template-columns: repeat(3, minmax(0, 1fr)); gap: 3vw; max-width: 72em; }
.gt-cols p { max-width: 34ch; text-wrap: pretty; }
.gt-code { font: 400 0.86em/1.55 var(--mono); background: var(--lift); padding: 1em 1.2em; border-radius: 10px; white-space: pre-wrap; overflow-wrap: anywhere; max-width: 100%; tab-size: 2; }
.gt-code code { font-size: 1em; }
.gt-code .c { color: var(--dim); } .gt-code .s { color: var(--s); } .gt-code .n { color: var(--n); font-weight: 600; } .gt-code .k { color: var(--k); }
.gt-prompt { background: var(--ink); color: var(--paper); border-radius: 18px 18px 18px 4px; padding: 0.9em 1.1em; font: 400 1.05em/1.4 var(--serif); text-wrap: pretty; }
.gt-list { list-style: disc; margin: 0; padding: 0 0 0 1.1em; display: grid; gap: 0.35em; } .gt-list li::marker { color: var(--dim); }
.gt-who { display: block; font: 500 0.72em/1.4 ui-sans-serif, system-ui, sans-serif; opacity: 0.75; margin-bottom: 0.2em; }
.gt-sources { display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: 1.1em 4vw; margin: 0; padding: 0; list-style: none; max-width: 78em; font-size: 0.82em; }
.gt-sources a { color: var(--ink); font-weight: 600; text-underline-offset: 3px; } .gt-sources small { display: block; font-size: 0.88em; color: var(--dim); }


/* where the app is */
.gt-side .gt-slide { right: 58%; padding-right: 2.5vw; gap: 1.1em; }
.gt-side .gt-slide h2 { font-size: clamp(24px, 2.6vw, 46px); }
.gt-side .gt-code { font-size: 0.78em; align-self: stretch; }
.gt-app { position: absolute; inset: 0; }
.gt-side .gt-app { left: 42%; padding: 3vh 2.5vw 3vh 0; }
.gt-whole .gt-app { padding: calc(4vh + 5.2em) 5vw 2vh; }
.gt-whole .gt-slide { bottom: auto; flex-direction: row; justify-content: space-between; align-items: baseline; padding-bottom: 0; }
.gt-whole .gt-slide h2 { font-size: clamp(24px, 2.6vw, 46px); }
.gt-text .gt-app { visibility: hidden; }
.gt-cover .gt-app { left: 38%; }
.gt-cover .gt-slide { right: 45%; z-index: 1; pointer-events: none; }
.gt-cover .gt-slide h2 { font-size: clamp(38px, 6vw, 108px); line-height: 1; }

/* a whole page of its own, in a window: as wide as on a desk, scaled to its place */
.gt-window { position: relative; height: 100%; border: 1px solid var(--line); border-radius: 12px; overflow: hidden; background: var(--lift); }
.gt-window iframe { position: absolute; inset: 0 auto auto 0; border: 0; transform-origin: 0 0; opacity: 0; } .gt-window iframe[data-shown] { opacity: 1; transition: opacity 0.2s ease-out; }
.gt-window:not(:has([data-shown]))::before { content: 'Loading the app'; position: absolute; inset: 0; display: grid; place-items: center; color: var(--dim); opacity: 0; animation: gt-late 0.3s 0.5s forwards; } @keyframes gt-late { to { opacity: 1; } }
@media (prefers-reduced-motion: reduce) { .gt-window iframe[data-shown] { transition: none; } }
.gt-window iframe { color-scheme: light; } [data-msui-theme='dark'] .gt-window iframe { color-scheme: dark; }
.gt-cover .gt-window { border: 0; border-radius: 0; background: none; } .gt-cover:has(.gt-window) .gt-stage { background: #eceff1; } [data-msui-theme='dark'] .gt-cover:has(.gt-window) .gt-stage { background: #1a222a; }
/* the exhibit is dark, the talk light and the lesson on paper in both themes, their covers too */
:is(talk-slides, [data-msui-theme='dark'] talk-slides) .gt-cover:has(.gt-window) .gt-stage { background: #f6f7fb; --ink: #17203a; --dim: #5a6480; color: var(--ink); }
:is(publish-slides, [data-msui-theme='dark'] publish-slides) .gt-cover:has(.gt-window) .gt-stage { background: #15090d; --ink: #fff3ee; --dim: #d3b6b0; color: var(--ink); }
:is(lesson-slides, [data-msui-theme='dark'] lesson-slides) .gt-cover:has(.gt-window) .gt-stage { background: #fbf8f1; --ink: #2b2a22; --dim: #68644f; color: var(--ink); }
.gt-output { font: 400 0.76em/1.55 var(--mono); background: #131a20; color: #dbe4ea; border-radius: 10px; padding: 1em 1.2em; margin: 0; white-space: pre-wrap; overflow-wrap: anywhere; max-width: 100%; align-self: stretch; }
.gt-output b { color: #7fe0cf; font-weight: 500; }
.gt-table { border-collapse: collapse; width: 100%; max-width: 72em; font-size: 0.86em; } .gt-table th, .gt-table td { text-align: left; vertical-align: top; padding: 0.6em 1.6em 0.6em 0; border-bottom: 1px solid var(--line); text-wrap: pretty; }
.gt-table thead th { color: var(--dim); font-weight: 500; font-size: 0.88em; } .gt-table tbody th { font-weight: 600; } .gt-table a { color: var(--ink); text-underline-offset: 3px; }
.gt-files { font: 400 0.86em/1.7 var(--mono); list-style: none; margin: 0; padding: 0; display: grid; grid-template-columns: max-content minmax(0, 1fr); gap: 0 1.6em; } .gt-files li { display: contents; } .gt-files span { color: var(--dim); font-family: ui-sans-serif, system-ui, sans-serif; }
.gt-files .gt-in { padding-left: 1.4em; }
.gt-steps { list-style: decimal; margin: 0; padding: 0 0 0 1.4em; display: grid; gap: 0.7em; max-width: 60ch; } .gt-steps li::marker { color: var(--accent); font-weight: 600; }
.gt-download { display: inline-block; color: var(--paper); background: var(--accent); border-radius: 999px; padding: 0.45em 1.3em; text-decoration: none; font-weight: 600; } .gt-download:hover { background: color-mix(in srgb, var(--accent) 85%, var(--ink)); }
.gt-actions { display: flex; flex-wrap: wrap; align-items: center; gap: 0.6em 1.2em; }
.gt a:not(.gt-download) { color: inherit; text-underline-offset: 3px; }


/* the guide's own row */
.gt-bar { display: flex; align-items: center; gap: 1em; padding: 0.5em 5vw; font-size: 14px; color: var(--dim); border-top: 1px solid var(--line); }
.gt-bar button { font: inherit; color: var(--ink); background: none; border: 0; border-radius: 8px; min-width: 36px; height: 36px; padding: 0 0.7em; cursor: pointer; }
.gt-bar button:hover { background: var(--lift); } .gt-bar button:disabled { opacity: 0.35; cursor: default; background: none; }
.gt-bar button[aria-pressed='true'] { background: var(--lift); color: var(--accent); }
.gt-count { font-variant-numeric: tabular-nums; white-space: nowrap; } .gt-kind { flex: 1; min-width: 0; }
.gt-notes { padding: 0.8em 5vw; background: var(--lift); font-size: 16px; line-height: 1.5; } .gt-notes p { max-width: 90ch; } .gt-notes[hidden] { display: none; }
.gt :focus-visible { outline: 2px solid var(--accent); outline-offset: 2px; } .gt h2:focus-visible { outline: none; }
@media (max-width: 820px) {
  .gt-stage { overflow: auto; display: flex; flex-direction: column; }
  .gt-stage > .gt-slide, .gt-stage > .gt-app { position: relative; inset: auto; left: 0; right: 0; flex: none; padding: 5vw; overflow: visible; }
  .gt-text .gt-slide { min-height: 100%; } .gt-text .gt-app { position: absolute; inset: 0; }
  .gt-side .gt-app, .gt-whole .gt-app { height: 560px; padding-top: 0; }
  .gt-whole .gt-slide { flex-direction: column; } .gt-cover .gt-app { height: 60vh; padding: 0; }
  .gt-table thead { display: none; } .gt-table :is(tbody, tr, th, td) { display: block; } .gt-table :is(tbody th, td) { border: 0; padding: 0; } .gt-table tr { padding: 0.8em 0; border-bottom: 1px solid var(--line); } .gt-table td { color: var(--dim); } .gt-table td[data-says]::before { content: attr(data-says) ' '; } .gt-files { grid-template-columns: minmax(0, 1fr); } .gt-files span { padding: 0 0 0.5em 1.4em; }
  .gt-cols, .gt-sources { grid-template-columns: minmax(0, 1fr); gap: 1.4em; }
  .gt-kind { display: none; } .gt-bar { justify-content: space-between; }
}
`;
