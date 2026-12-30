/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/** The guide's and its app's styles. The guide follows the Storybook's theme; the app has its own look, as an app does. */
export const Styles = `
guide-slides, variants-slides, publish-slides, export-slides, needs-slides, example-page { display: block; --ink: #14212b; --dim: #55646f; --paper: #fff; --line: #d9dfe3; --lift: #f1f4f5;
  --accent: #14695f; --s: #9a4d08; --n: #14695f; --k: #6b4fa0;
  --serif: 'Iowan Old Style', 'Palatino Linotype', Palatino, Georgia, serif; --mono: ui-monospace, 'SF Mono', Menlo, Consolas, monospace; }
[data-msui-theme='dark'] :is(guide-slides, variants-slides, publish-slides, export-slides, needs-slides, example-page) { --ink: #e9eef1; --dim: #a3b1bb; --paper: #10181e; --line: #2b3942; --lift: #1a252d;
  --accent: #7fe0cf; --s: #ffc27a; --n: #7fe0cf; --k: #c3adf0; }
.gt { position: relative; height: 100vh; height: 100dvh; display: grid; grid-template-rows: minmax(0, 1fr) auto auto; overflow: hidden;
  background: var(--paper); color: var(--ink); font: 400 clamp(16px, 1.25vw, 22px)/1.5 ui-sans-serif, system-ui, sans-serif; }
.gt * { box-sizing: border-box; }
.gt h1, .gt h2, .gt h3, .gt p, .gt figure, .gt blockquote, .gt pre { margin: 0; }
.gt-stage { position: relative; min-height: 0; }
.gt-slide { position: absolute; inset: 0; display: flex; flex-direction: column; justify-content: safe center; gap: 2em; padding: 4vh 5vw; overflow: auto; }
.gt-slide > * { flex: none; }
.gt h2 { font: 600 clamp(26px, 3.4vw, 60px)/1.08 var(--serif); letter-spacing: -0.015em; text-wrap: balance; outline: none; }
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
.gt-console { font: 400 0.86em/1.6 var(--mono); background: #17120a; color: #ffd9a0; border-radius: 10px; padding: 0.9em 1.2em; max-width: 100%; }
.gt-console span { color: #b7a488; font-size: 0.85em; }
.gt-pair { display: grid; grid-template-columns: 1fr 1fr; gap: 4vw; max-width: 72em; }
.gt-pair figure { display: grid; gap: 1em; align-content: start; }
.gt-mini { display: grid; grid-template-columns: 1.5fr 1fr; height: 34vh; border-radius: 10px; overflow: hidden; font-size: 0.72em; }
.gt-mini i { background: radial-gradient(circle at 50% 50%, currentColor 0 18%, transparent 19%); opacity: 0.35; }
.gt-mini div { padding: 1em; display: flex; flex-direction: column; gap: 0.7em; overflow: hidden; }
.gt-mini-viewer { background: #1b242c; color: #8fa3b1; } .gt-mini-viewer div { background: #242f38; color: #d6dee6; }
.gt-mini-lesson { background: #fbf8f1; color: #e07a1f; border: 1px solid #e6dfcf; } .gt-mini-lesson div { color: #2b2a22; font-family: var(--serif); font-size: 1.15em; }

.gt-said { white-space: pre-wrap; max-height: 38vh; overflow: auto; }
.gt-claim { font: 600 1.3em/1.3 var(--serif); }
.gt-ways { margin: 0; padding: 0; list-style: none; counter-reset: way; display: grid; gap: 1.1em; }
.gt-ways li { counter-increment: way; display: grid; grid-template-columns: minmax(0, 1fr); gap: 0.35em; justify-items: start; padding-left: 2.2em; position: relative; }
.gt-ways li::before { content: counter(way); position: absolute; left: 0; font: 600 1.5em/1 var(--serif); color: var(--accent); }
.gt-ways h3 { margin: 0; } .gt-ways a { color: var(--ink); font-weight: 600; text-underline-offset: 3px; }
.gt-ways .gt-code { white-space: pre-wrap; } .gt-ways [hidden] { display: none; }
.gt-ways button { font: inherit; color: var(--paper); background: var(--accent); border: 0; border-radius: 999px; padding: 0.4em 1.1em; min-height: 2.4em; cursor: pointer; } .gt-ways button:disabled { opacity: 0.5; cursor: default; }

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
.gt-cover h2 { font-size: clamp(38px, 6vw, 108px); line-height: 1; }

/* a whole page of its own, in a window: as wide as on a desk, scaled to its place */
.gt-window { position: relative; height: 100%; border: 1px solid var(--line); border-radius: 12px; overflow: hidden; background: var(--lift); }
.gt-window iframe { position: absolute; inset: 0 auto auto 0; border: 0; transform-origin: 0 0; opacity: 0; } .gt-window iframe[data-shown] { opacity: 1; transition: opacity 0.2s ease-out; }
.gt-window:not(:has([data-shown]))::before { content: 'Loading the app'; position: absolute; inset: 0; display: grid; place-items: center; color: var(--dim); opacity: 0; animation: gt-late 0.3s 0.5s forwards; } @keyframes gt-late { to { opacity: 1; } }
@media (prefers-reduced-motion: reduce) { .gt-window iframe[data-shown] { transition: none; } }
.gt-window iframe { color-scheme: light; } [data-msui-theme='dark'] .gt-window iframe { color-scheme: dark; }
.gt-cover .gt-window { border: 0; border-radius: 0; background: none; } .gt-cover:has(.gt-window) .gt-stage { background: #eceff1; } [data-msui-theme='dark'] .gt-cover:has(.gt-window) .gt-stage { background: #1a222a; }
/* the exhibit is dark in both themes, its cover too */
:is(publish-slides, [data-msui-theme='dark'] publish-slides) .gt-cover:has(.gt-window) .gt-stage { background: #15090d; --ink: #fff3ee; --dim: #d3b6b0; color: var(--ink); }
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

/* the app: a lesson, with its own look */
.pa { height: 100%; display: grid; grid-template: auto minmax(0, 1fr) auto / minmax(0, 1fr) minmax(13em, 32%); background: var(--pa-bg); color: var(--pa-ink);
  --pa-bg: #fbf8f1; --pa-ink: #2b2a22; --pa-dim: #6a6654; --pa-line: #e6dfcf; --pa-hot: #1f6f78; --pa-acid: #b4560b;
  border: 1px solid var(--pa-line); border-radius: 14px; overflow: hidden; font: 400 clamp(14px, 1.05vw, 19px)/1.45 var(--serif); }
.pa.night { --pa-bg: #101a22; --pa-ink: #e8e6dc; --pa-dim: #a4b0b6; --pa-line: #263743; --pa-hot: #7fe0cf; --pa-acid: #ffb84d; }
.pa header { grid-column: 1 / -1; display: flex; flex-wrap: wrap; justify-content: space-between; gap: 0.5em 1em; padding: 0.8em 1.2em; border-bottom: 1px solid var(--pa-line); }
.pa header span { color: var(--pa-dim); }
.pa header nav { flex-basis: 100%; display: flex; flex-wrap: wrap; gap: 0.2em 0.3em; margin: 0 -0.7em -0.2em; } .pa header nav[hidden], .pa header nav [hidden], .pa-next[hidden] { display: none; }
.pa header nav button { font: inherit; color: var(--pa-dim); background: none; border: 0; border-radius: 8px; padding: 0.15em 0.7em; min-height: 2em; white-space: nowrap; cursor: pointer; }
.pa header nav i { font-style: normal; font-variant-numeric: tabular-nums; opacity: 0.75; margin-right: 0.15em; }
.pa header nav button:hover { color: var(--pa-hot); } .pa header nav [aria-current] { color: var(--pa-hot); font-weight: 600; background: color-mix(in srgb, var(--pa-hot) 14%, transparent); }
.pa-next { align-self: flex-start; flex: none; font: inherit; font-weight: 600; color: var(--pa-bg); background: var(--pa-hot); border: 0; border-radius: 999px; padding: 0.3em 1.2em; min-height: 2.2em; cursor: pointer; }
.pa-next:hover { background: color-mix(in srgb, var(--pa-hot) 85%, var(--pa-ink)); }
.pa-canvas { position: relative; min-height: 0; min-width: 0; }
.pa-canvas > div { position: absolute; inset: 0; }
.pa-back { position: absolute; right: 0.9em; bottom: 0.9em; font: inherit; font-weight: 600; color: var(--pa-ink); background: var(--pa-bg); border: 1px solid var(--pa-line); border-radius: 999px; padding: 0.3em 1.1em; min-height: 2.2em; cursor: pointer; } .pa-back[hidden] { display: none; }
.pa aside { padding: 1.2em; overflow: auto; display: flex; flex-direction: column; gap: 0.9em; border-left: 1px solid var(--pa-line); }
.pa aside h4 { margin: 0; font: 600 1.25em/1.2 var(--serif); text-wrap: balance; }
.pa aside ul { list-style: none; margin: 0 -0.6em; padding: 0; }
.pa aside li { padding: 0.45em 0.6em; border-radius: 8px; display: grid; grid-template-columns: 1fr auto; }
.pa aside li:hover, .pa aside li:focus-visible { background: color-mix(in srgb, var(--pa-hot) 14%, transparent); }
.pa aside li b { color: var(--pa-hot); } .pa aside li small { grid-column: 1 / -1; color: var(--pa-dim); font-size: 0.88em; }
.pa-note { list-style: decimal; margin: 0; padding: 0 0 0 1.3em; display: grid; gap: 0.45em; } .pa aside .pa-note li { display: list-item; padding: 0; border: 0; } .pa-note li::marker { color: var(--pa-hot); font-weight: 600; }
.pa aside p.pa-from { margin-top: auto; padding-top: 0.8em; font-size: 0.8em; line-height: 1.4; color: var(--pa-dim); }
.pa-from a { color: inherit; text-underline-offset: 2px; } .pa-from a:hover { color: var(--pa-hot); }
.pa aside p.pa-asked { align-self: flex-end; max-width: 92%; padding: 0.5em 0.8em; border-radius: 14px 14px 4px 14px; color: var(--pa-bg); background: var(--pa-ink); }
.pa-num { font-variant-numeric: tabular-nums; white-space: nowrap; }
.pa-acid { color: var(--pa-acid); font-weight: 600; }
.pa-choice { display: flex; flex-wrap: wrap; gap: 0.5em; }
.pa-choice button { font: inherit; color: var(--pa-ink); background: none; border: 1px solid var(--pa-dim); border-radius: 999px; padding: 0.3em 0.9em; min-height: 2.2em; cursor: pointer; }
.pa-choice button:hover { border-color: var(--pa-hot); color: var(--pa-hot); }
.pa-answer { min-height: 4.5em; } .pa-answer b { display: block; }
.pa-answer .right b { color: var(--pa-hot); } .pa-answer .not b { color: var(--pa-acid); }
.pa-tip { position: fixed; inset: 0 auto auto 0; z-index: 5; pointer-events: none; padding: 0.2em 0.65em; border-radius: 6px; font-size: 0.95em; white-space: nowrap; color: var(--pa-bg); background: var(--pa-ink); }
.pa-tip[hidden] { display: none; }
.pa-band { grid-column: 1 / -1; border-top: 1px solid var(--pa-line); padding: 0.5em 0.8em; --msui-bg: var(--pa-bg); --msui-fg: var(--pa-ink); --msui-accent: var(--pa-hot); }
.pa-band[hidden] { display: none; }
.gt-cover .pa { border: 0; border-radius: 0; background: none; grid-template: minmax(0, 1fr) / minmax(0, 1fr); }
.gt-cover .pa > :not(.pa-canvas) { display: none; }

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
  .gt-cols, .gt-pair, .gt-sources { grid-template-columns: minmax(0, 1fr); gap: 1.4em; } .gt-mini { height: 150px; }
  .pa { grid-template: auto minmax(0, 1fr) auto auto / minmax(0, 1fr); }
  .pa aside { border-left: 0; border-top: 1px solid var(--pa-line); max-height: 230px; } .gt-kind { display: none; } .gt-bar { justify-content: space-between; }
}
`;
