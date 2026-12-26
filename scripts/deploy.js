/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { execFileSync } from 'node:child_process';
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { simpleGit } from 'simple-git';
import fsExtra from 'fs-extra';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const VERSION = JSON.parse(fs.readFileSync(path.join(root, 'version.json'), 'utf8')).version;
const storiesVersionSource = fs.readFileSync(path.join(root, 'apps/mvs-stories/src/version.ts'), 'utf8');
const storiesVersion = storiesVersionSource.match(/export\s+const\s+VERSION\s*=\s*([^;\n]+)/u)?.[1]?.trim();
if (!storiesVersion) throw new Error('Unable to read MVS Stories VERSION from apps/mvs-stories/src/version.ts');
const MVS_STORIES_VERSION = storiesVersion.replace(/^['"]|['"]$/gu, '');

const remoteUrl = 'https://github.com/molstar/molstar.github.io.git';
const dataDir = path.join(root, 'data');
const deployDir = path.join(root, 'deploy');
/** What is prepared: `--out` puts it elsewhere. */
let localPath = path.join(deployDir, 'data');
const repositoryPath = path.join(deployDir, 'molstar.github.io');
const buildPaths = {
  viewer: path.join(root, 'distributions/molstar/build/viewer'),
  structViewer: path.join(root, 'apps/struct-viewer/build'),
  stories: path.join(root, 'distributions/molstar/build/mvs-stories'),
  storiesViewer: path.join(root, 'apps/stories-viewer/build'),
  mesoscale: path.join(root, 'apps/mesoscale-explorer/build'),
  storybook: path.join(root, 'storybook'),
  example: (name) => path.join(root, 'examples', name, 'build'),
};

/**
 * Where each app goes in the deploy (under deploy/data, and so on molstar.org): `--<app>-prefix <folder>` moves one
 * (`--struct-prefix struct-preview`). An app's pages and chunks address each other relatively, so any folder serves it.
 */
const prefixes = {
  viewer: 'viewer',
  struct: 'struct-viewer/beta',
  storybook: 'ui-storybook',
  mesoscale: 'me/viewer',
  stories: `stories-viewer/v${MVS_STORIES_VERSION}`,
  // the stories viewer on Struct* (`apps/stories-viewer`), beside the first: pages out there name `v1/` and stay on it
  'stories-v2': 'stories-viewer/v2',
  demos: 'demos',
};

const analyticsTag = /<!-- __MOLSTAR_ANALYTICS__ -->/g;
const analyticsCode = `<!-- Cloudflare Web Analytics --><script defer src='https://static.cloudflareinsights.com/beacon.min.js' data-cf-beacon='{"token": "c414cbae2d284ea995171a81e4a3e721"}'></script><!-- End Cloudflare Web Analytics --><iframe src="https://web3dsurvey.com/collector-iframe.html" style="width: 1px; height: 1px;"></iframe>`;
/** The same once the app is up (its page's `ready` event, sent also where it could not start): nothing of it beside the start. */
const lateAnalyticsCode = (ready) =>
  `<script>document.addEventListener('${ready}', function () { document.body.insertAdjacentHTML('beforeend', '<iframe src="https://web3dsurvey.com/collector-iframe.html" style="width: 1px; height: 1px;"></iframe>'); var s = document.createElement('script'); s.src = 'https://static.cloudflareinsights.com/beacon.min.js'; s.setAttribute('data-cf-beacon', '{"token": "c414cbae2d284ea995171a81e4a3e721"}'); document.body.appendChild(s); }, { once: true });</script>`;
const manifestTag = /<!-- __MOLSTAR_MANIFEST__ -->/g;
const manifestCode = `<link rel="manifest" href="./manifest.webmanifest">`;
const pwaTag = /<!-- __MOLSTAR_PWA__ -->/g;
const pwaCode = `<script src='./pwa.js'></script>`;

function replaceFile(filePath, pattern, replacement) {
  const data = fs.readFileSync(filePath, 'utf8');
  fs.writeFileSync(filePath, data.replace(pattern, replacement), 'utf8');
}
const addAnalytics = (filePath) => replaceFile(filePath, analyticsTag, analyticsCode);
const addManifest = (filePath) => replaceFile(filePath, manifestTag, manifestCode);
const addPwa = (filePath) => replaceFile(filePath, pwaTag, pwaCode);
const addVersion = (filePath) => replaceFile(filePath, '__MOLSTAR_VERSION__', VERSION);

function copyViewer() {
  console.log('\n### copy viewer files');
  const viewerDeployPath = path.join(localPath, prefixes.viewer);
  fsExtra.copySync(buildPaths.viewer, viewerDeployPath, { overwrite: true });
  addAnalytics(path.join(viewerDeployPath, 'index.html'));
  addManifest(path.join(viewerDeployPath, 'index.html'));
  addPwa(path.join(viewerDeployPath, 'index.html'));

  fsExtra.copySync(path.join(dataDir, 'pwa'), viewerDeployPath, { overwrite: true });
  addVersion(path.join(viewerDeployPath, 'sw.js'));
}
/** The Struct* viewer (v6): its page at `struct-viewer/beta/` while in beta (`--struct-prefix`); the app and its single-file build. */
function copyStructViewer() {
  console.log(`\n### copy Struct* viewer files (${prefixes.struct}/)`);
  const target = path.join(localPath, prefixes.struct);
  fsExtra.copySync(buildPaths.structViewer, target, { overwrite: true });
  replaceFile(path.join(target, 'index.html'), analyticsTag, lateAnalyticsCode('struct-viewer:ready'));
}

/** The UI Storybook (`storybook/`), its static build at `ui-storybook/` (`--storybook-prefix`); its paths are relative. */
function buildStorybook() {
  console.log(`\n### build UI Storybook (${prefixes.storybook}/)`);
  const target = path.join(localPath, prefixes.storybook);
  execFileSync('pnpm', ['exec', 'storybook', 'build', '--output-dir', target, '--quiet'], {
    cwd: buildPaths.storybook,
    stdio: 'inherit',
  });
}

function copyMesoscale() {
  console.log('\n### copy mesoscale explorer files');
  const target = path.join(localPath, prefixes.mesoscale);
  fsExtra.copySync(buildPaths.mesoscale, target, { overwrite: true });
  addAnalytics(path.join(target, 'index.html'));
}
function copyMVSStories() {
  console.log('\n### copy MVS stories files');
  const target = path.join(localPath, prefixes.stories);
  fsExtra.copySync(buildPaths.stories, target, { overwrite: true });
  addAnalytics(path.join(target, 'index.html'));
}
/** The stories viewer on Struct* at `stories-viewer/v2/` (`--stories-v2-prefix`), beside the first, which is untouched. */
function copyStoriesViewer() {
  console.log(`\n### copy stories viewer files (${prefixes['stories-v2']}/)`);
  const target = path.join(localPath, prefixes['stories-v2']);
  fsExtra.copySync(buildPaths.storiesViewer, target, { overwrite: true });
  replaceFile(path.join(target, 'index.html'), analyticsTag, lateAnalyticsCode('stories-viewer:ready'));
}
function copyDemo(name) {
  console.log('\n### copy demo files for', name);
  const target = path.join(localPath, prefixes.demos, name);
  fsExtra.copySync(buildPaths.example(name), target, { overwrite: true });
  addAnalytics(path.join(target, 'index.html'));
}
/** Each app's part of the deploy, by its prefix's name. */
const parts = {
  viewer: copyViewer,
  struct: copyStructViewer,
  mesoscale: copyMesoscale,
  stories: copyMVSStories,
  'stories-v2': copyStoriesViewer,
  demos: () => ['lighting', 'alpha-orbitals', 'mvs-stories'].forEach(copyDemo),
  storybook: buildStorybook,
};
function copyFiles(only) {
  console.log('\n### copy apps and demos');
  for (const [name, copy] of Object.entries(parts)) if (!isHeld(name) && (!only || only.includes(name))) copy();
}
/** Not published until its author says so: on the site only with its flag, always in a folder that is not pushed. */
const heldParts = { 'stories-v2': '--stories-v2' };
const isHeld = (name) => name in heldParts && !args.has('--local') && !args.has(heldParts[name]);
/** What an earlier `--local` left in deploy/data of a held part is not pushed either. */
function isPushed(file) {
  const folder = path.relative(localPath, file).split(path.sep).join('/');
  return !Object.keys(heldParts).some(
    (name) => isHeld(name) && (folder === prefixes[name] || folder.startsWith(`${prefixes[name]}/`)),
  );
}
function copyToRepository() {
  console.log('\n### copy repository files');
  // Over what is there, the old chunks (`chunks/x-<hash>.js`) kept on purpose: a page opened before the deploy asks for
  // its lazy ones after it (viewer › The app › The start)
  fsExtra.copySync(localPath, repositoryPath, { overwrite: true, filter: isPushed });
}
function log(command, stdout, stderr) {
  if (!command) return;
  console.log('\n###', command);
  stdout.pipe(process.stdout);
  stderr.pipe(process.stderr);
}

async function syncRepository() {
  const exists = fs.existsSync(path.join(repositoryPath, '.git'));
  const git = exists ? simpleGit(repositoryPath) : simpleGit();
  git.outputHandler(log);
  if (!exists) {
    console.log('\n### clone repository');
    await git.clone(remoteUrl, repositoryPath);
  }
  const repoGit = simpleGit(repositoryPath).outputHandler(log);
  await repoGit.fetch(['--all']);
  if (exists) {
    console.log('\n### update repository');
    await repoGit.reset(['--hard', 'origin/master']);
  }
  copyToRepository();
  console.log('\n### commit changes');
  await repoGit.add(['-A']);
  await repoGit.commit(
    `Updated Apps and Demos\n- Mol* version: ${VERSION}\n- MVS Stories version: ${MVS_STORIES_VERSION}${isHeld('stories-v2') ? '' : `\n- Stories viewer on Struct*: ${prefixes['stories-v2']}/`}`,
  );
  await repoGit.push();
}

const usage = [
  'Usage: node scripts/deploy.js [--local | --dry-run] [--<app>-prefix <folder> ...]',
  '  --local    prepare deploy/data only (serve it to check: npx http-server deploy/data)',
  `  --dry-run  prepare deploy/data and print what would be pushed to ${remoteUrl}`,
  `  (none)     prepare deploy/data, commit it into deploy/molstar.github.io and push it`,
  "  --stories-v2  publish the stories viewer on Struct* too (without it, it is in --local's folder only)",
  '  --out <folder>  prepare that folder instead of deploy/data, never pushed',
  `  --only <app,...>  with --out: these alone (${Object.keys(parts).join(', ')})`,
  '  --<app>-prefix <folder>  where an app goes (relative, no ..): ' +
    Object.entries(prefixes)
      .map(([app, folder]) => `${app} (${folder})`)
      .join(', '),
  '             e.g. pnpm deploy:local -- --struct-prefix struct-preview',
].join('\n');

const flags = new Set();
let out;
let only;
const argv = process.argv.slice(2);
for (let i = 0; i < argv.length; i++) {
  const arg = argv[i];
  const prefix = /^--([a-z][a-z0-9-]*)-prefix(?:=(.*))?$/.exec(arg);
  if (prefix) {
    const app = prefix[1];
    if (!(app in prefixes)) throw new Error(`Unknown app in ${arg}: one of ${Object.keys(prefixes).join(', ')}`);
    const value = prefix[2] ?? argv[++i];
    const folder = value?.replace(/^\/+|\/+$/g, '');
    if (!folder || folder.split('/').some((part) => !part || part === '.' || part === '..')) {
      throw new Error(`${arg} needs a relative folder without . or .. (got ${JSON.stringify(value)})`);
    }
    prefixes[app] = folder;
  } else if (arg === '--out' || arg === '--only') {
    const value = argv[++i];
    if (!value || value.startsWith('--')) throw new Error(`${arg} needs a value\n${usage}`);
    if (arg === '--out') out = value;
    else only = value.split(',');
  } else if (arg !== '--') flags.add(arg); // (pnpm hands its own `--` on)
}
if (flags.has('--help') || flags.has('-h')) {
  console.log(usage);
  process.exit(0);
}
const unknown = [...flags].filter((arg) => arg !== '--local' && arg !== '--dry-run' && arg !== '--stories-v2');
if (unknown.length) throw new Error(`Unknown deploy option(s): ${unknown.join(', ')}\n${usage}`);
const args = flags;
// (part of the site, pushed, would take what an earlier run left in deploy/data with it)
if (only && !out) throw new Error('--only goes with --out');
const noPart = only?.filter((name) => !(name in parts)) ?? [];
if (noPart.length) throw new Error(`Unknown app(s) in --only: ${noPart.join(', ')}`);
const places = Object.values(prefixes);
const twice = places.find((place, i) => places.indexOf(place) !== i);
if (twice !== undefined) throw new Error(`Two apps go to ${twice}/: give one another prefix`);
if (out) {
  localPath = path.resolve(out);
  args.add('--local');
}
fs.mkdirSync(localPath, { recursive: true });
copyFiles(only);
if (args.has('--local')) process.exit(0);
if (args.has('--dry-run')) {
  console.log(`\n### dry run: would sync ${path.relative(root, localPath)} into ${remoteUrl} (master) and push`);
  for (const entry of fs.readdirSync(localPath).sort()) console.log(`  ${entry}/`);
  for (const name in heldParts)
    if (isHeld(name)) console.log(`  (not ${prefixes[name]}/: ${heldParts[name]} publishes it)`);
  process.exit(0);
}
fs.mkdirSync(repositoryPath, { recursive: true });
await syncRepository();
