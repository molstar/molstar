import { mount, show, structure } from 'https://cdn.jsdelivr.net/npm/molstar@6.0.0-dev.1/build/view/molstar-view.js';

const Family = '1cb';
const members = { s: 'CRABP II', r: 'CRABP I', q: 'CRABP II with a synthetic retinoid' };
const scene = (member) => structure(Family + member, show('cartoon', 'polymer'), show('sticks', 'ligand', { carbons: 'orange' }));

const view = mount('picture', scene('s'));
for (const [member, name] of Object.entries(members)) {
  const button = document.createElement('button');
  button.textContent = name;
  button.dataset.id = Family + member;
  button.onclick = () => view.update(scene(member));
  document.getElementById('choice').append(button);
}
