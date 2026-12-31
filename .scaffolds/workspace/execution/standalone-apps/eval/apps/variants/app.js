import { focus, mount, show, structure } from 'https://cdn.jsdelivr.net/npm/molstar@6.0.0-dev.1/build/view/molstar-view.js';

const variants = await (await fetch('./variants.json')).json();
const near = document.getElementById('near');
let picked = variants[0];

const scene = () => {
  const one = { chain: 'B', residue: picked.residue };
  return structure(
    '1tup',
    show('cartoon', 'polymer'),
    show('sticks', { around: one, radius: Number(near.value) }),
    show('sticks', one, { carbons: 'orange' }),
    focus(one, { radius: 0 }),
  );
};
const view = mount('picture', scene());

function render() {
  document.getElementById('said').textContent = `${near.value} Å`;
  document.getElementById('table').innerHTML = variants
    .map((v) => `<tr class="${v === picked ? 'picked' : ''}"><td>${v.name}</td><td>${v.effect}</td></tr>`)
    .join('');
}
document.getElementById('table').onclick = (e) => {
  const row = e.target.closest('tr');
  if (!row) return;
  picked = variants[row.rowIndex];
  render();
  view.update(scene());
};
near.oninput = () => {
  render();
  view.update(scene());
};
render();
