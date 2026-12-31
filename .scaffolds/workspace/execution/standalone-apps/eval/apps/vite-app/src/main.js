import { mount, show, structure } from 'https://cdn.jsdelivr.net/npm/molstar@6.0.0-dev.1/build/view/molstar-view.js';

const scene = (surface) => structure('1tup', show('cartoon', 'polymer'), surface && show('surface', 'chain B', { opacity: 0.4 }));
const view = mount('picture', scene(false));
document.getElementById('surface').onclick = () => view.update(scene(true));
