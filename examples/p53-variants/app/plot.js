// The plot: how far a position is from the DNA, against how many amino acids were seen there. SVG, drawn to its width.

const Svg = 'http://www.w3.org/2000/svg';
const Height = 220;
const Edge = { left: 26, right: 12, top: 10, bottom: 36 };

function add(parent, name, attributes, text) {
  const element = document.createElementNS(Svg, name);
  for (const [k, v] of Object.entries(attributes)) element.setAttribute(k, v);
  if (text !== undefined) element.textContent = text;
  parent.append(element);
  return element;
}

export function drawPlot(host, positions, { select, point, nameOf }) {
  const svg = add(host, 'svg', {
    role: 'img',
    'aria-label': 'Distance to the DNA against changes; the table has the same',
  });
  const tip = document.createElement('div');
  tip.className = 'tip';
  tip.hidden = true;
  host.append(tip);
  const farthest = Math.ceil(Math.max(...positions.map((p) => p.dna)) / 10) * 10;
  const most = Math.max(...positions.map((p) => p.seen.length));
  let shown = new Set(positions);
  let selected;
  let places = [];

  function draw() {
    const width = host.clientWidth;
    if (!width) return;
    const x = (d) => Edge.left + (d / farthest) * (width - Edge.left - Edge.right);
    const y = (n) => Height - Edge.bottom - (n / most) * (Height - Edge.top - Edge.bottom);
    svg.replaceChildren();
    svg.setAttribute('viewBox', `0 0 ${width} ${Height}`);
    for (let n = 0; n <= most; n += 5) {
      add(svg, 'line', { class: 'grid', x1: Edge.left, x2: width - Edge.right, y1: y(n), y2: y(n) });
      add(svg, 'text', { x: Edge.left - 8, y: y(n) + 4, 'text-anchor': 'end' }, n);
    }
    for (let d = 0; d <= farthest; d += 10) {
      add(svg, 'text', { x: x(d), y: Height - Edge.bottom + 18, 'text-anchor': 'middle' }, d);
    }
    add(svg, 'text', { x: width - Edge.right, y: Height - 2, 'text-anchor': 'end' }, 'Å from the DNA');
    places = positions.map((p) => ({ p, x: x(p.dna), y: y(p.seen.length) }));
    // what is filtered out first, then what is shown, the selected one last
    const rank = ({ p }) => (p === selected ? 2 : shown.has(p) ? 1 : 0);
    for (const at of [...places].sort((a, b) => rank(a) - rank(b))) {
      const kind = !shown.has(at.p) ? 'out' : at.p.families ? 'families' : 'others';
      add(svg, 'circle', {
        class: `${kind}${at.p === selected ? ' selected' : ''}`,
        cx: at.x,
        cy: at.y,
        r: at.p === selected ? 7 : 4.5,
      });
    }
    const at = selected && places.find((o) => o.p === selected);
    if (at) {
      const isLeft = at.x > width - 90;
      add(
        svg,
        'text',
        { class: 'name', x: at.x + (isLeft ? -12 : 12), y: at.y + 4, 'text-anchor': isLeft ? 'end' : 'start' },
        nameOf(selected),
      );
    }
  }

  /** The nearest dot that is not filtered out: a dot is smaller than a finger. */
  function under(e) {
    const box = svg.getBoundingClientRect();
    const far = (o) => Math.hypot(o.x - (e.clientX - box.left), o.y - (e.clientY - box.top));
    const near = places.filter((o) => shown.has(o.p)).sort((a, b) => far(a) - far(b))[0];
    return near && far(near) < 24 ? near : undefined;
  }

  let pointed;
  svg.addEventListener('pointermove', (e) => {
    const at = under(e);
    if (at?.p === pointed) return;
    pointed = at?.p;
    point(pointed);
    tip.hidden = !at;
    if (!at) return;
    const { seen, dna } = at.p;
    tip.textContent = `${nameOf(at.p)}: ${seen.length} ${seen.length === 1 ? 'change' : 'changes'}, ${dna.toFixed(1)} Å`;
    const half = tip.offsetWidth / 2;
    tip.style.left = `${Math.min(host.clientWidth - half, Math.max(half, at.x))}px`;
    tip.style.top = `${at.y}px`;
  });
  svg.addEventListener('pointerleave', () => {
    pointed = undefined;
    tip.hidden = true;
    point(undefined);
  });
  svg.addEventListener('click', (e) => {
    const at = under(e);
    if (at) select(at.p);
  });
  new ResizeObserver(draw).observe(host);

  return {
    show(positionsShown, one) {
      shown = positionsShown;
      selected = one;
      draw();
    },
  };
}
