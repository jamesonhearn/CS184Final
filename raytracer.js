"use strict";

const canvas = document.querySelector("#scene");
const context = canvas.getContext("2d");
const renderButton = document.querySelector("#render-button");
const shadowsControl = document.querySelector("#shadows");
const status = document.querySelector("#render-status");

const spheres = [
  { center: [-0.85, -0.25, 0], radius: 0.75, color: [0.2, 0.72, 0.92], shine: 48 },
  { center: [0.75, -0.48, -0.6], radius: 0.52, color: [0.96, 0.39, 0.28], shine: 72 },
  { center: [0.05, 0.48, -1.35], radius: 0.37, color: [0.92, 0.76, 0.31], shine: 96 },
];
const camera = [0, 0.15, 4.2];
const light = normalize([-0.65, 0.85, 0.75]);

function dot(a, b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

function normalize(vector) {
  const length = Math.sqrt(dot(vector, vector));
  return vector.map((value) => value / length);
}

function add(a, b) {
  return [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
}

function scale(vector, amount) {
  return vector.map((value) => value * amount);
}

function subtract(a, b) {
  return [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
}

function intersectSphere(origin, direction, sphere) {
  const offset = subtract(origin, sphere.center);
  const halfB = dot(offset, direction);
  const discriminant = halfB * halfB - (dot(offset, offset) - sphere.radius * sphere.radius);
  if (discriminant < 0) return null;

  const root = Math.sqrt(discriminant);
  const distance = [-halfB - root, -halfB + root].find((candidate) => candidate > 0.001);
  return distance === undefined ? null : { distance, sphere };
}

function nearestHit(origin, direction, includeFloor = true) {
  let closest = Infinity;
  let hit = null;

  for (const sphere of spheres) {
    const candidate = intersectSphere(origin, direction, sphere);
    if (candidate && candidate.distance < closest) {
      closest = candidate.distance;
      hit = candidate;
    }
  }

  if (includeFloor && Math.abs(direction[1]) > 1e-6) {
    const distance = (-1.05 - origin[1]) / direction[1];
    if (distance > 0.001 && distance < closest) {
      hit = { distance, floor: true };
    }
  }

  return hit;
}

function isShadowed(point) {
  const shadowOrigin = add(point, scale(light, 0.002));
  return spheres.some((sphere) => intersectSphere(shadowOrigin, light, sphere) !== null);
}

function shade(origin, direction, hit, useShadows) {
  if (!hit) {
    const blend = Math.max(0, Math.min(1, (direction[1] + 0.25) / 1.1));
    return [12 + 19 * blend, 21 + 36 * blend, 34 + 53 * blend];
  }

  const point = add(origin, scale(direction, hit.distance));
  let normal;
  let color;
  let shine;

  if (hit.floor) {
    normal = [0, 1, 0];
    const checker = (Math.floor(point[0] * 2) + Math.floor(point[2] * 2)) % 2 === 0;
    color = checker ? [0.29, 0.36, 0.43] : [0.2, 0.26, 0.32];
    shine = 12;
  } else {
    normal = normalize(subtract(point, hit.sphere.center));
    color = hit.sphere.color;
    shine = hit.sphere.shine;
  }

  const lambert = Math.max(0, dot(normal, light));
  const shadow = useShadows && isShadowed(add(point, scale(normal, 0.002)));
  const diffuse = shadow ? 0.08 : lambert;
  const view = scale(direction, -1);
  const halfVector = normalize(add(light, view));
  const specular = shadow ? 0 : Math.pow(Math.max(0, dot(normal, halfVector)), shine) * 0.32;

  return color.map((channel) => 255 * Math.min(1, channel * (0.13 + diffuse * 0.82) + specular));
}

function render() {
  status.textContent = "Rendering scene…";
  const image = context.createImageData(canvas.width, canvas.height);
  const aspect = canvas.width / canvas.height;
  const useShadows = shadowsControl.checked;

  for (let y = 0; y < canvas.height; y += 1) {
    for (let x = 0; x < canvas.width; x += 1) {
      const screenX = (2 * (x + 0.5) / canvas.width - 1) * aspect;
      const screenY = 1 - 2 * (y + 0.5) / canvas.height;
      const direction = normalize([screenX, screenY, -1.75]);
      const hit = nearestHit(camera, direction);
      const color = shade(camera, direction, hit, useShadows);
      const offset = (y * canvas.width + x) * 4;
      image.data[offset] = color[0];
      image.data[offset + 1] = color[1];
      image.data[offset + 2] = color[2];
      image.data[offset + 3] = 255;
    }
  }

  context.putImageData(image, 0, 0);
  status.textContent = `Rendered ${canvas.width} × ${canvas.height} pixels`;
}

renderButton.addEventListener("click", render);
shadowsControl.addEventListener("change", render);
render();
