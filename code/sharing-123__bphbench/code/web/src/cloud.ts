import * as THREE from 'three';

export const LINEAGE_COLORS = ['#e06b86', '#cda86a', '#c2704f', '#6fb3b8', '#9a7ad6', '#7fae6e', '#e8d9b0', '#d9534f', '#5a4d63'];
export const STUDY_COLORS = ['#e06b86', '#cda86a', '#6fb3b8', '#9a7ad6', '#f3ebe0'];

const vertex = /* glsl */ `
attribute vec3 p1; attribute vec3 p2; attribute vec3 p3;
attribute vec3 cLineage; attribute vec3 cStudy; attribute float held; attribute float seed;
uniform vec4 uWeights; uniform float uStudy; uniform float uHeld; uniform float uTime; uniform float uSize; uniform float uBirth;
varying vec3 vColor; varying float vAlpha;
void main() {
  vec3 p = position * uWeights.x + p1 * uWeights.y + p2 * uWeights.z + p3 * uWeights.w;
  float travel = 1.0 - max(max(uWeights.x, uWeights.y), max(uWeights.z, uWeights.w));
  p += travel * 0.3 * vec3(sin(seed * 41.0), cos(seed * 27.0), sin(seed * 63.0));
  p += 0.006 * vec3(sin(uTime * 0.6 + seed * 90.0), cos(uTime * 0.5 + seed * 55.0), 0.0);
  float born = clamp(uBirth * 1.6 - seed * 0.6, 0.0, 1.0);
  p *= 5.0 * mix(0.06, 1.0, born);
  vec4 mv = modelViewMatrix * vec4(p, 1.0);
  gl_Position = projectionMatrix * mv;
  float lit = mix(1.0, held, uHeld);
  gl_PointSize = uSize * (0.75 + seed * 0.6) * mix(1.0, 0.7 + 0.5 * held, uHeld) / -mv.z;
  vColor = mix(cLineage, cStudy, uStudy);
  vAlpha = mix(0.09, 0.85, lit) * born;
}`;

const fragment = /* glsl */ `
varying vec3 vColor; varying float vAlpha;
void main() {
  float d = length(gl_PointCoord - 0.5);
  if (d > 0.5) discard;
  float body = smoothstep(0.5, 0.12, d);
  gl_FragColor = vec4(vColor * (0.85 + 0.45 * smoothstep(0.22, 0.0, d)), body * vAlpha);
}`;

export function createCloud(layouts: Int16Array, codes: Uint8Array) {
  const n = codes.length / 2;
  const geometry = new THREE.BufferGeometry();
  ['position', 'p1', 'p2', 'p3'].forEach((name, i) => {
    const xyz = new Float32Array(n * 3);
    for (let j = 0; j < xyz.length; j++) xyz[j] = (layouts[i * n * 3 + j] / 32767) * 1.6;
    geometry.setAttribute(name, new THREE.BufferAttribute(xyz, 3));
  });
  const paint = (palette: string[], offset: number) => {
    const rgb = palette.map((c) => new THREE.Color(c));
    const out = new Float32Array(n * 3);
    for (let i = 0; i < n; i++) rgb[codes[offset + i]].toArray(out, i * 3);
    return new THREE.BufferAttribute(out, 3);
  };
  geometry.setAttribute('cLineage', paint(LINEAGE_COLORS, 0));
  geometry.setAttribute('cStudy', paint(STUDY_COLORS, n));
  const held = new Float32Array(n);
  const seed = new Float32Array(n);
  for (let i = 0; i < n; i++) {
    held[i] = codes[n + i] === 4 ? 1 : 0;
    seed[i] = ((i * 2654435761) % 4294967296) / 4294967296;
  }
  geometry.setAttribute('held', new THREE.BufferAttribute(held, 1));
  geometry.setAttribute('seed', new THREE.BufferAttribute(seed, 1));
  const uniforms = {
    uWeights: { value: new THREE.Vector4(0, 1, 0, 0) }, uStudy: { value: 0 }, uHeld: { value: 0 },
    uTime: { value: 0 }, uSize: { value: 30 }, uBirth: { value: 0 },
  };
  const points = new THREE.Points(geometry, new THREE.ShaderMaterial({
    uniforms, vertexShader: vertex, fragmentShader: fragment, transparent: true, depthWrite: false,
  }));
  points.frustumCulled = false;
  return { points, uniforms };
}
