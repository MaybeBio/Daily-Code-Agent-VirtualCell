import * as THREE from 'three';
import { Reflector } from 'three/examples/jsm/objects/Reflector.js';

/** The theatre around the specimen: backdrop, polished floor, brass orbits, colonnade and dust. */
export function createStage(touch: boolean) {
  const group = new THREE.Group();
  const backdrop = new THREE.Mesh(
    new THREE.SphereGeometry(400, 48, 32),
    new THREE.ShaderMaterial({
      side: THREE.BackSide, depthWrite: false,
      vertexShader: 'varying vec3 vP; void main() { vP = normalize(position); gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0); }',
      fragmentShader: `varying vec3 vP;
void main() {
  float h = pow(1.0 - abs(vP.y + 0.08), 5.0);
  vec3 c = mix(vec3(0.0030, 0.0018, 0.0042), vec3(0.048, 0.019, 0.014), h);
  c += vec3(0.012, 0.007, 0.002) * pow(h, 3.0) * (0.6 + 0.4 * sin(atan(vP.z, vP.x) * 3.0));
  gl_FragColor = vec4(c, 1.0);
}`,
    }),
  );
  group.add(backdrop);

  const gold = new THREE.MeshStandardMaterial({ color: '#c99a4e', metalness: 1, roughness: 0.28 });
  // the colonnade is backdrop: dim bronze that never blooms or competes with the specimen
  const bronze = new THREE.MeshStandardMaterial({ color: '#7a5a30', metalness: 1, roughness: 0.52, envMapIntensity: 0.3, transparent: true, opacity: 0.5 });
  const thread = (opacity: number) => new THREE.MeshBasicMaterial({ color: '#d8ae66', transparent: true, opacity, depthWrite: false });

  const orbits = new THREE.Group();
  ([[1, 0.3, 0.1], [1.12, -0.45, 0.55], [1.27, 0.12, -0.7]] as const).forEach(([r, x, z], i) => {
    const ring = new THREE.Mesh(new THREE.TorusGeometry(r, 0.0016, 6, 220), thread(0.55 - i * 0.12));
    ring.rotation.set(Math.PI / 2 + x, 0, z);
    const bead = new THREE.Mesh(new THREE.SphereGeometry(0.011, 16, 12), new THREE.MeshBasicMaterial({ color: '#ffe2a6' }));
    ring.add(bead);
    ring.userData = { bead, r, speed: 0.11 + i * 0.05 };
    orbits.add(ring);
  });
  group.add(orbits);

  const floor = new THREE.Group();
  if (!touch) {
    const mirror = new Reflector(new THREE.CircleGeometry(1.7, 96), { textureWidth: 768, textureHeight: 768, color: '#2a2028' });
    mirror.rotation.x = -Math.PI / 2;
    floor.add(mirror);
  }
  const veil = new THREE.Mesh(new THREE.CircleGeometry(1.72, 96), new THREE.MeshBasicMaterial({ color: '#0d0710', transparent: true, opacity: 0.88, depthWrite: false }));
  veil.rotation.x = -Math.PI / 2;
  veil.position.y = 0.002;
  floor.add(veil);
  [1.0, 1.08, 1.45, 1.7].forEach((r, i) => {
    const ring = new THREE.Mesh(new THREE.TorusGeometry(r, i === 1 ? 0.006 : 0.0018, 8, 240), i === 1 ? gold : thread(0.4));
    ring.rotation.x = Math.PI / 2;
    ring.position.y = 0.006;
    floor.add(ring);
  });
  const ticks = Array.from({ length: 180 }, (_, i) => {
    const a = (i / 180) * Math.PI * 2;
    const out = i % 15 === 0 ? 1.2 : 1.13;
    return [new THREE.Vector3(Math.cos(a) * 1.08, 0.006, Math.sin(a) * 1.08), new THREE.Vector3(Math.cos(a) * out, 0.006, Math.sin(a) * out)];
  }).flat();
  floor.add(new THREE.LineSegments(new THREE.BufferGeometry().setFromPoints(ticks), new THREE.LineBasicMaterial({ color: '#cda86a', transparent: true, opacity: 0.45 })));
  group.add(floor);

  const hall = new THREE.Group();
  const stone = new THREE.MeshStandardMaterial({ color: '#2a1b12', metalness: 0.7, roughness: 0.6, envMapIntensity: 0.3, transparent: true, opacity: 0.55 });
  const shaft = new THREE.CylinderGeometry(0.052, 0.064, 3.4, 24, 1);
  const collar = new THREE.TorusGeometry(0.07, 0.008, 8, 40);
  for (let i = 0; i < 18; i++) {
    const a = (i / 18) * Math.PI * 2;
    const column = new THREE.Group();
    column.add(new THREE.Mesh(shaft, stone));
    for (const y of [-1.66, 1.66]) {
      const c = new THREE.Mesh(collar, bronze);
      c.rotation.x = Math.PI / 2;
      c.position.y = y;
      column.add(c);
    }
    // flutes, a stepped capital and base, and an arch to the neighbouring column
    for (let n = 0; n < 12; n++) {
      const flute = new THREE.Mesh(new THREE.CylinderGeometry(0.0035, 0.0045, 3.2, 6), bronze);
      flute.position.set(Math.cos((n / 12) * Math.PI * 2) * 0.059, 0, Math.sin((n / 12) * Math.PI * 2) * 0.059);
      column.add(flute);
    }
    for (const [y, size] of [[1.73, 0.17], [1.79, 0.22], [-1.73, 0.18], [-1.79, 0.24]]) {
      const slab = new THREE.Mesh(new THREE.BoxGeometry(size, 0.045, size), bronze);
      slab.position.y = y;
      column.add(slab);
    }
    column.position.set(Math.cos(a) * 4.4, 0.45, Math.sin(a) * 4.4);
    hall.add(column);
  }
  group.add(hall);

  const count = touch ? 260 : 700;
  const positions = new Float32Array(count * 3);
  for (let i = 0; i < count; i++) {
    const a = i * 2.39996;
    const r = 0.5 + ((i * 0.618) % 1) * 2.4;
    positions.set([Math.cos(a) * r, ((i * 0.7548) % 1) * 3 - 1.2, Math.sin(a) * r], i * 3);
  }
  const dustGeometry = new THREE.BufferGeometry();
  dustGeometry.setAttribute('position', new THREE.BufferAttribute(positions, 3));
  const dust = new THREE.Points(dustGeometry, new THREE.PointsMaterial({
    color: '#ffdca0', size: 1.6, sizeAttenuation: false, transparent: true, opacity: 0.42, depthWrite: false, blending: THREE.AdditiveBlending,
  }));
  group.add(dust);

  return {
    group,
    /** The stage is modelled at unit radius and rescaled to whatever is being framed. */
    update(radius: number, centre: THREE.Vector3, time: number, eye: THREE.Vector3) {
      // only the far half of the colonnade is drawn, so nothing stands between the viewer and the specimen
      const ex = eye.x - centre.x;
      const ez = eye.z - centre.z;
      const len = Math.hypot(ex, ez) || 1;
      hall.children.forEach((c) => (c.visible = (c.position.x * ex + c.position.z * ez) / len < -0.9));
      [orbits, floor, hall, dust].forEach((o) => o.scale.setScalar(radius));
      orbits.position.copy(centre);
      dust.position.copy(centre);
      floor.position.set(centre.x, centre.y - radius * 1.12, centre.z);
      hall.position.copy(centre);
      backdrop.position.copy(centre);
      dust.rotation.y = time * 0.02;
      orbits.children.forEach((ring, i) => {
        const { bead, r, speed } = ring.userData as { bead: THREE.Mesh; r: number; speed: number };
        const a = time * speed + i * 2;
        bead.position.set(Math.cos(a) * r, Math.sin(a) * r, 0);
      });
    },
  };
}
