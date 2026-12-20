import * as THREE from 'three';
import { RoomEnvironment } from 'three/examples/jsm/environments/RoomEnvironment.js';
import { EffectComposer } from 'three/examples/jsm/postprocessing/EffectComposer.js';
import { OutputPass } from 'three/examples/jsm/postprocessing/OutputPass.js';
import { RenderPass } from 'three/examples/jsm/postprocessing/RenderPass.js';
import { UnrealBloomPass } from 'three/examples/jsm/postprocessing/UnrealBloomPass.js';
import { loadAnatomy, type Group, type Part } from './anatomy';
import { CHAPTERS } from './chapters';
import { createCloud } from './cloud';
import { createMicro, type MicroKey } from './micro';
import { createStage } from './stage';

export interface View {
  /** chapter pair and the eased handover between them */
  a: number; b: number; f: number; side: number;
  drag: number; tilt: number; explode: number; cut: number;
  only: Group | null; hidden: Set<Group>;
}

const lerp = THREE.MathUtils.lerp;

export async function createWorld(canvas: HTMLCanvasElement, layouts: Int16Array, codes: Uint8Array, reduced: boolean, progress: (p: number) => void) {
  const capture = new URLSearchParams(location.search).has('capture');
  const touch = matchMedia('(pointer: coarse)').matches;
  const renderer = new THREE.WebGLRenderer({ canvas, antialias: false, powerPreference: 'high-performance', preserveDrawingBuffer: capture });
  renderer.toneMapping = THREE.ACESFilmicToneMapping;
  renderer.toneMappingExposure = 0.95;
  renderer.localClippingEnabled = true;
  let ratio = Math.min(Math.max(devicePixelRatio, 1.5), 2);

  const scene = new THREE.Scene();
  const camera = new THREE.PerspectiveCamera(32, 1, 0.1, 1000);
  const pmrem = new THREE.PMREMGenerator(renderer);
  scene.environment = pmrem.fromScene(new RoomEnvironment(), 0.04).texture;
  scene.environmentIntensity = 0.42;
  const keyLight = new THREE.DirectionalLight('#ffe0b8', 2.4);
  keyLight.position.set(3, 4, 5);
  const rim = new THREE.DirectionalLight('#ff6f8e', 2.2);
  rim.position.set(-5, 1, -4);
  const fill = new THREE.DirectionalLight('#7fb8c4', 0.7);
  fill.position.set(4, -2, -3);
  scene.add(keyLight, rim, fill);

  const stage = createStage(touch);
  const cloud = createCloud(layouts, codes);
  const { root, parts } = await loadAnatomy(progress);
  const micro = createMicro();
  const presence = new Map<MicroKey, number>();
  let shown: MicroKey | undefined;
  scene.add(stage.group, cloud.points, root, ...Object.values(micro).map((m) => m.group));

  const composer = new EffectComposer(renderer, new THREE.WebGLRenderTarget(1, 1, { samples: touch ? 0 : 4, type: THREE.HalfFloatType }));
  composer.addPass(new RenderPass(scene, camera));
  composer.addPass(new UnrealBloomPass(new THREE.Vector2(256, 256), 0.26, 0.55, 0.88));
  composer.addPass(new OutputPass());

  const plane = new THREE.Plane(new THREE.Vector3(-1, 0, 0), 100);

  const spheres = CHAPTERS.map((c) => {
    const box = new THREE.Box3();
    parts.filter((p) => c.focus.includes(p.group)).forEach((p) => box.union(p.box));
    const s = box.getBoundingSphere(new THREE.Sphere());
    s.radius *= 1 + (c.explode ?? 0) * 0.45;
    if (c.cloud || c.micro) s.radius = 3.2;
    return s;
  });

  let width = 1;
  let height = 1;
  const resize = () => {
    width = canvas.clientWidth;
    height = canvas.clientHeight;
    renderer.setPixelRatio(ratio);
    renderer.setSize(width, height, false);
    composer.setPixelRatio(ratio);
    composer.setSize(width, height);
    camera.aspect = width / height;
    cloud.uniforms.uSize.value = height * ratio * 0.06;
  };
  resize();
  addEventListener('resize', resize);

  const now = { azimuth: CHAPTERS[0].azimuth, elevation: 0.12, dist: 80, radius: 12, side: -1, explode: 0, cut: 0, birth: 0, study: 0, held: 0 };
  const target = new THREE.Vector3();
  const weights = [0, 1, 0, 0];
  let last = performance.now();
  let slow = 0;
  let frames = 0;
  const v = new THREE.Vector3();

  return {
    parts,
    render(view: View, time: number, snap = false) {
      const dt = Math.min(Math.max(time - last, 0) / 1000, 1 / 20);
      last = time;
      const k = snap || reduced ? 1 : 1 - Math.exp(-dt * 5.5);
      const A = CHAPTERS[view.a];
      const B = CHAPTERS[view.b];
      const f = view.f;
      const lead = f < 0.5 ? A : B;

      const sphereA = spheres[view.a];
      const sphereB = spheres[view.b];
      v.copy(sphereA.center).lerp(sphereB.center, f);
      let radius = lerp(sphereA.radius, sphereB.radius, f);
      if (view.only) {
        // isolating a structure also flies the camera to it
        const box = new THREE.Box3();
        parts.filter((p) => p.group === view.only).forEach((p) => box.expandByObject(p.mesh));
        if (!box.isEmpty()) {
          const s = box.getBoundingSphere(new THREE.Sphere());
          v.copy(s.center);
          radius = s.radius * 1.35;
        }
      }
      target.lerp(v, k);
      now.radius += (radius - now.radius) * k;
      const portrait = width < height;
      const fov = THREE.MathUtils.degToRad(camera.fov / 2);
      const fit = portrait ? Math.max(1.5, height / width) : 1.12;
      const zoom = lerp(A.zoom, B.zoom, f);
      now.dist += ((now.radius * fit) / Math.sin(fov) / Math.max(zoom, 0.3) * (lead.cloud ? 0.62 : lead.micro ? 1.24 : 1) - now.dist) * k;
      now.azimuth += (lerp(A.azimuth, B.azimuth, f) - now.azimuth) * k;
      now.elevation += (lerp(A.elevation, B.elevation, f) + Math.sin(Math.PI * f) * 0.16 - now.elevation) * k;
      now.side += (view.side - now.side) * k;
      now.explode += (lerp(A.explode ?? 0, B.explode ?? 0, f) * view.explode - now.explode) * k;
      now.cut += (lerp(A.cut ?? 0, B.cut ?? 0, f) - now.cut) * k;

      const spin = now.azimuth + view.drag + (reduced ? 0 : Math.sin(time / 5200) * 0.09);
      const el = THREE.MathUtils.clamp(now.elevation + view.tilt, -0.5, 1.2);
      camera.position.set(Math.sin(spin) * Math.cos(el), Math.sin(el), Math.cos(spin) * Math.cos(el)).multiplyScalar(now.dist).add(target);
      camera.lookAt(target);
      // the specimen sits just below the header on wide screens and above the card on tall ones
      if (portrait) camera.setViewOffset(width, height, 0, height * 0.2, width, height);
      else camera.setViewOffset(width, height, now.side * width * 0.19, -height * 0.035, width, height);

      const solid = lead.cloud || lead.micro ? 0 : 1;
      shown = lead.micro;
      for (const [key, sc] of Object.entries(micro) as [MicroKey, (typeof micro)[MicroKey]][]) {
        const was = presence.get(key) ?? 0;
        const p = was + ((key === shown ? 1 : 0) - was) * k;
        presence.set(key, p);
        sc.group.visible = p > 0.02;
        if (!sc.group.visible) continue;
        // diving in: the scene left behind swells past the viewer, the next one grows out of its centre
        const behind = CHAPTERS.findIndex((x) => x.micro === key) < (f < 0.5 ? view.a : view.b);
        sc.group.scale.setScalar(behind ? 1 + (1 - p) * 3.5 : 0.15 + 0.85 * p);
        sc.group.position.copy(target);
        sc.group.rotation.y = reduced ? 0 : Math.sin(time / 6000) * 0.22;
        sc.fades.forEach((m) => (m.opacity = (m.userData.base as number) * Math.min(1, p * 1.3)));
      }
      plane.constant = now.cut > 0.02 ? lerp(2.6, view.cut, now.cut) : 100;
      for (const p of parts) {
        let o = lerp(A.show[p.group] ?? 0, B.show[p.group] ?? 0, f);
        if (view.hidden.has(p.group)) o = 0;
        if (view.only && view.only !== p.group) o = Math.min(o, 0.06);
        if (view.only === p.group) o = 1;
        const m = p.mesh.material;
        m.opacity += (o - m.opacity) * k;
        m.depthWrite = m.opacity > 0.6;
        p.mesh.visible = m.opacity > 0.012;
        const wanted = view.only === p.group ? 0.3 : 0.015;
        m.emissiveIntensity += (wanted - m.emissiveIntensity) * k;
        m.clippingPlanes = p.group === 'bone' ? null : [plane];
        p.mesh.position.copy(p.home).addScaledVector(p.away, now.explode);
        p.mesh.renderOrder = m.opacity > 0.6 ? 0 : 1;
      }

      const c = lead.cloud;
      now.birth += ((c ? 1 : 0) - now.birth) * k * 0.7;
      now.study += ((c?.byStudy ?? 0) - now.study) * k;
      now.held += ((c?.heldOut ?? 0) - now.held) * k;
      if (c) weights.forEach((w, i) => (weights[i] = w + ((i === c.layout ? 1 : 0) - w) * k));
      cloud.points.visible = now.birth > 0.01;
      cloud.points.position.copy(target);
      cloud.uniforms.uBirth.value = now.birth;
      cloud.uniforms.uStudy.value = now.study;
      cloud.uniforms.uHeld.value = now.held;
      cloud.uniforms.uWeights.value.fromArray(weights);
      cloud.uniforms.uTime.value = reduced ? 0 : time / 1000;

      stage.update(now.radius * (solid ? 1.12 : 1.45), target, reduced ? 0 : time / 1000, camera.position);
      composer.render();

      frames++;
      slow += ((dt * 1000 > 30 ? 1 : 0) - slow) * 0.02;
      if (!capture && frames > 150 && slow > 0.7 && ratio > 1 && !document.hidden) {
        ratio = ratio > 1.25 ? 1.25 : 1;
        frames = 0;
        resize();
      }
    },
    /** Screen position of a structure, for the HTML labels. */
    anchors: (key: MicroKey) => micro[key].anchors,
    locate(group: Group): { x: number; y: number } | null {
      if (group.startsWith('m:')) {
        if (!shown || (presence.get(shown) ?? 0) < 0.8) return null;
        const sc = micro[shown];
        v.copy(sc.anchors[Number(group.slice(2))].at).applyMatrix4(sc.group.matrixWorld).project(camera);
        return { x: ((v.x + 1) / 2) * width, y: ((1 - v.y) / 2) * height };
      }
      const list = parts.filter((p: Part) => p.group === group && p.mesh.visible && p.mesh.material.opacity > 0.3);
      if (!list.length) return null;
      const p = list[list.length - 1];
      p.mesh.geometry.boundingBox ?? p.mesh.geometry.computeBoundingBox();
      p.mesh.geometry.boundingBox!.getCenter(v).applyMatrix4(p.mesh.matrixWorld).project(camera);
      if (v.z > 1) return null;
      return { x: ((v.x + 1) / 2) * width, y: ((1 - v.y) / 2) * height };
    },
  };
}
