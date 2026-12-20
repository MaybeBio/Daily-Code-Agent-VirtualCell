import * as THREE from 'three';
import { GLTFLoader } from 'three/examples/jsm/loaders/GLTFLoader.js';
import { MeshoptDecoder } from 'three/examples/jsm/libs/meshopt_decoder.module.js';
import { tissue } from './tissue';

/** Scene units are centimetres with the prostate at the origin. */
const SCALE = 100;
const FILES = ['prostate', 'urinary_bladder', 'ureter_l', 'ureter_r', 'pelvis'];

export type Group =
  | 'bone' | 'kidney' | 'ureter' | 'bladder' | 'neck' | 'trigone' | 'orifice' | 'vas' | 'vesicle' | 'ejac'
  | 'utricle' | 'colliculus' | 'duct' | 'apex' | 'base' | 'pz' | 'tz' | 'cz' | 'afs';

const RULES: [RegExp, Group][] = [
  [/sacrum|coccyx|pubis|ilium|ischium/, 'bone'], [/calyx|renal_pelvis/, 'kidney'], [/^VH_M_ureter_[LR]/, 'ureter'],
  [/bladder_neck/, 'neck'], [/trigone/, 'trigone'], [/ureteral_orifice/, 'orifice'], [/fundus/, 'bladder'],
  [/vas_deferens/, 'vas'], [/seminal_vesicle/, 'vesicle'], [/ejaculatory/, 'ejac'], [/utricle/, 'utricle'],
  [/colliculus/, 'colliculus'], [/prostate_duct/, 'duct'], [/apex/, 'apex'], [/base_of/, 'base'],
  [/peripheral/, 'pz'], [/transition/, 'tz'], [/central/, 'cz'], [/fibromuscular/, 'afs'],
];

export const COLORS: Record<Group, string> = {
  bone: '#cbb58c', kidney: '#c9783f', ureter: '#d08a42', bladder: '#a8364c', neck: '#d8707c', trigone: '#e58f7a',
  orifice: '#ffd58a', vas: '#d8b56a', vesicle: '#b4657c', ejac: '#f0d99a', utricle: '#8fd0d4', colliculus: '#ffc27a',
  duct: '#9ad6c2', apex: '#a86b78', base: '#b97c6c', pz: '#c9405c', tz: '#e3a63f', cz: '#7b55c4', afs: '#3f938c',
};

/** Direction each part travels when the gland is opened, in centimetres. */
function spread(name: string, group: Group): THREE.Vector3 {
  const side = /_R\b|_R$/.test(name) ? -1 : 1;
  const v: Partial<Record<Group, [number, number, number]>> = {
    pz: [side * 2.3, -0.6, -1.4], tz: [side * 1.2, 0.2, 0.9], cz: [side * 1.1, 2.1, -1], afs: [side * 0.8, -0.2, 2.6],
    vesicle: [0, 2.4, -1.2], vas: [side * 1.6, 2.4, -0.4], apex: [0, -2.2, 0], base: [0, 2.2, 0.4],
  };
  return new THREE.Vector3(...(v[group] ?? [0, 0, 0]));
}

export interface Part {
  name: string; group: Group; mesh: THREE.Mesh<THREE.BufferGeometry, THREE.MeshPhysicalMaterial>;
  home: THREE.Vector3; away: THREE.Vector3; centre: THREE.Vector3; box: THREE.Box3;
}

export async function loadAnatomy(progress: (done: number) => void) {
  const loader = new GLTFLoader().setMeshoptDecoder(MeshoptDecoder);
  let done = 0;
  const scenes = await Promise.all(FILES.map(async (f) => {
    const gltf = await loader.loadAsync(`models/${f}.glb`);
    progress(++done / FILES.length);
    return gltf.scene;
  }));
  const root = new THREE.Group();
  const inner = new THREE.Group();
  scenes.forEach((s) => inner.add(s));
  root.add(inner);
  root.scale.setScalar(SCALE);
  root.updateMatrixWorld(true);

  const meshes: THREE.Mesh[] = [];
  inner.traverse((o) => { if ((o as THREE.Mesh).isMesh) meshes.push(o as THREE.Mesh); });
  const gland = new THREE.Box3();
  meshes.filter((m) => /zone|fibromuscular/.test(m.name)).forEach((m) => gland.expandByObject(m));
  root.position.copy(gland.getCenter(new THREE.Vector3())).negate();
  root.updateMatrixWorld(true);

  const parts: Part[] = meshes.map((mesh) => {
    const group = RULES.find(([re]) => re.test(mesh.name))?.[1] ?? 'bone';
    const soft = group !== 'bone';
    mesh.material = tissue(new THREE.MeshPhysicalMaterial({
      color: COLORS[group], roughness: soft ? 0.36 : 0.62, metalness: 0.04, clearcoat: soft ? 0.65 : 0.15,
      clearcoatRoughness: 0.42, sheen: soft ? 0.5 : 0, sheenColor: new THREE.Color('#ffd9a8'), sheenRoughness: 0.5,
      emissive: new THREE.Color(COLORS[group]), emissiveIntensity: 0.02, transparent: true, side: THREE.DoubleSide,
    }), {
      grain: group === 'bone' ? 2.6 : 4.2, relief: group === 'bone' ? 0.09 : 0.055,
      vein: group === 'bone' ? 0 : ['bladder', 'pz', 'vesicle', 'base', 'apex', 'kidney', 'neck'].includes(group) ? 0.8 : 0.35,
    });
    const box = new THREE.Box3().setFromObject(mesh);
    const local = mesh.parent!.worldToLocal(spread(mesh.name, group).add(mesh.getWorldPosition(new THREE.Vector3())));
    return {
      name: mesh.name, group, mesh: mesh as Part['mesh'], box, centre: box.getCenter(new THREE.Vector3()),
      home: mesh.position.clone(), away: local.sub(mesh.position), };
  });
  return { root, parts };
}
