import * as THREE from 'three';
import { tissue } from './tissue';

/** Schematic scenes below the resolution of the 3D atlas: from a gland unit down to the captured molecule. */
export type MicroKey = 'acinus' | 'cell' | 'nucleus' | 'dna' | 'rna' | 'bead';
export interface Anchor { at: THREE.Vector3; color: string; en: string; id: string }
export interface Scene { group: THREE.Group; anchors: Anchor[]; fades: THREE.Material[] }

const V = THREE.Vector3;
const rand = (i: number, k = 1) => ((Math.sin(i * 127.1 + k * 311.7) * 43758.5453) % 1 + 1) % 1;
const golden = (i: number, n: number, r: number) => {
  const y = 1 - ((i + 0.5) / n) * 2;
  const s = Math.sqrt(1 - y * y);
  return new V(Math.cos(i * 2.39996) * s, y, Math.sin(i * 2.39996) * s).multiplyScalar(r);
};
const mat = (color: string, extra: THREE.MeshPhysicalMaterialParameters = {}, grain = 3, vein = 0) =>
  tissue(new THREE.MeshPhysicalMaterial({
    color, roughness: 0.34, clearcoat: 0.8, clearcoatRoughness: 0.3, sheen: 0.5, sheenColor: new THREE.Color('#ffd9a8'),
    emissive: new THREE.Color(color), emissiveIntensity: 0.05, transparent: true, side: THREE.DoubleSide, ...extra,
  }), { grain, vein, relief: 0.035 });
const tube = (points: THREE.Vector3[], radius: number, material: THREE.Material, closed = false) =>
  new THREE.Mesh(new THREE.TubeGeometry(new THREE.CatmullRomCurve3(points, closed), points.length * 8, radius, 10, closed), material);
const ball = (r: number, material: THREE.Material, at: THREE.Vector3, detail = 32) => {
  const m = new THREE.Mesh(new THREE.SphereGeometry(r, detail, detail), material);
  m.position.copy(at);
  return m;
};
const anchor = (at: THREE.Vector3, color: string, en: string, id: string): Anchor => ({ at, color, en, id });

/** One acinus in cross section: folded secretory epithelium, basal cells, muscle stroma and capillaries. */
function acinus(g: THREE.Group): Anchor[] {
  const columnar = mat('#d9657f', {}, 5);
  const nuclei = mat('#5b2a86', {}, 8);
  const basal = mat('#e8b45c');
  const geometry = new THREE.CapsuleGeometry(0.13, 0.5, 8, 16);
  const fold = (a: number) => 2.05 + 0.26 * Math.sin(a * 7) + 0.1 * Math.sin(a * 13);
  for (let layer = -2; layer <= 2; layer++) {
    for (let i = 0; i < 46; i++) {
      const a = (i / 46) * Math.PI * 2 + layer * 0.07;
      const r = fold(a);
      const z = layer * 0.3;
      const dir = new V(Math.cos(a), Math.sin(a), 0);
      const cell = new THREE.Mesh(geometry, columnar);
      cell.position.copy(dir).multiplyScalar(r).setZ(z);
      cell.quaternion.setFromUnitVectors(new V(0, 1, 0), dir);
      const core = ball(0.075, nuclei, dir.clone().multiplyScalar(r + 0.2).setZ(z + 0.07), 14);
      g.add(cell, core);
      if (i % 2 === 0) {
        const flat = ball(0.13, basal, dir.clone().multiplyScalar(r + 0.52).setZ(z), 16);
        flat.scale.set(0.55, 1.35, 0.9);
        flat.rotation.z = a;
        g.add(flat);
      }
    }
  }
  const muscle = mat('#a8506a', {}, 6);
  for (let i = 0; i < 26; i++) {
    const r = 3.0 + rand(i) * 0.55;
    const z = (rand(i, 2) - 0.5) * 1.5;
    const from = rand(i, 3) * Math.PI * 2;
    g.add(tube(Array.from({ length: 6 }, (_, k) => new V(Math.cos(from + k * 0.22) * r, Math.sin(from + k * 0.22) * r, z + Math.sin(k + i) * 0.1)), 0.045, muscle));
  }
  const blood = mat('#b3202c');
  for (let j = 0; j < 3; j++) {
    g.add(tube(Array.from({ length: 26 }, (_, k) => {
      const a = j * 2.1 + k * 0.12;
      const r = 3.35 + Math.sin(k * 0.7 + j) * 0.18;
      return new V(Math.cos(a) * r, Math.sin(a) * r, Math.cos(k * 0.5) * 0.45);
    }), 0.085, blood));
  }
  return [
    anchor(new V(0, 0, 0.3), '#f3dca6', 'Lumen', 'Lumen'),
    anchor(new V(-fold(2.6) * 0.86, fold(2.6) * 0.52, 0.6), '#d9657f', 'Luminal cell (KLK3)', 'Sel luminal (KLK3)'),
    anchor(new V(-2.3, -1.45, 0.6), '#e8b45c', 'Basal cell (KRT5)', 'Sel basal (KRT5)'),
    anchor(new V(1.2, 3.0, 0.3), '#a8506a', 'Smooth muscle (ACTA2)', 'Otot polos (ACTA2)'),
    anchor(new V(Math.cos(0.9) * 3.35, Math.sin(0.9) * 3.35, 0.4), '#e2404c', 'Capillary (PECAM1)', 'Kapiler (PECAM1)'),
  ];
}

/** A secretory cell with its front opened to show the organelles. */
function cell(g: THREE.Group): Anchor[] {
  const membrane = mat('#e06b86', { opacity: 0.34, roughness: 0.12, depthWrite: false }, 2.2);
  const shell = new THREE.Mesh(new THREE.SphereGeometry(2.7, 96, 64, Math.PI * 0.72, Math.PI * 1.55), membrane);
  shell.scale.set(0.92, 1.1, 0.92);
  g.add(shell, ball(1.0, mat('#6a3aa0', {}, 4), new V(-0.2, -0.75, 0), 64), ball(0.3, mat('#f0a0d0'), new V(0.1, -0.55, 0.86)));
  const mito = mat('#e8934a', {}, 7);
  const cristae = mat('#ffd9a0');
  for (let i = 0; i < 13; i++) {
    const at = golden(i, 13, 1.75 + rand(i) * 0.35);
    const m = new THREE.Mesh(new THREE.CapsuleGeometry(0.17, 0.42, 8, 20), mito);
    m.position.copy(at);
    m.rotation.set(rand(i, 4) * 3, rand(i, 5) * 3, rand(i, 6) * 3);
    m.add(tube(Array.from({ length: 9 }, (_, k) => new V(k % 2 ? 0.11 : -0.11, k * 0.07 - 0.28, 0.17)), 0.018, cristae));
    g.add(m);
  }
  const golgi = mat('#e9cd92');
  for (let j = 0; j < 5; j++) {
    g.add(tube(Array.from({ length: 9 }, (_, k) => new V((k - 4) * 0.19, 0.95 + j * 0.15 + Math.cos((k - 4) * 0.45) * 0.34, 0.25)), 0.052, golgi));
  }
  const er = mat('#6fb3b8');
  for (let j = 0; j < 4; j++) {
    const r = 1.22 + j * 0.14;
    g.add(tube(Array.from({ length: 24 }, (_, k) => {
      const a = -1.2 + k * 0.2;
      return new V(-0.2 + Math.cos(a) * r, -0.75 + Math.sin(a) * r * 0.85, Math.sin(k * 0.9 + j) * 0.22 - 0.2);
    }), 0.04, er));
  }
  const granule = mat('#ffcf7a');
  for (let i = 0; i < 34; i++) g.add(ball(0.07 + rand(i) * 0.07, granule, new V((rand(i, 2) - 0.5) * 2.4, 1.5 + rand(i, 3) * 1.0, (rand(i, 4) - 0.3) * 1.6), 14));
  return [
    anchor(new V(-1.6, 2.0, 0.6), '#e06b86', 'Cell membrane', 'Membran sel'),
    anchor(new V(-0.2, -0.75, 1.0), '#9a6ad6', 'Nucleus', 'Inti sel'),
    anchor(golden(3, 13, 1.9), '#e8934a', 'Mitochondrion', 'Mitokondria'),
    anchor(new V(0.55, 1.7, 0.3), '#e9cd92', 'Golgi apparatus', 'Badan Golgi'),
    anchor(new V(1.25, -0.2, -0.1), '#6fb3b8', 'Endoplasmic reticulum', 'Retikulum endoplasma'),
    anchor(new V(0.8, 2.2, 0.7), '#ffcf7a', 'Secretory granules (PSA)', 'Granula sekretori (PSA)'),
  ];
}

function nucleus(g: THREE.Group): Anchor[] {
  const envelope = mat('#7a4ab8', { opacity: 0.55, depthWrite: false }, 3);
  g.add(new THREE.Mesh(new THREE.SphereGeometry(2.6, 96, 64, Math.PI * 0.74, Math.PI * 1.52), envelope));
  const pore = mat('#f3dca6');
  for (let i = 0; i < 90; i++) {
    const at = golden(i, 90, 2.62);
    if (at.z > 1.1) continue;
    const ring = new THREE.Mesh(new THREE.TorusGeometry(0.09, 0.028, 10, 20), pore);
    ring.position.copy(at);
    ring.lookAt(at.clone().multiplyScalar(2));
    g.add(ring);
  }
  g.add(ball(0.62, mat('#e06b86', {}, 6), new V(0.55, 0.35, 0.2), 48));
  ['#cda86a', '#c58ae0', '#6fb3b8', '#e8a0b4'].forEach((color, j) => {
    const fibre = mat(color);
    g.add(tube(Array.from({ length: 70 }, (_, k) => {
      const t = k * 0.34 + j * 1.7;
      return new V(Math.sin(t * 1.3 + j), Math.sin(t * 0.9 + 2 * j), Math.cos(t * 1.7)).multiplyScalar(1.2 + rand(k, j) * 0.85);
    }), 0.05, fibre));
  });
  return [
    anchor(new V(-2.0, 1.4, 0.8), '#7a4ab8', 'Nuclear envelope', 'Selubung inti'),
    anchor(golden(70, 90, 2.64), '#f3dca6', 'Nuclear pore: mRNA leaves here', 'Pori inti: mRNA keluar di sini'),
    anchor(new V(0.55, 0.35, 0.85), '#e06b86', 'Nucleolus', 'Nukleolus'),
    anchor(new V(-0.9, -1.2, 1.0), '#cda86a', 'Chromatin', 'Kromatin'),
  ];
}

const BASES = { A: '#7fae6e', T: '#e8b45c', U: '#e06b86', G: '#6fb3b8', C: '#9a7ad6' };

function dna(g: THREE.Group): Anchor[] {
  const backbone = mat('#d8ae66', { metalness: 0.6, roughness: 0.2 });
  const at = (i: number, shift: number) => new V(Math.cos(i * 0.6 + shift) * 1.05, (i - 22) * 0.145, Math.sin(i * 0.6 + shift) * 1.05);
  for (const shift of [0, 2.5]) {
    g.add(tube(Array.from({ length: 45 }, (_, i) => at(i, shift)), 0.11, backbone));
    for (let i = 0; i < 45; i++) g.add(ball(0.15, backbone, at(i, shift), 16));
  }
  const pairs = [['A', 'T'], ['G', 'C'], ['T', 'A'], ['C', 'G']] as const;
  for (let i = 0; i < 45; i++) {
    const [a, b] = pairs[Math.floor(rand(i, 9) * 4)];
    const p = at(i, 0);
    const q = at(i, 2.5);
    const mid = p.clone().lerp(q, 0.5);
    g.add(tube([p, p.clone().lerp(mid, 0.96)], 0.065, mat(BASES[a])), tube([q, q.clone().lerp(mid, 0.96)], 0.065, mat(BASES[b])));
  }
  return [
    anchor(at(34, 0), '#d8ae66', 'Sugar-phosphate backbone', 'Rangka gula-fosfat'),
    anchor(at(25, 0).lerp(at(25, 2.5), 0.3), '#7fae6e', 'Base pair A–T', 'Pasangan basa A–T'),
    anchor(at(15, 0).lerp(at(15, 2.5), 0.7), '#6fb3b8', 'Base pair G–C', 'Pasangan basa G–C'),
    anchor(at(6, 2.5), '#e9cd92', 'Gene: the instruction', 'Gen: instruksinya'),
  ];
}

const strand = (i: number) => new V((i - 24) * 0.135, Math.sin(i * 0.27) * 0.8, Math.cos(i * 0.19) * 0.6);

function messenger(g: THREE.Group, length: number): void {
  const backbone = mat('#f3dca6', { metalness: 0.5 });
  g.add(tube(Array.from({ length }, (_, i) => strand(i)), 0.085, backbone));
  const letters = ['A', 'U', 'G', 'C'] as const;
  for (let i = 0; i < length; i++) {
    const tail = i > length - 13;
    const base = tail ? 'A' : letters[Math.floor(rand(i, 7) * 4)];
    const tip = strand(i).add(new V(0, Math.cos(i * 0.6) * 0.46, Math.sin(i * 0.6) * 0.46));
    g.add(tube([strand(i), tip], 0.04, mat(BASES[base])), ball(0.095, mat(BASES[base]), tip, 16));
  }
}

function rna(g: THREE.Group): Anchor[] {
  messenger(g, 48);
  return [
    anchor(strand(3), '#f3dca6', "5' end", "Ujung 5'"),
    anchor(strand(18), '#e06b86', 'Uracil replaces thymine', 'Urasil menggantikan timin'),
    anchor(strand(32), '#6fb3b8', 'Coding sequence: which gene', 'Sekuens penyandi: gen yang mana'),
    anchor(strand(43), '#7fae6e', 'Poly(A) tail', 'Ekor poli(A)'),
  ];
}

function bead(g: THREE.Group): Anchor[] {
  const centre = new V(-2.2, -0.4, 0);
  g.add(ball(1.45, mat('#b8904f', { metalness: 0.85, roughness: 0.22 }, 7), centre, 96));
  const oligo = mat('#f3dca6');
  const barcode = mat('#9a7ad6');
  const umi = mat('#6fb3b8');
  const poly = mat('#e8b45c');
  for (let i = 0; i < 90; i++) {
    const dir = golden(i, 90, 1);
    const point = (r: number) => centre.clone().addScaledVector(dir, r).add(new V(0, Math.sin(r * 7 + i) * 0.05, 0));
    g.add(tube([point(1.45), point(1.72)], 0.022, oligo), tube([point(1.72), point(1.93)], 0.034, barcode),
      tube([point(1.93), point(2.08)], 0.034, umi), tube([point(2.08), point(2.26)], 0.026, poly));
  }
  const caught = new THREE.Group();
  messenger(caught, 30);
  caught.scale.setScalar(0.72);
  caught.position.set(1.5, 0.35, 0.4);
  caught.rotation.y = Math.PI;
  g.add(caught);
  return [
    anchor(centre.clone().add(new V(0, 0, 1.46)), '#e9cd92', 'Barcoded bead: one per droplet', 'Bead berkode: satu per tetesan'),
    anchor(centre.clone().add(new V(-0.3, 1.85, 0.4)), '#9a7ad6', 'Cell barcode: which cell', 'Barcode sel: sel yang mana'),
    anchor(centre.clone().add(new V(-1.2, -1.6, 0.6)), '#6fb3b8', 'UMI: which molecule', 'UMI: molekul yang mana'),
    anchor(centre.clone().add(new V(2.2, 0, 0.3)), '#e8b45c', 'Oligo(dT) holds the tail', 'Oligo(dT) menahan ekor'),
    anchor(new V(2.1, 0.5, 0.6), '#f3dca6', 'Captured mRNA', 'mRNA tertangkap'),
  ];
}

export function createMicro(): Record<MicroKey, Scene> {
  const build = (make: (g: THREE.Group) => Anchor[]): Scene => {
    const group = new THREE.Group();
    const anchors = make(group);
    const fades = new Set<THREE.Material>();
    group.traverse((o) => { const m = (o as THREE.Mesh).material as THREE.Material | undefined; if (m) fades.add(m); });
    fades.forEach((m) => (m.userData.base = m.opacity));
    group.visible = false;
    return { group, anchors, fades: [...fades] };
  };
  return { acinus: build(acinus), cell: build(cell), nucleus: build(nucleus), dna: build(dna), rna: build(rna), bead: build(bead) };
}
