import type { Group } from './anatomy';
import type { MicroKey } from './micro';
import type { Lang } from './i18n';

/** Everything a chapter does to the world, plus its bilingual text. */
export interface Chapter {
  show: Partial<Record<Group, number>>;
  focus: Group[];
  pins?: Group[];
  azimuth: number;
  elevation: number;
  zoom: number;
  explode?: number;
  cut?: number;
  cloud?: { layout: number; byStudy?: number; heldOut?: number };
  micro?: MicroKey;
  act: number;
  en: [string, string];
  id: [string, string];
}

const GLAND: Partial<Record<Group, number>> = { pz: 1, tz: 1, cz: 1, afs: 1 };
const INNER: Partial<Record<Group, number>> = { ejac: 1, utricle: 1, colliculus: 1, duct: 1 };
const ghost = (o: number): Partial<Record<Group, number>> => ({ pz: o, tz: o, cz: o, afs: o });
const TRACT: Partial<Record<Group, number>> = { kidney: 1, ureter: 1, bladder: 1, neck: 1, trigone: 1, orifice: 1 };
const DUCTS: Partial<Record<Group, number>> = { vas: 1, vesicle: 1, ejac: 1 };
const NONE = {};

export const CHAPTERS: Chapter[] = [
  { act: 0, show: { ...GLAND, bladder: 1, neck: 1, trigone: 1, vesicle: 1, vas: 1, ejac: 1, ureter: 0.9 }, focus: ['pz', 'tz', 'cz', 'afs', 'vesicle', 'neck'], azimuth: 2.5, elevation: 0.16, zoom: 0.94,
    en: ['The prostate,<br><em>layer by layer.</em>', 'A real human reference anatomy, opened one layer at a time, then followed down to single cells and to the models that try to describe them.'],
    id: ['Prostat,<br><em>lapis demi lapis.</em>', 'Anatomi rujukan manusia sungguhan, dibuka selapis demi selapis, lalu diikuti sampai ke sel tunggal dan model yang mencoba menggambarkannya.'] },
  { act: 1, show: { bone: 1, ...TRACT, ...GLAND }, focus: ['bone'], pins: ['bone'], azimuth: 0, elevation: 0.3, zoom: 0.95,
    en: ['A basin<br>of <em>bone.</em>', 'Sacrum behind, pubis in front, ilium and ischium at the sides. The gland sits low and hidden, which is why it is examined from the rectum.'],
    id: ['Sebuah cawan<br>dari <em>tulang.</em>', 'Sakrum di belakang, pubis di depan, ilium dan iskium di sisi. Kelenjar ini letaknya rendah dan tersembunyi, sehingga diperiksa lewat rektum.'] },
  { act: 1, show: { bone: 0.08, ...TRACT, ...GLAND }, focus: ['kidney', 'ureter', 'bladder'], pins: ['kidney', 'ureter', 'bladder'], azimuth: -0.35, elevation: 0.05, zoom: 0.95,
    en: ['Down from<br>the <em>kidneys.</em>', 'Calyces gather urine into the renal pelvis and two ureters carry it down. When the outlet stays blocked, pressure travels back up this road.'],
    id: ['Turun dari<br><em>ginjal.</em>', 'Kaliks mengumpulkan urin ke pelvis renalis dan dua ureter membawanya turun. Bila jalan keluar terus tersumbat, tekanan merambat balik lewat jalur ini.'] },
  { act: 1, show: { bladder: 0.55, neck: 1, trigone: 1, orifice: 1, ureter: 0.5, ...GLAND }, focus: ['bladder', 'neck', 'trigone'], pins: ['bladder', 'trigone', 'orifice', 'neck'], azimuth: 0.75, elevation: 0.42, zoom: 1,
    en: ['The reservoir<br>and its <em>floor.</em>', 'The dome stretches, the trigone does not. Two ureteral orifices open into it and the neck leads straight into the prostate.'],
    id: ['Penampung<br>dan <em>dasarnya.</em>', 'Kubah meregang, trigonum tidak. Dua muara ureter bermuara di sana dan leher kandung kemih langsung masuk ke prostat.'] },
  { act: 1, show: { bladder: 0.12, ...DUCTS, ...ghost(0.55) }, focus: ['vas', 'vesicle', 'ejac'], pins: ['vas', 'vesicle', 'ejac'], azimuth: 2.55, elevation: 0.3, zoom: 0.95,
    en: ['Behind<br>the <em>gland.</em>', 'Vas deferens and seminal vesicle meet to form the ejaculatory ducts, which pierce the prostate from above and behind.'],
    id: ['Di belakang<br><em>kelenjar.</em>', 'Vas deferens dan vesikula seminalis bertemu membentuk duktus ejakulatorius, yang menembus prostat dari atas belakang.'] },
  { act: 2, show: { ...GLAND }, focus: ['pz', 'tz', 'cz', 'afs'], pins: ['cz', 'pz', 'afs'], azimuth: 0.6, elevation: 0.2, zoom: 1.05,
    en: ['One gland,<br>about a <em>walnut.</em>', 'Base against the bladder, apex pointing down. Drag to turn it. What looks like one organ is four tissues with different fates.'],
    id: ['Satu kelenjar,<br>sebesar <em>kenari.</em>', 'Basis menempel pada kandung kemih, apeks menghadap ke bawah. Seret untuk memutar. Yang tampak satu organ sebenarnya empat jaringan dengan nasib berbeda.'] },
  { act: 2, show: { ...GLAND, ...INNER }, explode: 1, focus: ['pz', 'tz', 'cz', 'afs'], pins: ['pz', 'tz', 'cz', 'afs'], azimuth: 0.35, elevation: 0.45, zoom: 0.72,
    en: ['Now it<br><em>comes apart.</em>', 'The zonal anatomy described by McNeal: peripheral, central, transition, and the anterior fibromuscular stroma. Pick a name to isolate it.'],
    id: ['Sekarang<br><em>diurai.</em>', 'Anatomi zona menurut McNeal: perifer, sentral, transisional, dan stroma fibromuskular anterior. Pilih nama untuk mengisolasinya.'] },
  { act: 2, show: { pz: 1, tz: 0.08, cz: 0.08, afs: 0.08 }, explode: 0.45, focus: ['pz'], pins: ['pz'], azimuth: 2.7, elevation: 0.18, zoom: 0.9,
    en: ['The peripheral<br><em>zone.</em>', 'About 70% of glandular tissue in a young adult, wrapping the back and sides. Most adenocarcinomas start here, within reach of a finger.'],
    id: ['Zona<br><em>perifer.</em>', 'Sekitar 70% jaringan kelenjar pada dewasa muda, membungkus belakang dan samping. Sebagian besar adenokarsinoma berasal dari sini, terjangkau jari.'] },
  { act: 2, show: { pz: 0.1, tz: 1, cz: 0.08, afs: 0.08, ...INNER }, focus: ['tz'], pins: ['tz'], azimuth: 0.2, elevation: 0.35, zoom: 0.62,
    en: ['Where BPH<br><em>begins.</em>', 'The transition zone is only about 5 to 10% of a young gland, yet it sits around the urethra. Benign nodules grow here and squeeze the stream.'],
    id: ['Tempat BPH<br><em>bermula.</em>', 'Zona transisional hanya sekitar 5 sampai 10% kelenjar muda, tetapi melingkari uretra. Nodul jinak tumbuh di sini dan menjepit aliran.'] },
  { act: 2, show: { pz: 0.09, tz: 0.09, cz: 1, afs: 0.06, ejac: 1 }, explode: 0.2, focus: ['cz'], pins: ['cz', 'ejac'], azimuth: 2.4, elevation: 0.6, zoom: 0.8,
    en: ['The central<br><em>zone.</em>', 'About a quarter of the glandular tissue, a cone at the base that surrounds the ejaculatory ducts.'],
    id: ['Zona<br><em>sentral.</em>', 'Sekitar seperempat jaringan kelenjar, berbentuk kerucut di basis yang mengelilingi duktus ejakulatorius.'] },
  { act: 2, show: { pz: 0.1, tz: 0.1, cz: 0.1, afs: 1 }, explode: 0.5, focus: ['afs'], pins: ['afs'], azimuth: -0.5, elevation: 0.15, zoom: 0.85,
    en: ['The front<br><em>shield.</em>', 'The anterior fibromuscular stroma holds smooth muscle and fibrous tissue, with almost no glands.'],
    id: ['Perisai<br><em>depan.</em>', 'Stroma fibromuskular anterior berisi otot polos dan jaringan fibrosa, hampir tanpa kelenjar.'] },
  { act: 2, show: { ...ghost(0.07), ...INNER }, focus: ['ejac', 'utricle', 'duct'], pins: ['utricle', 'colliculus', 'duct', 'ejac'], azimuth: 0.15, elevation: 0.12, zoom: 0.95,
    en: ['The inner<br><em>channels.</em>', 'With the zones made glass, the utricle, the seminal colliculus, the prostatic ducts and the ejaculatory ducts appear.'],
    id: ['Saluran<br><em>di dalam.</em>', 'Saat zona dibuat bening, tampak utrikulus, kolikulus seminalis, duktus prostatikus, dan duktus ejakulatorius.'] },
  { act: 2, show: { ...GLAND, ...INNER }, cut: 1, focus: ['pz', 'tz', 'cz', 'afs'], pins: ['tz', 'pz'], azimuth: 1.35, elevation: 0.08, zoom: 1.05,
    en: ['A clean<br><em>section.</em>', 'A cutting plane passes through the gland. Move the slider to choose the depth and see how the zones nest around one another.'],
    id: ['Satu irisan<br><em>bersih.</em>', 'Bidang potong melewati kelenjar. Geser pengatur untuk memilih kedalaman dan lihat bagaimana zona saling membungkus.'] },
  { act: 3, show: NONE, focus: ['tz'], micro: 'acinus', azimuth: 0.0, elevation: 0.12, zoom: 1.0,
    en: ['Inside a<br><em>gland unit.</em>', 'Zones are built of acini: folded secretory epithelium on a layer of basal cells, held by smooth muscle and fed by capillaries. In BPH both glands and stroma multiply. Schematic, not to scale.'],
    id: ['Di dalam satu<br><em>unit kelenjar.</em>', 'Zona tersusun dari asinus: epitel sekretorik berlipat di atas lapisan sel basal, ditopang otot polos dan dialiri kapiler. Pada BPH kelenjar dan stroma sama-sama bertambah. Skematis, tidak berskala.'] },
  { act: 3, show: NONE, focus: ['tz'], micro: 'cell', azimuth: 0.25, elevation: 0.15, zoom: 1.0,
    en: ['One single<br><em>cell.</em>', 'A luminal cell, opened. It makes prostate-specific antigen from the gene KLK3. Single-cell sequencing measures each such cell on its own, instead of averaging the whole tissue.'],
    id: ['Satu<br><em>sel.</em>', 'Sebuah sel luminal yang dibuka. Ia membuat prostate-specific antigen dari gen KLK3. Sekuensing sel tunggal mengukur tiap sel sendiri-sendiri, bukan rata-rata seluruh jaringan.'] },
  { act: 3, show: NONE, focus: ['tz'], micro: 'nucleus', azimuth: -0.2, elevation: 0.2, zoom: 1.0,
    en: ['Into the<br><em>nucleus.</em>', 'The genome is packed here as chromatin. Every cell carries the same genes; what differs is which of them are being read.'],
    id: ['Masuk ke<br><em>inti.</em>', 'Genom dikemas di sini sebagai kromatin. Setiap sel membawa gen yang sama; yang berbeda adalah gen mana yang sedang dibaca.'] },
  { act: 3, show: NONE, focus: ['tz'], micro: 'dna', azimuth: 0.6, elevation: 0.08, zoom: 1.0,
    en: ['The<br><em>double helix.</em>', 'Two strands held by base pairs, A with T and G with C. A gene is a stretch of this sequence, copied into RNA when the cell needs it.'],
    id: ['Heliks<br><em>ganda.</em>', 'Dua untai yang diikat pasangan basa, A dengan T dan G dengan C. Gen adalah satu ruas urutan ini, disalin menjadi RNA saat sel membutuhkannya.'] },
  { act: 3, show: NONE, focus: ['tz'], micro: 'rna', azimuth: 0.15, elevation: 0.2, zoom: 1.05,
    en: ['The message:<br><em>mRNA.</em>', 'One strand, with uracil in place of thymine and a tail of adenines. Counting these messages per gene is what single-cell RNA sequencing does.'],
    id: ['Pesannya:<br><em>mRNA.</em>', 'Satu untai, dengan urasil menggantikan timin dan ekor adenin. Menghitung pesan ini per gen adalah inti sekuensing RNA sel tunggal.'] },
  { act: 3, show: NONE, focus: ['tz'], micro: 'bead', azimuth: 0.0, elevation: 0.15, zoom: 1.0,
    en: ['Caught and<br><em>counted.</em>', 'In droplet sequencing each cell meets one bead. The poly(A) tail binds the bead, which tags the molecule with a cell barcode and a molecular identifier. The result is a table of cells by genes.'],
    id: ['Ditangkap dan<br><em>dihitung.</em>', 'Pada sekuensing berbasis tetesan, tiap sel bertemu satu bead. Ekor poli(A) menempel pada bead, yang memberi molekul itu barcode sel dan penanda molekul. Hasilnya tabel sel kali gen.'] },
  { act: 4, show: NONE, focus: ['pz', 'tz', 'cz', 'afs'], cloud: { layout: 1 }, azimuth: 0.4, elevation: 0.1, zoom: 0.34,
    en: ['From tissue<br>to <em>cells.</em>', '{cells} cells of benign hyperplasia tissue from {donors} donors and {series} public series. Their positions here are computed from gene expression, not from the organ.'],
    id: ['Dari jaringan<br>ke <em>sel.</em>', '{cells} sel jaringan hiperplasia jinak dari {donors} donor dan {series} seri publik. Posisinya di sini dihitung dari ekspresi gen, bukan letak di organ.'] },
  { act: 4, show: NONE, focus: ['pz'], cloud: { layout: 1, byStudy: 1 }, azimuth: 1.2, elevation: 0.35, zoom: 0.34,
    en: ['Five studies,<br>one <em>organ.</em>', 'Colour now shows the study of origin. Series that share donors were merged, so no donor sits on both sides of a test.'],
    id: ['Lima studi,<br>satu <em>organ.</em>', 'Warna kini menunjukkan studi asal. Seri yang berbagi donor digabung, jadi tidak ada donor di dua sisi pengujian.'] },
  { act: 5, show: NONE, focus: ['pz'], cloud: { layout: 0 }, azimuth: 1.9, elevation: 0.12, zoom: 0.34,
    en: ['The plain<br><em>baseline.</em>', 'Principal components of variable genes, no pretraining. Macro-F1 {pcaI} within donor cross-validation and {pcaE} on the unseen study.'],
    id: ['Pembanding<br><em>sederhana.</em>', 'Komponen utama gen paling bervariasi, tanpa prapelatihan. Macro-F1 {pcaI} pada validasi silang antar donor dan {pcaE} pada studi yang belum dilihat.'] },
  { act: 5, show: NONE, focus: ['pz'], cloud: { layout: 1 }, azimuth: 2.5, elevation: 0.25, zoom: 0.34,
    en: ['Studies pulled<br><em>together.</em>', 'Harmony raises study mixing from {pcaM} to {harmonyM}. Macro-F1 is {harmonyI} within and {harmonyE} on the unseen study.'],
    id: ['Studi dirapatkan<br><em>bersama.</em>', 'Harmony menaikkan pencampuran studi dari {pcaM} menjadi {harmonyM}. Macro-F1 {harmonyI} di dalam dan {harmonyE} pada studi luar.'] },
  { act: 5, show: NONE, focus: ['pz'], cloud: { layout: 2 }, azimuth: 3.1, elevation: 0.1, zoom: 0.34,
    en: ['A variational<br><em>model.</em>', 'scVI treats every library as a batch. Macro-F1 is {scviI} within and {scviE} on the unseen study.'],
    id: ['Model<br><em>variasional.</em>', 'scVI memperlakukan tiap library sebagai batch. Macro-F1 {scviI} di dalam dan {scviE} pada studi luar.'] },
  { act: 5, show: NONE, focus: ['pz'], cloud: { layout: 3 }, azimuth: 3.7, elevation: 0.22, zoom: 0.34,
    en: ['A foundation<br>model, <em>untuned.</em>', 'Geneformer V1 10M, used as released. Macro-F1 falls to {gfI} within and {gfE} on the unseen study.'],
    id: ['Model fondasi<br>tanpa <em>penalaan.</em>', 'Geneformer V1 10M dipakai apa adanya. Macro-F1 turun menjadi {gfI} di dalam dan {gfE} pada studi luar.'] },
  { act: 5, show: NONE, focus: ['pz'], cloud: { layout: 3, byStudy: 1 }, azimuth: 4.3, elevation: 0.4, zoom: 0.34,
    en: ['It follows the<br><em>study.</em>', 'The same Geneformer layout coloured by study. Cells still gather by where they were processed. This negative result is reported as one.'],
    id: ['Ia mengikuti<br><em>studi.</em>', 'Susunan Geneformer yang sama, diwarnai menurut studi. Sel masih berkumpul menurut tempat prosesnya. Hasil negatif ini dilaporkan apa adanya.'] },
  { act: 5, show: NONE, focus: ['pz'], cloud: { layout: 3, heldOut: 1 }, azimuth: 4.9, elevation: 0.15, zoom: 0.34,
    en: ['The study it<br>never <em>saw.</em>', 'Only the {s5} cells of study S5 stay lit. It used a different platform and took no part in fitting any classifier.'],
    id: ['Studi yang tak<br>pernah <em>dilihat.</em>', 'Hanya {s5} sel studi S5 yang tetap menyala. Platformnya berbeda dan tidak ikut melatih pengklasifikasi apa pun.'] },
  { act: 6, show: { bone: 0.16, ...TRACT, ...DUCTS, ...GLAND }, focus: ['bone'], azimuth: 6.78, elevation: 0.14, zoom: 0.82,
    en: ['Everything<br>back in <em>place.</em>', 'Scroll up and the sequence runs backwards. Scroll on to put your own representation through the same test.'],
    id: ['Semua kembali<br>ke <em>tempatnya.</em>', 'Gulir ke atas, urutannya berbalik. Gulir terus untuk menguji representasi Anda dengan protokol yang sama.'] },
];

export const ACTS: Record<Lang, string[]> = {
  en: ['Overture', 'Surroundings', 'Zones', 'Down to the molecule', 'Cells', 'Methods', 'Return'],
  id: ['Pembuka', 'Sekitar', 'Zona', 'Sampai molekul', 'Sel', 'Metode', 'Kembali'],
};

export const NAMES: Record<Lang, Record<Group, string>> = {
  en: { bone: 'Bony pelvis', kidney: 'Calyces and renal pelvis', ureter: 'Ureter', bladder: 'Bladder', neck: 'Bladder neck', trigone: 'Trigone', orifice: 'Ureteral orifice', vas: 'Vas deferens', vesicle: 'Seminal vesicle', ejac: 'Ejaculatory duct', utricle: 'Prostatic utricle', colliculus: 'Seminal colliculus', duct: 'Prostatic ducts', apex: 'Apex', base: 'Base', pz: 'Peripheral zone', tz: 'Transition zone', cz: 'Central zone', afs: 'Fibromuscular stroma' },
  id: { bone: 'Tulang panggul', kidney: 'Kaliks dan pelvis renalis', ureter: 'Ureter', bladder: 'Kandung kemih', neck: 'Leher kandung kemih', trigone: 'Trigonum', orifice: 'Muara ureter', vas: 'Vas deferens', vesicle: 'Vesikula seminalis', ejac: 'Duktus ejakulatorius', utricle: 'Utrikulus prostatikus', colliculus: 'Kolikulus seminalis', duct: 'Duktus prostatikus', apex: 'Apeks', base: 'Basis', pz: 'Zona perifer', tz: 'Zona transisional', cz: 'Zona sentral', afs: 'Stroma fibromuskular' },
};

/** Short dossier shown when one structure is isolated. */
export const FACTS: Partial<Record<Group, Record<Lang, string>>> = {
  pz: { en: 'Back and sides. Main site of adenocarcinoma and of prostatitis.', id: 'Belakang dan samping. Lokasi utama adenokarsinoma dan prostatitis.' },
  tz: { en: 'Two lobes beside the urethra above the colliculus. Origin of benign hyperplasia.', id: 'Dua lobus di sisi uretra, di atas kolikulus. Asal hiperplasia jinak.' },
  cz: { en: 'Cone at the base around the ejaculatory ducts. Rarely the origin of cancer.', id: 'Kerucut di basis mengelilingi duktus ejakulatorius. Jarang menjadi asal kanker.' },
  afs: { en: 'Muscle and fibrous tissue at the front. Almost no glands.', id: 'Otot dan jaringan fibrosa di depan. Hampir tanpa kelenjar.' },
  bone: { en: 'Hip bones, sacrum and coccyx form the ring that shelters the gland.', id: 'Tulang pinggul, sakrum, dan koksigis membentuk cincin pelindung kelenjar.' },
  kidney: { en: 'Minor calyces join into major calyces, then the renal pelvis.', id: 'Kaliks minor bergabung menjadi kaliks mayor, lalu pelvis renalis.' },
  ureter: { en: 'A muscular tube that moves urine by peristalsis.', id: 'Saluran berotot yang mendorong urin dengan peristaltik.' },
  bladder: { en: 'A muscular reservoir. Long obstruction thickens its wall.', id: 'Penampung berotot. Obstruksi lama menebalkan dindingnya.' },
  neck: { en: 'Smooth muscle at the outlet, continuous with the prostatic urethra.', id: 'Otot polos di muara keluar, bersambung ke uretra prostatika.' },
  trigone: { en: 'Smooth triangle between the two ureteral orifices and the neck.', id: 'Segitiga licin di antara dua muara ureter dan leher.' },
  orifice: { en: 'Slit openings that close as the bladder fills, preventing reflux.', id: 'Muara berbentuk celah yang menutup saat kandung kemih terisi, mencegah refluks.' },
  vas: { en: 'Carries sperm from the epididymis to the ejaculatory duct.', id: 'Membawa sperma dari epididimis ke duktus ejakulatorius.' },
  vesicle: { en: 'Coiled gland that supplies most of the seminal fluid volume.', id: 'Kelenjar berkelok penghasil sebagian besar volume cairan semen.' },
  ejac: { en: 'Union of vas and vesicle, opening beside the utricle.', id: 'Gabungan vas dan vesikula, bermuara di sisi utrikulus.' },
  utricle: { en: 'A small blind pouch, remnant of the Müllerian ducts.', id: 'Kantung buntu kecil, sisa duktus Müller.' },
  colliculus: { en: 'The ridge on the urethral floor, a landmark in transurethral surgery.', id: 'Tonjolan di dasar uretra, patokan pada bedah transuretra.' },
  duct: { en: 'Fine ducts draining the acini into the urethra.', id: 'Saluran halus yang mengalirkan sekret asinus ke uretra.' },
};
