const fs = require("fs");
const path = require("path");
const {
  Document, Packer, Paragraph, TextRun, HeadingLevel, AlignmentType,
  Header, Footer, PageNumber, Math: OoxmlMath, MathRun, MathSubScript,
  MathSuperScript, MathSubSuperScript
} = require("docx");

const DIR = __dirname;
const C = JSON.parse(fs.readFileSync(path.join(DIR, "manuscript_content.json"), "utf8"));
const BLACK = "000000";
const GENES = JSON.parse(fs.readFileSync(path.join(DIR, "genes.json"), "utf8"));
const REF_ORDER = [];
const REF_NUM = {};
const seenFigures = new Set();
const seenTables = new Set();
const lineMap = {};
let estimatedLine = 0;

function citationNumbers(keys) {
  return keys.map(k => {
    if (!(k in C.references)) throw new Error("Unknown reference key: " + k);
    if (!(k in REF_NUM)) {
      REF_ORDER.push(k);
      REF_NUM[k] = REF_ORDER.length;
    }
    return REF_NUM[k];
  });
}
function compressNums(nums) {
  nums = [...nums].sort((a,b) => a-b);
  const parts = [];
  for (let i=0; i<nums.length;) {
    let j = i;
    while (j+1 < nums.length && nums[j+1] === nums[j]+1) j++;
    parts.push(j-i >= 2 ? `${nums[i]}–${nums[j]}` : (j-i === 1 ? `${nums[i]},${nums[i+1]}` : `${nums[i]}`));
    i = j+1;
  }
  return parts.join(",");
}
function replaceCitations(text) {
  return text.replace(/\{\{([^}]+)\}\}/g, (_, keys) => " [" + compressNums(citationNumbers(keys.split(","))) + "]");
}
function mkrun(text, opts={}) {
  return new TextRun({
    text, size: opts.size || 24, color: opts.color || BLACK,
    bold: !!opts.bold, italics: !!opts.italics,
    highlight: opts.hl ? "yellow" : undefined,
    superScript: !!opts.sup,
    font: {ascii: "Times New Roman", hAnsi: "Times New Roman", eastAsia: "SimSun"},
  });
}
function runs(text, opts={}) {
  text = text.replace(/Tables 1 and 2/g, "Table 1 and Table 2");
  const out = [];
  const tokens = [];
  const re = new RegExp("(Figure [1-7]\\b|Table [1-2]\\b|\\b(?:" + GENES.join("|") + ")\\b)", "g");
  let last = 0, m;
  while ((m = re.exec(text)) !== null) {
    if (m.index > last) tokens.push({text: text.slice(last, m.index)});
    tokens.push({text: m[0], special: true}); last = m.index + m[0].length;
  }
  if (last < text.length) tokens.push({text: text.slice(last)});
  for (const tok of tokens) {
    if (!tok.text) continue;
    let o = {...opts};
    if (tok.special) {
      if (/^Figure [1-7]$/.test(tok.text)) {
        if (!seenFigures.has(tok.text)) { o.bold = true; seenFigures.add(tok.text); }
      } else if (/^Table [1-2]$/.test(tok.text)) {
        if (!seenTables.has(tok.text)) { o.bold = true; seenTables.add(tok.text); }
      } else {
        o.italics = true;
      }
    }
    out.push(mkrun(tok.text, o));
  }
  if (opts.credit) {
    const names = ["Xuan-Yu Wang","Yuxin Chen","Shiqi Wang","Zisong Wang","Lihuan Luo","Xitong Ling","Xiaoping Liu"];
    const special = [];
    let remaining = text, idx = 0;
    const nr = new RegExp(names.join("|"), "g");
    while ((m = nr.exec(text)) !== null) {
      if (m.index > idx) special.push(mkrun(text.slice(idx,m.index),opts));
      special.push(mkrun(m[0],{...opts,bold:true})); idx = m.index + m[0].length;
    }
    if (idx < text.length) special.push(mkrun(text.slice(idx),opts));
    return special;
  }
  return out.length ? out : [mkrun(text,opts)];
}
function estimate(text, style) {
  const words = text.trim().split(/\s+/).filter(Boolean).length;
  const per = style === "Title" ? 8 : 12;
  estimatedLine += Math.max(1, Math.ceil(words/per));
}
function paragraph(p, marked) {
  const text = replaceCitations(p.id === "stats" ?
    p.text.replace("REF_COUNT", `${REF_ORDER.length}`) : p.text);
  lineMap[p.id] = {start: estimatedLine + 1, end: 0, text: text.slice(0,100)};
  estimate(text,p.style);
  lineMap[p.id].end = estimatedLine;
  const hl = marked && p.changed;
  const common = {children: runs(text,{hl,credit:p.id==="credit"})};
  if (p.style === "Title") return new Paragraph({alignment: AlignmentType.CENTER, spacing:{before:120,after:160,line:360}, ...common});
  if (p.style === "Authors") return new Paragraph({alignment: AlignmentType.CENTER, spacing:{after:100,line:312}, ...common});
  if (p.style === "Affiliation") return new Paragraph({alignment: AlignmentType.LEFT, spacing:{after:40,line:288}, ...common});
  if (p.style === "Meta") return new Paragraph({alignment: AlignmentType.LEFT, spacing:{after:60,line:288}, ...common});
  if (p.style === "H1") return new Paragraph({heading: HeadingLevel.HEADING_1, spacing:{before:240,after:120,line:336}, ...common});
  if (p.style === "H2") return new Paragraph({heading: HeadingLevel.HEADING_2, spacing:{before:200,after:100,line:312}, ...common});
  if (p.style === "H3") return new Paragraph({heading: HeadingLevel.HEADING_3, spacing:{before:160,after:80,line:312}, ...common});
  if (p.style === "Equation") return equation(text);
  return new Paragraph({alignment: AlignmentType.JUSTIFIED, spacing:{line:312,after:80}, ...common});
}
function mr(t) { return new MathRun(t); }
function msub(b,s) { return new MathSubScript({children:[mr(b)],subScript:[mr(s)]}); }
function msup(b,s) { return new MathSuperScript({children:[mr(b)],superScript:[mr(s)]}); }
function msubsup(b,s,p) { return new MathSubSuperScript({children:[mr(b)],subScript:[mr(s)],superScript:[mr(p)]}); }
function eqChildren(tag) {
  if (tag === "EQ1") return [msub("q","φ"),mr("("),msub("z","s"),mr(","),msub("z","c"),mr(","),msub("z","b"),mr(" | x) = "),msub("q","s"),mr("("),msub("z","s"),mr(") "),msub("q","c"),mr("("),msub("z","c"),mr(") "),msub("q","b"),mr("("),msub("z","b"),mr(")")];
  if (tag === "EQ2") return [msub("p","θ"),mr("("),msub("z","b"),mr(" | b,c) = N("),msub("μ","b,c"),mr(", "),msubsup("σ","b","2"),mr("I),  "),msub("μ","b,c"),mr(" = W("),msub("E","b"),mr(" ⊙ "),msub("E","c"),mr(")")];
  if (tag === "EQ3") return [mr("log "),msub("μ","i"),mr(" = log "),msub("ℓ","i"),mr(" + log softmax("),msub("f","sc"),mr("("),msub("z","s"),mr(","),msub("z","c"),mr(")) + λ "),mr("tanh("),msub("f","b"),mr("("),msub("z","b"),mr("))")];
  if (tag === "EQ4") return [msub("ℒ","ELBO"),mr(" = "),msub("𝔼","q"),mr(" [log p(x | "),msub("z","s"),mr(","),msub("z","c"),mr(","),msub("z","b"),mr(",ℓ)] − "),msub("w","KL"),mr(" "),msub("D","KL"),mr("(q ‖ p)")];
  return [mr("ℒ = "),msub("ℒ","ELBO"),mr(" + "),msub("λ","a"),msub("ℒ","adv"),mr(" + "),msub("λ","x"),msub("ℒ","cross"),mr(" + "),msub("λ","c"),msub("ℒ","cancer"),mr(" + "),msub("λ","r"),msub("ℒ","retain"),mr(" + "),msub("λ","s"),msub("ℒ","struct"),mr(" + "),msub("λ","o"),msub("ℒ","orth"),mr(" + "),msub("λ","b"),msub("ℒ","residual")];
}
function equation(tag) {
  const num = tag.replace("EQ","");
  return new Paragraph({alignment: AlignmentType.CENTER, spacing:{before:80,after:80,line:300},
    children:[new OoxmlMath({children:eqChildren(tag)}), mkrun(`    (${num})`,{size:22})]});
}
function refParagraph(key,index,marked) {
  return new Paragraph({alignment:AlignmentType.LEFT,spacing:{line:288,after:40},indent:{left:360,hanging:360},
    children:runs(`${index}. ${C.references[key]}`,{hl:marked && ["scvitools","scanorama","scanvi","scpoli","seurat","hest","gbm","nsclc","scstar","hcc","crc","pdac","risso","monocle"].includes(key),size:22})});
}
function legendParagraph(title,text,marked) {
  return [
    new Paragraph({spacing:{before:160,after:60,line:300},children:runs(title,{bold:true,hl:marked,size:24})}),
    new Paragraph({alignment:AlignmentType.JUSTIFIED,spacing:{line:300,after:80},children:runs(text,{hl:marked,size:22})})
  ];
}
function build(marked) {
  seenFigures.clear(); seenTables.clear();
  const children = [];
  // First pass assigns citations in true order of appearance.
  for (const p of C.paragraphs) children.push(paragraph(p,marked));
  children.push(new Paragraph({heading:HeadingLevel.HEADING_1,spacing:{before:240,after:120},
    children:runs("References",{bold:true,size:28})}));
  REF_ORDER.forEach((k,i) => children.push(refParagraph(k,i+1,marked)));
  children.push(new Paragraph({heading:HeadingLevel.HEADING_1,spacing:{before:240,after:120},
    children:runs("Figure legends",{bold:true,size:28})}));
  C.figure_legends.forEach(([t,l]) => children.push(...legendParagraph(t,l,marked)));
  C.table_legends.forEach(([t]) => children.push(new Paragraph({spacing:{before:160,after:60,line:300},children:runs(t,{bold:true,hl:marked,size:24})})));
  children.push(new Paragraph({heading:HeadingLevel.HEADING_1,spacing:{before:240,after:120},
    children:runs("Supplementary material",{bold:true,size:28})}));
  C.supplements.forEach(s => children.push(new Paragraph({spacing:{line:300,after:70},children:runs(s,{hl:marked,size:22})})));
  return new Document({
    styles:{default:{document:{run:{font:{ascii:"Times New Roman",hAnsi:"Times New Roman",eastAsia:"SimSun"},size:24,color:BLACK},paragraph:{spacing:{line:312}}}},
      heading1:{run:{font:{ascii:"Times New Roman",hAnsi:"Times New Roman"},size:28,bold:true,color:BLACK}},
      heading2:{run:{font:{ascii:"Times New Roman",hAnsi:"Times New Roman"},size:24,bold:true,color:BLACK}},
      heading3:{run:{font:{ascii:"Times New Roman",hAnsi:"Times New Roman"},size:24,italics:true,color:BLACK}}},
    sections:[{properties:{page:{margin:{top:1440,bottom:1440,left:1701,right:1417}},lineNumbers:{countBy:1,restart:"continuous"}},
      headers:{default:new Header({children:[new Paragraph({alignment:AlignmentType.RIGHT,children:[mkrun("HD-CC-VAE revised manuscript — GPB-D-26-00334",{size:18,color:"666666"})]})]})},
      footers:{default:new Footer({children:[new Paragraph({alignment:AlignmentType.CENTER,children:[new TextRun({children:[PageNumber.CURRENT],size:18,color:"666666"})]})]})},
      children}]
  });
}
(async () => {
  // Pre-scan citations so the title-page reference count is already final.
  C.paragraphs.forEach(p => replaceCitations(p.text));
  // Build marked first so citation order and line map are established once.
  const marked = build(true);
  fs.writeFileSync(path.join(DIR,"manuscript_line_estimates.json"),JSON.stringify(lineMap,null,2));
  fs.writeFileSync(path.join(DIR,"reference_order.json"),JSON.stringify(REF_ORDER,null,2));
  fs.writeFileSync(path.join(DIR,"../Manuscript_R2_marked.docx"),await Packer.toBuffer(marked));
  const clean = build(false);
  fs.writeFileSync(path.join(DIR,"../Manuscript_R2_clean.docx"),await Packer.toBuffer(clean));
  console.log(`WROTE manuscripts with ${REF_ORDER.length} references; estimated last line ${estimatedLine}`);
})();
