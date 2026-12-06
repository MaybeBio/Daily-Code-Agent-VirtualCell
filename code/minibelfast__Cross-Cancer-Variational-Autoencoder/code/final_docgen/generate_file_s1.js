const fs = require("fs");
const path = require("path");
const {Document,Packer,Paragraph,TextRun,HeadingLevel,AlignmentType,Header,Footer,PageNumber,Table,TableRow,TableCell,WidthType,BorderStyle,ShadingType} = require("docx");
const C = JSON.parse(fs.readFileSync(path.join(__dirname,"file_s1_content.json"),"utf8"));
const REF_ORDER = JSON.parse(fs.readFileSync(path.join(__dirname,"reference_order.json"),"utf8"));
const BLACK="000000", NB={style:BorderStyle.NONE};
const GENES = JSON.parse(fs.readFileSync(path.join(__dirname,"genes.json"),"utf8"));
const GENE_RE = new RegExp("\\b(" + GENES.join("|") + ")\\b","g");
function runs(text,o={}){const out=[];let last=0,m;GENE_RE.lastIndex=0;while((m=GENE_RE.exec(text))!==null){if(m.index>last)out.push(run(text.slice(last,m.index),o));out.push(run(m[0],{...o,italics:true}));last=m.index+m[0].length;}if(last<text.length)out.push(run(text.slice(last),o));return out.length?out:[run(text,o)];}
function cite(text){return text.replace(/\{\{([^}]+)\}\}/g,(_,keys)=>" ["+keys.split(",").map(k=>REF_ORDER.indexOf(k)+1).sort((a,b)=>a-b).join(",")+"]");}
function run(text,o={}){return new TextRun({text,size:o.size||22,color:BLACK,bold:!!o.bold,italics:!!o.italics,font:{ascii:"Times New Roman",hAnsi:"Times New Roman",eastAsia:"SimSun"}});}
function para(p){const text=cite(p.text),o={bold:p.style.startsWith("H"),italics:p.style==="H3",size:p.style==="H1"?28:24};
 const props={spacing:{line:312,before:p.style.startsWith("H")?200:0,after:80},children:runs(text,o)};
 if(p.style.startsWith("H")) props.heading=p.style==="H1"?HeadingLevel.HEADING_1:p.style==="H2"?HeadingLevel.HEADING_2:HeadingLevel.HEADING_3;
 else props.alignment=AlignmentType.JUSTIFIED;
 if(p.style==="Equation"){props.alignment=AlignmentType.CENTER;props.children=[run(equationText(p.text),{size:22})];}
 return new Paragraph(props);}
function equationText(tag){return {
 EQ1:"qφ(zs,zc,zb | x) = qs(zs) qc(zc) qb(zb)    (1)",
 EQ2:"pθ(zb | b,c) = N(μb,c, σb²I);   μb,c = W(Eb ⊙ Ec)    (2)",
 EQ3:"log μi = log ℓi + log-softmax(fsc(zs,zc)) + λ tanh(fb(zb))    (3)",
 EQ4:"ℒELBO = 𝔼q[log p(x | zs,zc,zb,ℓ)] − wKL DKL(q ‖ p)    (4)",
 EQ5:"ℒ = ℒELBO + λaℒadv + λxℒcross + λcℒcancer + λrℒretain + λsℒstruct + λoℒorth + λbℒresidual    (5)"}[tag] || tag;}
function cell(text,header=false){return new TableCell({width:{size:50,type:WidthType.PERCENTAGE},margins:{top:50,bottom:50,left:80,right:80},borders:{top:NB,bottom:header?{style:BorderStyle.SINGLE,size:4,color:BLACK}:NB,left:NB,right:NB},shading:{type:ShadingType.CLEAR,fill:header?"F2F2F2":"FFFFFF"},children:[new Paragraph({spacing:{line:264,after:0},children:runs(text,{size:19,bold:header})})]});}
function table(spec){const rows=[new TableRow({tableHeader:true,cantSplit:true,children:spec.headers.map(h=>cell(h,true))})];spec.rows.forEach(r=>rows.push(new TableRow({cantSplit:true,children:r.map(v=>cell(v))})));
 return [new Paragraph({keepNext:true,spacing:{before:180,after:80},children:[run(spec.title,{bold:true,size:22})]}),new Table({width:{size:100,type:WidthType.PERCENTAGE},borders:{top:{style:BorderStyle.SINGLE,size:6,color:BLACK},bottom:{style:BorderStyle.SINGLE,size:6,color:BLACK},left:NB,right:NB,insideHorizontal:NB,insideVertical:NB},rows})];}
(async()=>{const children=[new Paragraph({alignment:AlignmentType.CENTER,spacing:{after:160,line:360},children:[run("File S1 | Supplementary methods and complete analysis protocol",{bold:true,size:30})]}),...C.paragraphs.map(para)];C.tables.forEach(t=>children.push(...table(t)));
 const doc=new Document({styles:{default:{document:{run:{font:{ascii:"Times New Roman",hAnsi:"Times New Roman",eastAsia:"SimSun"},size:22,color:BLACK},paragraph:{spacing:{line:312}}}}},sections:[{properties:{page:{margin:{top:1440,bottom:1440,left:1701,right:1417}},lineNumbers:{countBy:1,restart:"continuous"}},headers:{default:new Header({children:[new Paragraph({alignment:AlignmentType.RIGHT,children:[run("File S1 — GPB-D-26-00334",{size:18})]})]})},footers:{default:new Footer({children:[new Paragraph({alignment:AlignmentType.CENTER,children:[new TextRun({children:[PageNumber.CURRENT],size:18})]})]})},children}]});
 fs.writeFileSync(path.join(__dirname,"../FileS1_Supplementary_Methods.docx"),await Packer.toBuffer(doc));console.log("WROTE File S1");})();
