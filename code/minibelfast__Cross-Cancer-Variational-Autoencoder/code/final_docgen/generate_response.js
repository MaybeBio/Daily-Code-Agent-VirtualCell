const fs = require("fs");
const path = require("path");
const { imageSize } = require("image-size");
const {Document,Packer,Paragraph,TextRun,HeadingLevel,AlignmentType,Header,Footer,PageNumber,ImageRun} = require("docx");
const C = JSON.parse(fs.readFileSync(path.join(__dirname,"response_content.json"),"utf8"));
const actualPath = path.join(__dirname,"manuscript_lines_actual.json");
if (!fs.existsSync(actualPath)) {
  throw new Error("Actual Word-rendered line numbers are required. Build manuscript first.");
}
const LINES = JSON.parse(fs.readFileSync(actualPath,"utf8"));
const BLACK="000000", BLUE="0000CC";
function run(text,o={}){return new TextRun({text,size:o.size||22,color:o.color||BLACK,bold:!!o.bold,italics:!!o.italics,highlight:o.hl?"yellow":undefined,font:{ascii:"Times New Roman",hAnsi:"Times New Roman",eastAsia:"SimSun"}});}
function para(text,o={}){return new Paragraph({alignment:o.align||AlignmentType.JUSTIFIED,spacing:{line:300,before:o.before||0,after:o.after===undefined?70:o.after},children:[run(text,o)]});}
function lineRefs(ids){return ids.map(id=>{const x=LINES[id];if(!x)throw new Error("Missing line mapping "+id);return x.start===x.end?`${x.start}`:`${x.start}–${x.end}`;}).join("; ");}
(async()=>{
 const children=[];
 children.push(para(C.title,{bold:true,after:80}));
 children.push(para("Ms. Ref. No.: GPB-D-26-00334",{after:40}));
 children.push(para(`Revised title: ${C.manuscript}`,{after:40}));
 if(C.date) children.push(para(C.date,{after:120}));
 children.push(para("Dear Editors and Reviewers,",{after:100}));
 children.push(para(C.intro,{after:100}));
 children.push(para("Sincerely,",{after:40,align:AlignmentType.RIGHT}));
 children.push(para("The Authors",{after:120,align:AlignmentType.RIGHT}));
 let section="";
 for(const item of C.items){
  if(item.section!==section){section=item.section;children.push(new Paragraph({heading:HeadingLevel.HEADING_1,spacing:{before:260,after:120},children:[run(section,{bold:true,size:28})]}));}
  children.push(new Paragraph({heading:HeadingLevel.HEADING_2,spacing:{before:180,after:70},children:[run(item.id,{bold:true,size:24})]}));
  children.push(para(item.comment,{after:90}));
  item.response.forEach((r,i)=>children.push(para((i===0?"Response: ":"")+r,{color:BLUE,after:70})));
  if(item.quote) children.push(para("“"+item.quote+"”",{color:BLUE,italics:true,after:70}));
  if(item.lines && item.lines.length) children.push(para("Changes in the marked manuscript: lines "+lineRefs(item.lines)+".",{color:BLUE,italics:true,size:20,after:100}));
  if(item.figure==="FigureR1"){
   const img=path.join(__dirname,"../results/final/biology_stats/Figure5j_revised.png");
   const dims=imageSize(fs.readFileSync(img)),width=580,height=Math.round(width*dims.height/dims.width);
   children.push(new Paragraph({keepNext:true,spacing:{before:120,after:60},children:[run("Figure R1 | Sample-level TAM–CAF–T-cell correlations.",{bold:true,size:22})]}));
   children.push(new Paragraph({alignment:AlignmentType.CENTER,children:[new ImageRun({data:fs.readFileSync(img),transformation:{width,height},type:"png"})]}));
   children.push(para("Points represent individual samples colored by cancer type. Panels show Spearman ρ, two-sided P values, Benjamini–Hochberg q values, sample sizes, and Fisher-z 95% confidence intervals. TAM, tumor-associated macrophage; CAF, cancer-associated fibroblast; CI, confidence interval.",{size:20,after:100}));
  }
 }
 const doc=new Document({styles:{default:{document:{run:{font:{ascii:"Times New Roman",hAnsi:"Times New Roman",eastAsia:"SimSun"},size:22,color:BLACK},paragraph:{spacing:{line:300}}}}},sections:[{properties:{page:{margin:{top:1440,bottom:1440,left:1701,right:1417}}},headers:{default:new Header({children:[new Paragraph({alignment:AlignmentType.RIGHT,children:[run("Detailed response — GPB-D-26-00334",{size:18,color:"666666"})]})]})},footers:{default:new Footer({children:[new Paragraph({alignment:AlignmentType.CENTER,children:[new TextRun({children:[PageNumber.CURRENT],size:18,color:"666666"})]})]})},children}]});
 fs.writeFileSync(path.join(__dirname,"../Response_to_Reviewers_R2.docx"),await Packer.toBuffer(doc));
 console.log(`WROTE response with ${C.items.length} point-by-point items using ${fs.existsSync(actualPath)?"actual":"estimated"} line references`);
})();
