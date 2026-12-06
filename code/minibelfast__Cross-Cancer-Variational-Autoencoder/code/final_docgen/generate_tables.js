const fs = require("fs");
const path = require("path");
const {Document,Packer,Paragraph,TextRun,Table,TableRow,TableCell,WidthType,BorderStyle,ShadingType,AlignmentType,PageOrientation} = require("docx");
const C = JSON.parse(fs.readFileSync(path.join(__dirname,"tables_content.json"),"utf8"));
const NB = {style:BorderStyle.NONE};
const black = "000000";
function run(text,bold=false,size=18){return new TextRun({text:String(text),size,bold,font:{ascii:"Times New Roman",hAnsi:"Times New Roman"},color:black});}
function cell(text,header=false,nColumns){
  return new TableCell({
    width:{size:100/nColumns,type:WidthType.PERCENTAGE},
    margins:{top:45,bottom:45,left:65,right:65},
    borders:{top:NB,bottom:header?{style:BorderStyle.SINGLE,size:4,color:black}:NB,left:NB,right:NB},
    shading:{type:ShadingType.CLEAR,fill:header?"F2F2F2":"FFFFFF"},
    children:[new Paragraph({alignment:header?AlignmentType.CENTER:AlignmentType.LEFT,spacing:{line:240,after:0},children:[run(text,header,16)]})]
  });
}
function makeTable(spec,landscape=false){
  const rows=[];
  rows.push(new TableRow({tableHeader:true,cantSplit:true,children:spec.headers.map(h=>cell(h,true,spec.headers.length))}));
  spec.rows.forEach(r=>rows.push(new TableRow({cantSplit:true,children:r.map(v=>cell(v,false,spec.headers.length))})));
  return new Table({width:{size:100,type:WidthType.PERCENTAGE},alignment:AlignmentType.CENTER,
    borders:{top:{style:BorderStyle.SINGLE,size:6,color:black},bottom:{style:BorderStyle.SINGLE,size:6,color:black},left:NB,right:NB,insideHorizontal:NB,insideVertical:NB},rows});
}
async function generate(key,filename,landscape=false){
  const spec=C[key];
  const doc=new Document({styles:{default:{document:{run:{font:{ascii:"Times New Roman",hAnsi:"Times New Roman"},size:20,color:black},paragraph:{spacing:{line:276}}}}},
    sections:[{properties:{page:{size:landscape?{width:16838,height:11906,orientation:PageOrientation.LANDSCAPE}:undefined,margin:{top:1000,bottom:1000,left:900,right:900}}},
      children:[new Paragraph({keepNext:true,spacing:{after:100,line:300},children:[run(spec.title,true,22)]}),makeTable(spec,landscape),
        new Paragraph({alignment:AlignmentType.JUSTIFIED,spacing:{before:100,line:276},children:[run("Note: "+spec.note,false,18)]})]}]});
  fs.writeFileSync(path.join(__dirname,"..",filename),await Packer.toBuffer(doc));
}
(async()=>{await generate("table1","Table1_Method_hyperparameters.docx",true);await generate("table2","Table2_Real_five_seed.docx",true);console.log("WROTE main tables");})();
