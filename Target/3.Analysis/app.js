"use strict";
const $=id=>document.getElementById(id);
const allRows=JSON.parse($("data").textContent);
const mainRows=JSON.parse($("main-data").textContent);
let mainOnly=true,rows=mainRows;
const views={all:"全部靶向",v5_and_primer:"v5 + 226 共检",v5_only:"仅常规 v5",primer_only:"仅 226 专项"};
const sourceLabels={v5_and_primer:"v5 + 226 共检",v5_only:"仅常规 v5",primer_only:"仅 226 专项"};
const esc=s=>String(s??"").replace(/[&<>"']/g,c=>({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"}[c]));
const fmt=n=>n==null?"—":Number(n).toLocaleString("en-US");
const tally=(r,key)=>key==="all"||r.source_class===key;
const normalize=s=>s.toLowerCase().replace(/[,，]/g,"");
const primerFrag=r=>r.primer.length?Math.max(...r.primer.map(x=>Number(x.supporting_fragments))):null;
const primerUmi=r=>r.primer.length?Math.max(...r.primer.map(x=>Number(x.quality_aware_corrected_umi_families))):null;
const sortVal=(r,k)=>k==="v5_frag"?(r.v5?.fragments??r.v5?.reads?.[2]??-1):k==="v5_umi"?(r.v5?.umi?.[2]??-1):k==="primer_frag"?(primerFrag(r)??-1):(primerUmi(r)??-1);
for(const r of [...allRows,...mainRows])r.search=normalize([r.sample,...r.genes,r.hpv,r.ref,r.hpv+":"+r.hpv_pos,r.chrom+":"+r.human_pos].join(" "));
let page=0,open=-1,shown=[],buttons=[];
function setMode(){
  rows=mainOnly?mainRows:allRows;
  $("main-switch").setAttribute("aria-pressed",String(mainOnly));
  $("main-switch").textContent="MAIN 筛选："+(mainOnly?"开启":"关闭");
  $("main-note").textContent=mainOnly?
    "MAIN 门槛：常规 v5 50 bp 独立片段 ≥3 且校正 UMI ≥2；226 专项人端 ≥50 bp、独立片段 ≥3 且校正 UMI ≥2。":
    "展示全部具备 50 bp 合格支持的靶向断点（常规 v5 50 bp 读数 >0 或 226 专项人端 ≥50 bp）。";
  for(const id of ["view","tabs","cards"])$(id).replaceChildren();
  buttons=[];
  for(const [key,label] of Object.entries(views)){
    const count=rows.filter(r=>tally(r,key)).length;
    const opt=new Option(label+" · "+fmt(count),key);
    $("view").add(opt);
    const btn=document.createElement("button");
    btn.textContent=opt.text;
    btn.onclick=()=>{switchView(key);$("records").scrollIntoView({block:"start"})};
    $("tabs").append(btn);buttons.push([key,btn]);
    const tile=document.createElement("div");
    tile.className="card"+(key==="all"?" emphasized":"");
    tile.innerHTML="<div>"+label+"</div><strong>"+fmt(count)+"</strong>";$("cards").append(tile);
  }
  switchView("all");
}
function switchView(key){
  $("view").value=key;
  $("sample").replaceChildren(new Option("全部样本",""),...[...new Set(rows.filter(r=>tally(r,key)).map(r=>r.sample))]
    .sort((a,b)=>a.localeCompare(b,"zh",{numeric:true})).map(id=>new Option(id,id)));
  $("query").value="";
  $("sort").value=key==="primer_only"?"primer_frag":"v5_frag";
  for(const [name,button] of buttons)button.setAttribute("aria-pressed",String(name===key));
  update();
}
function update(){
  const key=$("view").value,id=$("sample").value,sort=$("sort").value;
  const terms=normalize($("query").value).trim().split(/\s+/).filter(Boolean);
  shown=rows.filter(r=>tally(r,key)&&(!id||r.sample===id)&&terms.every(t=>r.search.includes(t)));
  shown.sort((a,b)=>sort==="sample"?a.sample.localeCompare(b.sample,"zh",{numeric:true}):
    sortVal(b,sort)-sortVal(a,sort)||(primerFrag(b)??-1)-(primerFrag(a)??-1));
  page=0;open=-1;draw();
}
function details(r){
  const v5=r.v5?`<section><strong>常规 v5</strong><p>30 / 40 / 50 bp reads · ${r.v5.reads.map(fmt).join(" / ")}</p><p>30 / 40 / 50 bp 校正 UMI · ${r.v5.umi.map(fmt).join(" / ")}</p><p>独立片段 ${fmt(r.v5.fragments)} · 低质量归并 UMI ${fmt(r.v5.low_quality_umi_attached_50bp)}</p><p><span class='dna'>${esc(r.v5.seq.filter(Boolean).join(" | ")||"—")}</span></p><p>${esc(r.v5.ids)}</p></section>`:"";
  const sp=r.primer.map(x=>`<p>${esc(x.event_id)} · 片段 ${fmt(x.supporting_fragments)} · 原始读端 ${fmt(x.raw_read_end_support)} · 拼接片段 ${fmt(x.merged_qc_support)} · 校正 UMI ${fmt(x.quality_aware_corrected_umi_families)} · 人端精确匹配 ${fmt(x.human_exact_match_bases)} bp</p>`+
    (x.junction_hpv_20nt?`<p class='dna'>${esc([x.junction_hpv_20nt,x.junction_gap_nt,x.junction_human_20nt].join(" | "))}</p><p>HPV 模板 ${esc(x.junction_hpv_template_nt)} · 预览支持片段 ${fmt(x.junction_preview_supporting_fragments)}</p>`:"")).join("");
  return `<tr class='expand'><td colspan='10'><div class='detail-grid'>${v5}${sp?`<section><strong>HPV16:226 引物锚定候选</strong>${sp}</section>`:""}</div><p>断点方向 ${esc(r.sides.join(" / "))}</p></td></tr>`;
}
function draw(){
  const size=25,start=page*size;
  $("status").textContent=views[$("view").value]+" · "+fmt(shown.length)+" 条符合条件";
  $("rows").innerHTML=shown.slice(start,start+size).map((r,i)=>{
    const index=start+i;
    const color=r.source_class==="v5_and_primer"?"shared":r.source_class==="primer_only"?"primer":"";
    return `<tr><td><button class='event-toggle' data-row='${index}' aria-expanded='${index===open}'>${esc(r.sample)}</button></td>`+
      `<td class='locus'>${esc(r.hpv+":"+r.hpv_pos)}</td><td class='locus'>${esc(r.chrom+":"+fmt(r.human_pos))}</td>`+
      `<td>${esc(r.genes.join(" / ")||"—")}</td><td class='num'>${fmt(r.v5?.reads?.[2])}</td><td class='num'>${fmt(r.v5?.fragments)}</td><td class='num'>${fmt(r.v5?.umi?.[2])}</td>`+
      `<td class='num'>${fmt(primerFrag(r))}</td><td class='num'>${fmt(primerUmi(r))}</td>`+
      `<td><span class='label ${color}'>${esc(sourceLabels[r.source_class]||r.source_class)}</span></td></tr>`+(index===open?details(r):"");
  }).join("")||"<tr><td colspan='10'>当前筛选没有结果。</td></tr>";
  $("page").textContent=shown.length?fmt(start+1)+"–"+fmt(Math.min(start+size,shown.length))+" / "+fmt(shown.length):"0 条";
  $("prev").disabled=!page;$("next").disabled=start+size>=shown.length;$("download").disabled=!shown.length;
}
$("view").onchange=()=>switchView($("view").value);
$("clear").onclick=()=>switchView($("view").value);
for(const id of ["sample","sort"])$(id).onchange=update;
$("query").oninput=update;
$("prev").onclick=()=>{page--;open=-1;draw()};
$("next").onclick=()=>{page++;open=-1;draw()};
$("rows").onclick=e=>{
  const button=e.target.closest("[data-row]");
  if(!button)return;
  const i=Number(button.dataset.row);open=open===i?-1:i;draw();
  $("rows").querySelector("[data-row='"+i+"']")?.focus();
};
$("download").onclick=()=>{
  const table=[["sample","target_source_class","hpv","hpv_ref","hpv_breakpoint","human_chr","human_breakpoint","genes","v5_reads_50bp","v5_fragments_50bp","v5_corrected_umi_50bp","primer_event_ids","primer_fragments_by_event","primer_corrected_umis_by_event"],
    ...shown.map(r=>[r.sample,r.source_class,r.hpv,r.ref,r.hpv_pos,r.chrom,r.human_pos,r.genes.join(";"),r.v5?.reads?.[2],r.v5?.fragments,r.v5?.umi?.[2],...["event_id","supporting_fragments","quality_aware_corrected_umi_families"].map(k=>r.primer.map(x=>x[k]).join(";"))])];
  const data=table.map(row=>row.map(v=>String(v??"").replace(/[\t\r\n]/g," ")).join("\t")).join("\n")+"\n";
  const link=document.createElement("a");
  link.href=URL.createObjectURL(new Blob([data],{type:"text/tab-separated-values;charset=utf-8"}));
  link.download=mainOnly?"Target.MAIN.tsv":"Target.50bp.tsv";link.click();
  setTimeout(()=>URL.revokeObjectURL(link.href),1000);
};
$("main-switch").onclick=()=>{mainOnly=!mainOnly;setMode()};
setMode();
