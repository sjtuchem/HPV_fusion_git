"use strict";
const $=id=>document.getElementById(id);
const allRows=JSON.parse($("data").textContent);
const mainRows=JSON.parse($("main-data").textContent);
let mainOnly=true,rows=mainRows;
const views={shared:"共同检出",left_only:"仅靶向",right_only:"仅 RNA-seq",pending:"近邻待核对",all:"全部断点"};
const labels={shared_exact:"共同 · 坐标一致",shared_near_sequence:"共同 · 序列支持偏移",left_only:"仅靶向",right_only:"仅 RNA-seq",left_unresolved:"靶向近邻待核对",right_unresolved:"RNA-seq 近邻待核对"};
const sequenceLabels={VERIFIED_50BP:"序列一致 · 合格证据",PREVIEW_MATCH_TIER_UNVERIFIED:"预览一致 · 50 bp 证据待核对",REVIEW:"序列待核对"};
const previewLabels={VERIFIED:"50 bp 合格预览",TIER_UNVERIFIED:"原表预览 · 50 bp 档待核对",UNAVAILABLE:"无合格预览"};
const esc=s=>String(s??"").replace(/[&<>"']/g,c=>({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"}[c]));
const fmt=n=>n==null?"—":Number(n).toLocaleString("en-US");
const sample=r=>"Tissue"+r.sample;
const tally=(r,key)=>key==="all"||r.kind===key||(key==="shared"&&r.kind.startsWith("shared_"))||(key==="pending"&&r.kind.endsWith("_unresolved"));
const normalize=s=>s.toLowerCase().replace(/[,，]/g,"");
const fragment=r=>r.primer.length?Math.max(...r.primer.map(x=>Number(x.supporting_fragments))):null;
const primerUmi=r=>r.primer.length?Math.max(...r.primer.map(x=>Number(x.quality_aware_corrected_umi_families))):null;
const number=(r,k)=>k==="primer"?fragment(r):r[k==="rna"?"seq":"v5"]?.reads[2];
const coord=(r,i)=>[...new Set([r.target?.[i],r.rna?.[i]].filter(n=>n!=null))];
for(const r of [...allRows,...mainRows])r.search=normalize([sample(r),r.sample,...r.genes,r.hpv,r.ref,...coord(r,0).map(n=>r.hpv+":"+n),...coord(r,1).map(n=>r.chrom+":"+n)].join(" "));
let page=0,open=-1,shown=[];
let buttons=[];
function setMode(){
  rows=mainOnly?mainRows:allRows;
  $("main-switch").setAttribute("aria-pressed",String(mainOnly));
  $("main-switch").textContent="MAIN 筛选："+(mainOnly?"开启":"关闭");
  $("main-note").textContent=mainOnly?
    "两边独立筛选后重新配对（统一按独立片段数筛选）。RNA-seq 双端 50 bp：独立片段 ≥3、不同序列 ≥2。常规靶向双端 50 bp：独立片段 ≥3、质量感知校正 UMI ≥2。226 专项：仅人端至少 50 个有效精确匹配碱基、独立片段 ≥3、质量感知校正 UMI ≥2。":
    "常规靶向和 RNA-seq 在各自输入范围内保留有 50 bp 支持的记录。226 专项保留人端达到 50 bp 的候选。";
  for(const id of ["view","tabs","cards"])$(id).replaceChildren();
  buttons=[];
  for(const [key,label] of Object.entries(views)){
    const count=rows.filter(r=>tally(r,key)).length;
    const opt=new Option(label+" · "+fmt(count),key);
    $("view").add(opt);
    const btn=document.createElement("button");
    btn.textContent=opt.text;
    btn.onclick=()=>{switchView(key);$("records").scrollIntoView({block:"start"})};
    $("tabs").append(btn); buttons.push([key,btn]);
    if(key!=="all"){
      const tile=document.createElement("div");
      tile.className="card"+(key==="shared"?" emphasized":"");
      tile.innerHTML="<div>"+label+"</div><strong>"+fmt(count)+"</strong>";$("cards").append(tile);
    }
  }
  switchView("shared");
}
function switchView(key){
  $("view").value=key;
  $("sample").replaceChildren(new Option("全部样本",""),...[...new Set(rows.filter(r=>tally(r,key)).map(r=>r.sample))]
    .sort((a,b)=>a.localeCompare(b,"zh",{numeric:true})).map(id=>new Option("Tissue"+id,id)));
  $("query").value="";$("source").value="";
  $("sort").value=key==="left_only"?"v5":"rna";
  for(const [name,button] of buttons)button.setAttribute("aria-pressed",String(name===key));
  update();
}
function update(){
  const key=$("view").value, src=$("source").value, id=$("sample").value, sort=$("sort").value;
  const terms=normalize($("query").value).trim().split(/\s+/).filter(Boolean);
  shown=rows.filter(r=>tally(r,key)&&(!id||r.sample===id)&&terms.every(t=>r.search.includes(t))&&
    (!src||(src==="primer"&&r.primer.length)||(src==="primer-only"&&r.primer.length&&!r.v5)||(src==="v5"&&r.v5)));
  shown.sort((a,b)=>sort==="sample"?a.sample.localeCompare(b.sample,"zh",{numeric:true}):
    (number(b,sort)??-1)-(number(a,sort)??-1)||(fragment(b)??-1)-(fragment(a)??-1));
  page=0;open=-1;draw();
}
function regular(x,label){
  if(!x)return "";
  return "<section><strong>"+label+"</strong><p>30 / 40 / 50 bp reads · "+x.reads.map(fmt).join(" / ")+"</p><p>"+esc(previewLabels[x.preview_status])+"</p><p><span class='dna'>"+esc(x.seq.filter(Boolean).join(" | ")||"—")+"</span></p><p>"+esc(x.ids)+"</p></section>";
}
function details(r){
  const sp=r.primer.map(x=>"<p>"+esc(x.event_id)+" · 片段 "+fmt(x.supporting_fragments)+" · 原始读端 "+fmt(x.raw_read_end_support)+" · 拼接片段 "+fmt(x.merged_qc_support)+" · 校正 UMI "+fmt(x.quality_aware_corrected_umi_families)+" · 人端精确匹配 "+fmt(x.human_exact_match_bases)+" bp"+(x.preview_matches_rna?" · 专项序列与 RNA-seq 一致":"")+"</p>"+
    (x.junction_hpv_20nt?"<p class='dna'>"+esc([x.junction_hpv_20nt,x.junction_gap_nt,x.junction_human_20nt].join(" | "))+
      "</p><p>HPV 模板 "+esc(x.junction_hpv_template_nt)+" · 预览支持片段 "+fmt(x.junction_preview_supporting_fragments)+"</p>":"")).join("");
  return "<tr class='expand'><td colspan='13'><div class='detail-grid'>"+regular(r.v5,"v5 常规")+regular(r.seq,"RNA-seq")+
    (sp?"<section><strong>HPV16:226 引物锚定候选</strong>"+sp+"</section>":"")+"</div><p>断点方向 "+esc(r.sides.join(" / "))+"</p>"+
    (r.note?"<p>待核对近邻 "+esc(r.note)+"</p>":"")+"</td></tr>";
}
function draw(){
  const size=25,start=page*size;
  $("status").textContent=views[$("view").value]+" · "+fmt(shown.length)+" 条符合条件";
  $("rows").innerHTML=shown.slice(start,start+size).map((r,i)=>{
    const index=start+i;
    const color=tally(r,"shared")?"shared":r.kind==="right_only"?"primer":"";
    return "<tr><td><button class='event-toggle' data-row='"+index+"' aria-expanded='"+(index===open)+"'>"+esc(sample(r))+"</button></td>"+
      "<td class='locus'>"+esc(coord(r,0).map(n=>r.hpv+":"+n).join(" / "))+"</td><td class='locus'>"+esc(coord(r,1).map(n=>r.chrom+":"+fmt(n)).join(" / "))+"</td>"+
      "<td>"+esc(r.genes.join(" / ")||"—")+"</td><td class='num'>"+fmt(number(r,"v5"))+"</td><td class='num'>"+fmt(r.v5?.umi?.[2])+"</td><td class='num'>"+fmt(fragment(r))+"</td><td class='num'>"+fmt(primerUmi(r))+"</td><td class='num'>"+fmt(number(r,"rna"))+"</td><td>"+fmt(r.v5?.fragments)+"</td><td>"+fmt(r.seq?.fragments)+"</td>"+
      "<td><span class='label "+color+"'>"+labels[r.kind]+"</span></td><td>"+esc(sequenceLabels[r.sequence_status]||"—")+"</td></tr>"+(index===open?details(r):"");
  }).join("")||"<tr><td colspan='13'>当前筛选没有结果。</td></tr>";
  $("page").textContent=shown.length?fmt(start+1)+"–"+fmt(Math.min(start+size,shown.length))+" / "+fmt(shown.length):"0 条";
  $("prev").disabled=!page;$("next").disabled=start+size>=shown.length;$("download").disabled=!shown.length;
}
$("view").onchange=()=>switchView($("view").value);
$("clear").onclick=()=>switchView($("view").value);
for(const id of ["sample","source","sort"])$(id).onchange=update;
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
  const table=[["sample","classification","hpv","reference","human_chr","target_hpv","target_human","rna_hpv","rna_human","genes","v5_reads_50bp","v5_corrected_umi_50bp","rna_reads_50bp","target_fragments_50bp","rna_fragments_50bp","coordinate_match","sequence_status","primer_event_ids","primer_fragments_by_event","primer_corrected_umis_by_event"],
    ...shown.map(r=>[sample(r),r.kind,r.hpv,r.ref,r.chrom,...(r.target||["",""]),...(r.rna||["",""]),r.genes.join(";"),number(r,"v5"),r.v5?.umi?.[2],number(r,"rna"),r.v5?.fragments,r.seq?.fragments,r.coordinate_match,r.sequence_status,...["event_id","supporting_fragments","quality_aware_corrected_umi_families"].map(k=>r.primer.map(x=>x[k]).join(";"))])];
  const data=table.map(row=>row.map(v=>String(v??"").replace(/[\t\r\n]/g," ")).join("\t")).join("\n")+"\n";
  const link=document.createElement("a");
  link.href=URL.createObjectURL(new Blob([data],{type:"text/tab-separated-values;charset=utf-8"}));
  link.download=mainOnly?"Target_vs_RNAseq.MAIN.tsv":"Target_vs_RNAseq.50bp.tsv";link.click();
  setTimeout(()=>URL.revokeObjectURL(link.href),1000);
};
$("main-switch").onclick=()=>{mainOnly=!mainOnly;setMode()};
setMode();
