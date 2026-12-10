"use strict";
const $=id=>document.getElementById(id);
const allRows=JSON.parse($("data").textContent);
const mainRows=JSON.parse($("main-data").textContent);
let mainOnly=true,rows=mainRows;
const esc=s=>String(s??"").replace(/[&<>"']/g,c=>({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"}[c]));
const fmt=n=>n==null?"—":Number(n).toLocaleString("en-US");
const normalize=s=>s.toLowerCase().replace(/[,，]/g,"");
for(const r of [...allRows,...mainRows])r.search=normalize([r.sample,...r.genes,r.hpv,r.ref,r.hpv+":"+r.hpv_pos,r.chrom+":"+r.human_pos].join(" "));
let page=0,open=-1,shown=[];
function setMode(){
  rows=mainOnly?mainRows:allRows;
  $("main-switch").setAttribute("aria-pressed",String(mainOnly));
  $("main-switch").textContent="MAIN 筛选："+(mainOnly?"开启":"关闭");
  $("main-note").textContent=mainOnly?
    "MAIN 门槛：RNA-seq 50 bp 独立片段 ≥3 且不同序列 ≥2。":
    "展示全部具备 50 bp 合格支持的 RNA-seq 断点。";
  const samples=new Set(rows.map(r=>r.sample)).size;
  const hpvs=new Set(rows.map(r=>r.hpv)).size;
  const verified=rows.filter(r=>r.preview_status==="VERIFIED").length;
  $("cards").innerHTML=
    `<div class='card emphasized'><div>断点数</div><strong>${fmt(rows.length)}</strong></div>`+
    `<div class='card'><div>阳性样本数</div><strong>${fmt(samples)}</strong></div>`+
    `<div class='card'><div>涉及 HPV 型别</div><strong>${fmt(hpvs)}</strong></div>`+
    `<div class='card'><div>50 bp 序列已核对</div><strong>${fmt(verified)}</strong></div>`;
  $("sample").replaceChildren(new Option("全部样本",""),...[...new Set(rows.map(r=>r.sample))]
    .sort((a,b)=>a.localeCompare(b,"zh",{numeric:true})).map(id=>new Option(id,id)));
  $("query").value="";
  update();
}
function update(){
  const id=$("sample").value,sort=$("sort").value;
  const terms=normalize($("query").value).trim().split(/\s+/).filter(Boolean);
  shown=rows.filter(r=>(!id||r.sample===id)&&terms.every(t=>r.search.includes(t)));
  shown.sort((a,b)=>sort==="sample"?a.sample.localeCompare(b.sample,"zh",{numeric:true}):
    sort==="seq"?(b.unique_seqs[2]-a.unique_seqs[2])||(b.support_50bp-a.support_50bp):
    (b.support_50bp-a.support_50bp)||(b.unique_seqs[2]-a.unique_seqs[2]));
  page=0;open=-1;draw();
}
function details(r){
  return `<tr class='expand'><td colspan='8'><div class='detail-grid'><section><strong>RNA-seq 证据</strong>`+
    `<p>30 / 40 / 50 bp 独立片段/reads · ${r.reads.map(fmt).join(" / ")}</p>`+
    `<p>30 / 40 / 50 bp 不同序列 · ${r.unique_seqs.map(fmt).join(" / ")}</p>`+
    `<p><span class='dna'>${esc(r.seq.filter(Boolean).join(" | ")||"—")}</span></p>`+
    `<p>${esc(r.breakpoint_id)} · 方向 ${esc(r.sides.join(" / "))}</p></section></div></td></tr>`;
}
function draw(){
  const size=25,start=page*size;
  $("status").textContent=fmt(shown.length)+" 条符合条件";
  $("rows").innerHTML=shown.slice(start,start+size).map((r,i)=>{
    const index=start+i;
    return `<tr><td><button class='event-toggle' data-row='${index}' aria-expanded='${index===open}'>${esc(r.sample)}</button></td>`+
      `<td class='locus'>${esc(r.hpv+":"+r.hpv_pos)}</td><td class='locus'>${esc(r.chrom+":"+fmt(r.human_pos))}</td>`+
      `<td>${esc(r.genes.join(" / ")||"—")}</td><td class='num'>${fmt(r.fragments??r.support_50bp)}</td>`+
      `<td class='num'>${fmt(r.reads[2])}</td><td class='num'>${fmt(r.unique_seqs[2])}</td>`+
      `<td>${r.preview_status==="VERIFIED"?"50 bp 已验证":"待核对"}</td></tr>`+(index===open?details(r):"");
  }).join("")||"<tr><td colspan='8'>当前筛选没有结果。</td></tr>";
  $("page").textContent=shown.length?fmt(start+1)+"–"+fmt(Math.min(start+size,shown.length))+" / "+fmt(shown.length):"0 条";
  $("prev").disabled=!page;$("next").disabled=start+size>=shown.length;$("download").disabled=!shown.length;
}
$("clear").onclick=()=>{setMode()};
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
  const table=[["sample","hpv","hpv_ref","hpv_breakpoint","human_chr","human_breakpoint","genes","rna_supporting_fragments_50bp","rna_reads_50bp","rna_unique_sequences_50bp","evidence_50bp_status"],
    ...shown.map(r=>[r.sample,r.hpv,r.ref,r.hpv_pos,r.chrom,r.human_pos,r.genes.join(";"),r.fragments??r.support_50bp,r.reads[2],r.unique_seqs[2],r.preview_status])];
  const data=table.map(row=>row.map(v=>String(v??"").replace(/[\t\r\n]/g," ")).join("\t")).join("\n")+"\n";
  const link=document.createElement("a");
  link.href=URL.createObjectURL(new Blob([data],{type:"text/tab-separated-values;charset=utf-8"}));
  link.download=mainOnly?"RNAseq.MAIN.tsv":"RNAseq.50bp.tsv";link.click();
  setTimeout(()=>URL.revokeObjectURL(link.href),1000);
};
$("main-switch").onclick=()=>{mainOnly=!mainOnly;setMode()};
setMode();
