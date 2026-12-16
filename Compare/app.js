"use strict";
const $=id=>document.getElementById(id);
const settings=JSON.parse($("settings").textContent);
const comparisonData=JSON.parse($("data").textContent);
let rows=[];
let activeFilters=[];
const views={
  shared:"共同检出",left_only:"仅方法1",right_only:"仅方法2",pending:"近邻待核对",
  left_unpaired:"方法1未配对",right_unpaired:"方法2未配对",all:"全部断点"
};
const labels={
  ...views,shared_exact:"共同 · 坐标一致",shared_near_sequence:"共同 · 序列支持偏移",
  left_unresolved:"方法1近邻待核对",right_unresolved:"方法2近邻待核对"
};
const sequenceLabels={VERIFIED_50BP:"序列一致 · 合格证据",PREVIEW_MATCH_TIER_UNVERIFIED:"预览一致 · 50 bp 证据待核对",REVIEW:"序列待核对"};
const previewLabels={VERIFIED:"50 bp 合格预览",TIER_UNVERIFIED:"原表预览 · 50 bp 档待核对",UNAVAILABLE:"无合格预览"};
const esc=s=>String(s??"").replace(/[&<>"']/g,c=>({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"}[c]));
const fmt=n=>n==null||n===""?"—":Number(n).toLocaleString("en-US");
const sample=r=>r.sample;
const pairing=settings.pairing;
$("paired-count").textContent=`${fmt(pairing.paired.length)} 对样本 · 方法1 ${settings.methods[0]} · 方法2 ${settings.methods[1]}`;
for(const [id,key,label] of [["left-unpaired","left_unpaired",views.left_unpaired],["right-unpaired","right_unpaired",views.right_unpaired]]){
  const names=pairing[key].map(([id])=>id.replace(/^method2:/,""));
  $(id).textContent=`${label}（${fmt(names.length)} 个）${names.length?" "+names.join("、"):" 无"}`;
}
$("matching-note").textContent=`同一样本中先按参考、断端方向和坐标精确匹配；剩余断点的两端坐标各允许偏移 ${settings.tolerance} bp，需双方互为唯一候选并有跨断点序列支持。`;
$("legacy-download").hidden=settings.purified;
$("sort").replaceChildren(
  new Option("方法2 reads","rna"),new Option("方法1 reads","v5"),
  new Option("专项支持片段","primer"),new Option("样本","sample")
);
const columnCount=$("rows").closest("table").rows[0].cells.length;
const tally=(r,key)=>key==="all"||r.kind===key||(key==="shared"&&r.kind.startsWith("shared_"))||(key==="pending"&&r.kind.endsWith("_unresolved"));
const normalize=s=>s.toLowerCase().replace(/[,，]/g,"");
const primerMax=(items,field)=>{
  const values=items.map(item=>item[field]).filter(value=>value!==""&&value!=null).map(Number);
  return values.length?Math.max(...values):null;
};
const fragment=r=>primerMax(r.primer,"supporting_fragments");
const primerUmi=r=>primerMax(r.primer,"quality_aware_corrected_umi_families");
const number=(r,k)=>k==="primer"?fragment(r):r[k==="rna"?"seq":"v5"]?.reads[2];
const coord=(r,i)=>[...new Set([r.target?.[i],r.rna?.[i]].filter(n=>n!=null))];
let page=0,open=-1,shown=[];
let buttons=[];
const methodFilters=comparisonData.sides.map((nodes,i)=>{
  const target=i===0||settings.right_purified;
  const purified=i===0?settings.purified:settings.right_purified;
  const sharing=nodes.some(node=>node.purity?.pct!=null);
  const sharingMissing=sharing&&nodes.some(node=>node.purity?.pct==null);
  const primerReadsMissing=nodes.some(node=>node.evidence.some(item=>item.primer&&item.reads==null));
  const id=`method-${i+1}`;
  const fieldset=document.createElement("fieldset");
  fieldset.innerHTML=`
    <legend>方法${i+1} · ${esc(settings.methods[i])}</legend>
    <label class="main-control"><input type="checkbox" id="${id}-main" checked> MAIN 筛选</label>
    <div class="threshold-inputs">
      <label>最少 reads<input type="number" id="${id}-reads" min="0" step="1" value="0"></label>
      ${target?`<label>最少校正 UMI<input type="number" id="${id}-umi" min="0" step="1" value="0"></label>`:""}
      ${target?`<label>最大共享 UMI（%）<input type="number" id="${id}-shared" min="0" max="100" step="any"
        placeholder="${sharing?"沿用输入":"无共享数据"}" ${sharing?"":"disabled"}></label>`:""}
    </div>
    <p>${target?"MAIN 要求独立片段 ≥3、校正 UMI ≥2。":"MAIN 要求独立片段 ≥3、不同序列 ≥2。"}
      ${purified?"可调整范围以当前 Purify 输入包含的事件为限。":""}
      ${primerReadsMissing?"旧表中缺少原始读端数的专项事件，在 reads 下限大于 0 时排除。":""}
      ${sharingMissing?"应用共享 UMI 阈值后，缺少共享比例的记录会排除。":""}
    </p>`;
  $("method-filters").append(fieldset);
  const main=$(`${id}-main`), reads=$(`${id}-reads`), umi=$(`${id}-umi`), shared=$(`${id}-shared`);
  main.onchange=()=>{if($("thresholds").reportValidity()) setMode()};
  return ()=>{
    return {
      main:main.checked,
      reads:reads.valueAsNumber||0,
      umi:umi?.valueAsNumber||0,
      sharedPct:shared&&!shared.disabled&&shared.value!==""?shared.valueAsNumber:null
    };
  };
});
function setMode(){
  const currentView=$("view").value||"shared";
  activeFilters=methodFilters.map(read=>read());
  rows=compareFilteredBreakpoints(comparisonData,pairing,activeFilters,settings.right_purified);
  for(const r of rows){
    r.search=normalize([sample(r),...r.sample_names,...r.genes,r.hpv,r.ref,...coord(r,0).map(n=>r.hpv+":"+n),
      ...coord(r,1).map(n=>r.chrom+":"+n)].join(" "));
  }
  $("filter-status").textContent=activeFilters.map((f,i)=>
    `方法${i+1} MAIN ${f.main?"开":"关"} · reads ≥${f.reads}`+
    (i===0||settings.right_purified?` · UMI ≥${f.umi} · 共享 UMI ${f.sharedPct==null?"沿用输入":"≤"+f.sharedPct+"%"}`:"")
  ).join(" / ");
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
  switchView(currentView);
}
function switchView(key){
  $("view").value=key;
  $("sample").replaceChildren(new Option("全部样本",""),...[...new Set(rows.filter(r=>tally(r,key)).map(r=>r.sample))]
    .sort((a,b)=>a.localeCompare(b,"zh",{numeric:true})).map(id=>new Option(sample(rows.find(r=>r.sample===id)),id)));
  $("query").value="";$("source").value="";
  $("sort").value=key.startsWith("left_")?"v5":"rna";
  for(const [name,button] of buttons)button.setAttribute("aria-pressed",String(name===key));
  update();
}
function update(){
  const key=$("view").value, src=$("source").value, id=$("sample").value, sort=$("sort").value;
  const terms=normalize($("query").value).trim().split(/\s+/).filter(Boolean);
  shown=rows.filter(r=>tally(r,key)&&(!id||r.sample===id)&&terms.every(t=>r.search.includes(t))&&
    (!src||[[r.v5,r.primer],[settings.right_purified?r.seq:null,r.right_primer]].some(([v5,primer])=>
      (src==="primer"&&primer.length)||(src==="primer-only"&&primer.length&&!v5)||(src==="v5"&&v5))));
  shown.sort((a,b)=>sort==="sample"?a.sample.localeCompare(b.sample,"zh",{numeric:true}):
    (number(b,sort)??-1)-(number(a,sort)??-1)||(fragment(b)??-1)-(fragment(a)??-1));
  page=0;open=-1;draw();
}
function regular(x,label,purified){
  if(!x)return "";
  const reads=purified?"50 bp reads · "+fmt(x.reads[2]):"30 / 40 / 50 bp reads · "+x.reads.map(fmt).join(" / ");
  return "<section><strong>"+esc(label)+"</strong><p>"+reads+" · 独立片段 "+fmt(x.fragments)+"</p><p>"+esc(previewLabels[x.preview_status])+"</p><p><span class='dna'>"+esc(x.seq.filter(Boolean).join(" | ")||"—")+"</span></p><p>"+esc(x.ids)+"</p></section>";
}
function primerDetails(items,label){
  const evidence=items.map(x=>"<p>"+esc(x.event_id)+" · 片段 "+fmt(x.supporting_fragments)+" · 校正 UMI "+fmt(x.quality_aware_corrected_umi_families)+
    (x.raw_read_end_support?" · 原始读端 "+fmt(x.raw_read_end_support):"")+
    (x.merged_qc_support?" · 拼接片段 "+fmt(x.merged_qc_support):"")+
    (x.human_exact_match_bases?" · 人端精确匹配 "+fmt(x.human_exact_match_bases)+" bp":"")+
    (x.preview_matches_rna?" · 预览与方法2一致":"")+"</p>"+
    (x.junction_hpv_20nt?"<p class='dna'>"+esc([x.junction_hpv_20nt,x.junction_gap_nt,x.junction_human_20nt].join(" | "))+"</p>":"")+
    (x.junction_hpv_template_nt?"<p>HPV 模板 "+esc(x.junction_hpv_template_nt)+" · 预览支持片段 "+fmt(x.junction_preview_supporting_fragments)+"</p>":"")).join("");
  return evidence?"<section><strong>"+esc(label)+"</strong>"+evidence+"</section>":"";
}
function details(r){
  return "<tr class='expand'><td colspan='"+columnCount+"'><div class='detail-grid'>"+
    regular(r.v5,"方法1 · v5 常规",settings.purified)+primerDetails(r.primer,"方法1 · HPV16:226 专项")+
    regular(r.seq,settings.right_purified?"方法2 · v5 常规":"方法2 · RNA-seq",settings.right_purified)+
    primerDetails(r.right_primer,"方法2 · HPV16:226 专项")+
    "</div><p>断点方向 "+esc(r.sides.join(" / "))+"</p>"+
    r.shared_pct.map((value,i)=>value==null?"":"<p>方法"+(i+1)+" 共享 UMI "+Number(value.toFixed(2))+"%</p>").join("")+
    (r.note?"<p>待核对近邻 "+esc(r.note)+"</p>":"")+"</td></tr>";
}
function supportCells(r){
  const values=[number(r,"v5"),r.v5?.umi?.[2],fragment(r),primerUmi(r),number(r,"rna")];
  if(!settings.purified) values.push(r.v5?.fragments,r.seq?.fragments);
  else if(settings.right_purified) values.push(
    r.seq?.umi?.[2],primerMax(r.right_primer,"supporting_fragments"),
    primerMax(r.right_primer,"quality_aware_corrected_umi_families")
  );
  else values.push(r.seq?.fragments);
  return values.map(value=>"<td class='num'>"+fmt(value)+"</td>").join("");
}
function draw(){
  const size=25,start=page*size;
  $("status").textContent=views[$("view").value]+" · "+fmt(shown.length)+" 条符合条件";
  $("rows").innerHTML=shown.slice(start,start+size).map((r,i)=>{
    const index=start+i;
    const color=tally(r,"shared")?"shared":r.kind==="right_only"?"primer":"";
    return "<tr><td><button class='event-toggle' data-row='"+index+"' aria-expanded='"+(index===open)+"'>"+esc(sample(r))+"</button></td>"+
      "<td class='locus'>"+esc(coord(r,0).map(n=>r.hpv+":"+n).join(" / "))+"</td><td class='locus'>"+esc(coord(r,1).map(n=>r.chrom+":"+fmt(n)).join(" / "))+"</td>"+
      "<td>"+esc(r.genes.join(" / ")||"—")+"</td>"+supportCells(r)+
      "<td><span class='label "+color+"'>"+labels[r.kind]+"</span></td><td>"+esc(sequenceLabels[r.sequence_status]||"—")+"</td></tr>"+(index===open?details(r):"");
  }).join("")||"<tr><td colspan='"+columnCount+"'>当前筛选没有结果。</td></tr>";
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
  const fields=["sample","method1_sample","method2_sample","pairing_status","classification",
    "hpv","reference","human_chr","hpv_breakend_side","human_breakend_side","genes","coordinate_match","sequence_status","note","method1_shared_umi_pct","method2_shared_umi_pct",
    ...[1,2].flatMap(n=>["main","min_reads","max_shared_umi_pct","min_corrected_umi"].map(field=>"method"+n+"_"+field))];
  const sideFields=["hpv_pos","human_pos","source_class","reads_50bp","fragments_50bp","corrected_umi_50bp",
    "regular_event_ids","primer_event_ids","primer_fragments_by_event","primer_corrected_umis_by_event"];
  const side=(coords,source,regular,primer)=>[
    ...(coords||["",""]),source,regular?.reads[2],regular?.fragments,regular?.umi?.[2],regular?.ids,
    primer.map(x=>x.event_id).join(";"),
    primer.map(x=>x.event_id+":"+x.supporting_fragments).join(";"),
    primer.map(x=>x.event_id+":"+x.quality_aware_corrected_umi_families).join(";")
  ];
  const table=[
    [...fields,...[1,2].flatMap(n=>sideFields.map(field=>"method"+n+"_"+field))],
    ...shown.map(r=>[
      r.sample,...r.sample_names,r.pairing_status,r.kind,r.hpv,r.ref,r.chrom,...r.sides,r.genes.join(";"),
      r.coordinate_match,r.sequence_status,r.note,...r.shared_pct,
      ...activeFilters.flatMap((f,i)=>[Number(f.main),f.reads,f.sharedPct??"",i===0||settings.right_purified?f.umi:""]),
      ...side(r.target,r.target_source_class,r.v5,r.primer),...side(r.rna,r.right_source_class,r.seq,r.right_primer)
    ])
  ];
  const data=table.map(row=>row.map(v=>String(v??"").replace(/[\t\r\n]/g," ")).join("\t")).join("\n")+"\n";
  const link=document.createElement("a");
  link.href=URL.createObjectURL(new Blob([data],{type:"text/tab-separated-values;charset=utf-8"}));
  link.download="Comparison.filtered."+$("view").value+".tsv";link.click();
  setTimeout(()=>URL.revokeObjectURL(link.href),1000);
};
$("thresholds").onsubmit=event=>{event.preventDefault();setMode()};
$("thresholds").onreset=()=>setTimeout(setMode,0);
setMode();
