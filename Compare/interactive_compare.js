"use strict";

function selectEvidence(node, filters) {
  const purity = node.purity;
  if (purity) {
    const passes = filters.sharedPct == null
      ? purity.pass
      : purity.pct != null && purity.pct <= filters.sharedPct && purity.exclusive_ok;
    if (!passes) return null;
  }
  const evidence = node.evidence.map(item => (
    (!filters.main || item.main) &&
    (filters.reads === 0 || (item.reads != null && item.reads >= filters.reads)) &&
    (filters.umi === 0 || (item.umi != null && item.umi >= filters.umi))
      ? item : null
  ));
  return evidence.some(Boolean) ? {...node, evidence} : null;
}

function summarizeSide(node) {
  const evidence = node?.evidence.filter(Boolean) || [];
  const regular = evidence.filter(item => !item.primer);
  const primer = evidence.filter(item => item.primer).map(item => ({...item.data}));
  const best = regular.reduce((a, b) => {
    if (!a) return b;
    if (a.support !== b.support) return a.support > b.support ? a : b;
    if (a.data.reads[2] !== b.data.reads[2]) return a.data.reads[2] > b.data.reads[2] ? a : b;
    return b.preview && !a.preview ? b : a;
  }, null);
  const maximum = key => {
    const values = regular.map(item => item.data[key]).filter(value => value != null);
    return values.length ? Math.max(...values) : null;
  };
  const counts = key => [0, 1, 2].map(i => Math.max(...regular.map(item => item.data[key][i])));
  const summary = best ? {
    ...best.data,
    reads: counts("reads"),
    fragments: maximum("fragments"),
    ids: [...new Set(regular.flatMap(item => item.data.ids.split(";")).filter(Boolean))].sort().join(";"),
    ...(best.data.umi ? {umi: counts("umi"), low_quality_umi_attached_50bp: maximum("low_quality_umi_attached_50bp")} : {}),
  } : null;
  const source = best ? (primer.length ? "v5_and_primer" : "v5_only") : (primer.length ? "primer_only" : "none");
  return {summary, primer, source, evidence};
}

function compareFilteredBreakpoints(data, pairedSamples, filters, rightIsTarget) {
  const nodes = data.sides.map((side, i) => side.map(node => selectEvidence(node, filters[i])));
  const names = new Map();
  for (const [id, left, right] of pairedSamples.paired) names.set(id, [left, right]);
  for (const [id, name] of pairedSamples.left_unpaired) names.set(id, [name, ""]);
  for (const [id, name] of pairedSamples.right_unpaired) names.set(id, ["", name]);

  const [left, right] = nodes;
  const usedLeft = new Set(), usedRight = new Set();
  const rows = [];
  const coord = node => node.key.slice(5);
  function record(kind, l, r, coordinateMatch, status = "", note = "", matchedPrimers = new Set()) {
    const actual = l || r;
    const [sample, ref, hpvSide, chrom, humanSide] = actual.key;
    const sampleNames = names.get(sample);
    const pairingStatus = !sampleNames[0] ? "right_unpaired" : !sampleNames[1] ? "left_unpaired" : "paired";
    const a = summarizeSide(l), b = summarizeSide(r);
    if (l && matchedPrimers.size) {
      let primerIndex = 0;
      l.evidence.forEach((item, i) => {
        if (item?.primer) a.primer[primerIndex++].preview_matches_rna = matchedPrimers.has(i);
      });
    }
    const evidence = [...a.evidence, ...b.evidence];
    const genes = [...new Set(evidence.flatMap(item => item.genes.split(/[|;]/).map(g => g.trim()))
      .filter(g => g && g !== "INTERGENIC"))].sort();
    const hpv = [...new Set(evidence.map(item => item.hpv).filter(Boolean))].sort().join("/") || ref;
    rows.push({
      kind: pairingStatus === "paired" ? kind : pairingStatus,
      coordinate_match: pairingStatus === "paired" ? coordinateMatch : pairingStatus,
      sequence_status: status, note, sample:sample.replace(/^method2:/,""), sample_names: sampleNames, pairing_status: pairingStatus,
      hpv, ref, chrom, sides: [hpvSide, humanSide], genes,
      target: l ? coord(l) : null, rna: r ? coord(r) : null,
      v5: a.summary, seq: b.summary, primer: a.primer, right_primer: b.primer,
      target_source_class: a.source, right_source_class: rightIsTarget ? b.source : (b.summary ? "rna" : "none"),
      shared_pct: [l?.purity?.pct ?? null, r?.purity?.pct ?? null],
    });
  }

  function pair(edge, exact) {
    const [i, j, , candidates] = edge;
    const l = left[i], r = right[j];
    const matches = candidates.filter(([a,b]) => l.evidence[a] && r.evidence[b]);
    if (!exact && !matches.length) return;
    const verified = l.evidence.some(item => item?.verified && item.preview) &&
      r.evidence.some(item => item?.verified && item.preview);
    const status = matches.length ? (verified ? "VERIFIED_50BP" : "PREVIEW_MATCH_TIER_UNVERIFIED") : "REVIEW";
    record(exact ? "shared_exact" : "shared_near_sequence", l, r, exact ? "exact" : "near_1bp",
      status, "", new Set(matches.map(([a]) => a)));
    usedLeft.add(i);
    usedRight.add(j);
  }

  for (const edge of data.edges) {
    const [i, j, exact] = edge;
    if (exact && left[i] && right[j]) pair(edge, true);
  }
  const neighborsLeft = new Map(), neighborsRight = new Map();
  for (const edge of data.edges) {
    const [i, j] = edge;
    if (!left[i] || !right[j] || usedLeft.has(i) || usedRight.has(j)) continue;
    if (!neighborsLeft.has(i)) neighborsLeft.set(i, []);
    if (!neighborsRight.has(j)) neighborsRight.set(j, []);
    neighborsLeft.get(i).push(edge);
    neighborsRight.get(j).push(edge);
  }
  for (const edges of neighborsLeft.values()) {
    if (edges.length === 1 && neighborsRight.get(edges[0][1]).length === 1) pair(edges[0], false);
  }
  for (const [side, neighbors, used] of [[0, neighborsLeft, usedLeft], [1, neighborsRight, usedRight]]) {
    nodes[side].forEach((node, i) => {
      if (!node || used.has(i)) return;
      const pending = neighbors.get(i) || [];
      const note = pending.map(edge => {
        const key = nodes[1 - side][edge[1 - side]].key;
        return `${key[1]}:${key[5]} / ${key[3]}:${key[6]}`;
      }).join("; ");
      const direction = side ? "right" : "left";
      record(pending.length ? direction + "_unresolved" : direction + "_only",
        side ? null : node, side ? node : null,
        pending.length ? "unresolved_near" : (side ? "rna_only" : "target_only"),
        pending.length ? "REVIEW" : "", note);
    });
  }
  return rows;
}
