/* OpenPlants — Specimen monograph frontend (vanilla ES2020, zero build step, Tier A sharded) */
(() => {
  "use strict";

  const state = {
    data: null,
    credits: [],
    colIdx: {},
    rsByAcc: new Map(),
    loadedGenomeShards: new Map(), // shard_id -> row objects[]
    loadingGenomeShards: new Set(),
    litEntries: null,
    litLoading: false,
    genesCache: new Map(),
    genesLoading: false,
    proteinsCache: new Map(),
    proteinsLoading: false,

    view: "overview",
    genomeSub: "ref", // "ref" | "refseq" | "pubplant" | "all"
    query: "",
    cladeFilter: "all",
    levelFilter: "all",
    repoFilter: "all",
    ppFilter: "all",
    sortBy: "default",
    page: 1,
    pageSize: 50,
    lastFilteredGenomes: [],

    genesAsm: "GCF_000001735.4",
    genesQuery: "",
    genesBiotype: "all",
    genesNlrOnly: false,
    genesGoOnly: false,
    genesPage: 1,
    genesFiltered: [],
    genesRollupFilter: "all",

    proteinsAsm: "GCF_000001735.4",
    proteinsQuery: "",
    proteinsLongestOnly: false,
    proteinsNlrOnly: false,
    proteinsPage: 1,
    proteinsFiltered: [],
    proteinsRollupFilter: "all",

    litQuery: "",
    litClade: "all",
    litMatch: "all",
    litSort: "year_desc",
    litPage: 1,

    expandedClades: new Set(),
    expandedOrders: new Set(),
    taxidParam: "",
    checksumParam: "",
    lastFocused: null,
  };

  const $ = (id) => document.getElementById(id);

  function esc(v) {
    return String(v ?? "")
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;")
      .replace(/'/g, "&#39;");
  }

  function norm(v) {
    return String(v ?? "").toLowerCase();
  }

  function fmtNum(n) {
    if (n == null || Number.isNaN(Number(n))) return "—";
    return Number(n).toLocaleString("en-US");
  }

  function fmtCompact(n) {
    if (n == null) return "—";
    if (n >= 1e6) return `${(n / 1e6).toFixed(1)}M`;
    if (n >= 1e4) return `${(n / 1e3).toFixed(1)}k`;
    return Number(n).toLocaleString("en-US");
  }

  function fmtSize(bp) {
    if (!bp) return "—";
    if (bp >= 1e9) return `${(bp / 1e9).toFixed(2)} Gb`;
    return `${(bp / 1e6).toFixed(1)} Mb`;
  }

  function fmtSizeMb(mb) {
    if (!mb) return "—";
    if (mb >= 1000) return `${(mb / 1000).toFixed(2)} Gb`;
    return `${Number(mb).toFixed(1)} Mb`;
  }

  function fmtN50(bp) {
    if (!bp) return "—";
    if (bp >= 1e6) return `${(bp / 1e6).toFixed(2)} Mb`;
    if (bp >= 1e3) return `${(bp / 1e3).toFixed(1)} kb`;
    return `${bp} bp`;
  }

  function safeUrl(url) {
    if (!url || typeof url !== "string") return "";
    return url.startsWith("https://") || url.startsWith("http://") ? url : "";
  }

  function ncbiGenomeUrl(acc) {
    return acc && (acc.startsWith("GCA_") || acc.startsWith("GCF_"))
      ? `https://www.ncbi.nlm.nih.gov/datasets/genome/${encodeURIComponent(acc)}/`
      : "";
  }

  function ncbiGeneUrl(geneId) {
    return geneId ? `https://www.ncbi.nlm.nih.gov/gene/${encodeURIComponent(geneId)}` : "";
  }

  function ncbiProteinUrl(acc) {
    return acc ? `https://www.ncbi.nlm.nih.gov/protein/${encodeURIComponent(acc)}` : "";
  }

  function doiUrl(doi) {
    if (!doi) return "";
    const clean = doi.replace(/^https?:\/\/(?:dx\.)?doi\.org\//i, "").trim();
    return clean ? `https://doi.org/${encodeURIComponent(clean).replace(/%2F/gi, "/")}` : "";
  }

  function openPlantNlrUrl(query) {
    return `https://github.com/OpenLifeAtlas?q=${encodeURIComponent(query || "OpenPlantNLR")}`;
  }

  function setUrlParam(updates) {
    try {
      const url = new URL(window.location.href);
      for (const [k, v] of Object.entries(updates)) {
        if (!v) url.searchParams.delete(k);
        else url.searchParams.set(k, v);
      }
      window.history.replaceState(null, "", url.toString());
    } catch (_err) {
      // Ignore on restricted file:// origins
    }
  }

  async function fetchMaybeGzJson(url) {
    const resp = await fetch(url, { cache: "no-store" });
    if (!resp.ok) throw new Error(`HTTP ${resp.status} loading ${url}`);
    const buf = new Uint8Array(await resp.arrayBuffer());
    const isGz = buf.length >= 2 && buf[0] === 0x1f && buf[1] === 0x8b;
    let text;
    if (isGz) {
      if (typeof DecompressionStream !== "function") {
        throw new Error("Browser lacks DecompressionStream('gzip') for compressed RefSeq shards.");
      }
      const stream = new Blob([buf]).stream().pipeThrough(new DecompressionStream("gzip"));
      text = await new Response(stream).text();
    } else {
      text = new TextDecoder().decode(buf);
    }
    return JSON.parse(text);
  }

  function loadBundleScriptFallback() {
    return new Promise((resolve, reject) => {
      if (window.__OPENPLANTS_PORTAL__) return resolve(window.__OPENPLANTS_PORTAL__);
      const s = document.createElement("script");
      s.src = "./data/portal_bundle.js";
      s.onload = () => {
        if (window.__OPENPLANTS_PORTAL__) resolve(window.__OPENPLANTS_PORTAL__);
        else reject(new Error("portal_bundle.js did not define __OPENPLANTS_PORTAL__"));
      };
      s.onerror = () => reject(new Error("Failed to load ./data/portal_bundle.js fallback"));
      document.head.appendChild(s);
    });
  }

  async function loadPortalData() {
    if (window.location.protocol === "file:") {
      return await loadBundleScriptFallback();
    }
    try {
      const resp = await fetch("./data/portal_index.json", { cache: "no-store" });
      if (!resp.ok) throw new Error(`HTTP ${resp.status}`);
      return await resp.json();
    } catch (_err) {
      return await loadBundleScriptFallback();
    }
  }

  function decodeGenomeRow(arr) {
    const i = state.colIdx;
    return {
      id: arr[i.id] || "",
      acc: arr[i.acc] || "",
      paired: arr[i.paired] || "",
      repo: arr[i.repo] || "",
      repo_url: arr[i.repo_url] || "",
      scope: arr[i.scope] || "",
      level: arr[i.level] || "",
      status: arr[i.status] || "",
      src: arr[i.src] || "",
      in_rs211: !!arr[i.in_rs211],
      is_ref: !!arr[i.is_ref],
      has_ann: !!arr[i.has_ann],
      genes: arr[i.genes],
      bioproject: arr[i.bioproject] || "",
      taxid: arr[i.taxid],
      sp_taxid: arr[i.sp_taxid],
      org: arr[i.org] || "",
      clade: arr[i.clade] || "",
      order: arr[i.order] || "",
      family: arr[i.family] || "",
      genus: arr[i.genus] || "",
      species: arr[i.species] || "",
      size_bp: arr[i.size_bp],
      n50: arr[i.n50],
      gc_pct: arr[i.gc_pct],
      date: arr[i.date] || "",
      pp_status: arr[i.pp_status] || "",
      is_angio: !!arr[i.is_angio],
      doi: arr[i.doi] || "",
      pub_yr: arr[i.pub_yr],
      is_core: !!arr[i.is_core],
    };
  }

  async function ensureGenomeShard(shardId) {
    if (state.loadedGenomeShards.has(shardId) || state.loadingGenomeShards.has(shardId)) return;
    const meta = (state.data.genome_shards || []).find((s) => s.id === shardId);
    if (!meta) return;
    state.loadingGenomeShards.add(shardId);
    updateShardBar();
    try {
      const payload = await fetchMaybeGzJson(meta.path);
      const rows = (payload.rows || []).map(decodeGenomeRow);
      state.loadedGenomeShards.set(shardId, rows);
    } catch (err) {
      $("shard-status").textContent = `Could not load shard ${shardId}: ${err.message} (use HTTP server or GitHub Pages for lazy shards).`;
    } finally {
      state.loadingGenomeShards.delete(shardId);
      updateShardBar();
      renderGenomes();
    }
  }

  async function loadAllGenomeShards() {
    const shards = state.data.genome_shards || [];
    for (const s of shards) {
      if (!state.loadedGenomeShards.has(s.id)) {
        await ensureGenomeShard(s.id);
      }
    }
  }

  async function loadCladeShards(cladeGroup) {
    const shards = (state.data.genome_shards || []).filter((s) => s.clade_group === cladeGroup);
    for (const s of shards) {
      await ensureGenomeShard(s.id);
    }
  }

  async function ensureLiterature() {
    if (state.litEntries) return;
    if (state.litLoading) return;
    state.litLoading = true;
    try {
      const doc = await fetchMaybeGzJson(state.data.lit_summary.path);
      state.litEntries = doc.entries || [];
    } catch (_err) {
      state.litEntries = state.data.lit_summary.preview || [];
    } finally {
      state.litLoading = false;
      renderLiterature();
    }
  }

  function buscoCellHtml(rs) {
    if (!rs) return "—";
    const b = rs.busco || {};
    if (b.source === "Not reported by NCBI") {
      const sup = rs.supp;
      const supLine = sup
        ? `<div class="cell-sub mono" title="${esc(sup.source)}">Supp (${esc(sup.lineage)}, longest): C:${sup.complete_pct}% S:${sup.single_copy_pct}% D:${sup.duplicated_pct}%</div>`
        : "";
      return `<span class="badge badge-suppressed">Not reported by NCBI</span>${supLine}`;
    }
    if (b.complete_pct == null) return "—";
    const cls = b.complete_pct >= 95 ? "badge-tier-a" : b.complete_pct >= 85 ? "badge-tier-b" : "badge-tier-c";
    return `<span class="badge ${cls}">C:${b.complete_pct.toFixed(1)}%</span>` +
      `<div class="cell-sub mono">S:${b.single_copy_pct.toFixed(1)}% D:${b.duplicated_pct.toFixed(1)}%</div>` +
      `<div class="cell-sub mono">${esc(b.lineage)} · v${esc(b.busco_version || "")}</div>`;
  }

  function hostingBadge(rs) {
    if (rs.local) {
      return `<span class="badge badge-local">Local Tier A</span>`;
    }
    return `<span class="badge badge-hosted">NCBI / Zenodo</span>`;
  }

  function copyText(text, btn) {
    if (navigator.clipboard && navigator.clipboard.writeText) {
      navigator.clipboard.writeText(text).then(() => {
        if (btn) {
          const prev = btn.textContent;
          btn.textContent = "Copied";
          setTimeout(() => { btn.textContent = prev; }, 1200);
        }
      }).catch(() => {});
    }
  }

  function downloadTsv(filename, cols, rows) {
    const lines = [cols.join("\t")];
    for (const r of rows) {
      lines.push(r.map((v) => String(v ?? "").replace(/[\t\r\n]+/g, " ")).join("\t"));
    }
    const blob = new Blob([lines.join("\n") + "\n"], { type: "text/tab-separated-values;charset=utf-8" });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    a.remove();
    URL.revokeObjectURL(url);
  }

  /* ---------- Navigation ---------- */
  function switchView(view, opts = {}) {
    state.view = view;
    document.querySelectorAll(".nav-tab").forEach((btn) => {
      const active = btn.dataset.view === view;
      btn.setAttribute("aria-selected", active ? "true" : "false");
      btn.tabIndex = active ? 0 : -1;
    });
    ["overview", "genomes", "genes", "proteins", "lit", "tree"].forEach((v) => {
      const el = $(`view-${v}`);
      if (el) el.hidden = v !== view;
    });
    if (view === "genomes") {
      if (opts.sub) setGenomeSub(opts.sub, false);
      renderGenomes();
    } else if (view === "genes") {
      renderGenesRollup();
      ensureGenesShard(state.genesAsm);
    } else if (view === "proteins") {
      renderProteinsRollup();
      ensureProteinsShard(state.proteinsAsm);
    } else if (view === "lit") {
      ensureLiterature();
      renderLiterature();
    } else if (view === "tree") {
      renderCladeTree();
    }
    if (!opts.skipScroll) window.scrollTo({ top: 0, behavior: "instant" });
  }

  function setGenomeSub(sub, triggerRender = true) {
    state.genomeSub = sub;
    ["ref", "refseq", "pubplant", "all"].forEach((s) => {
      const btn = $(`sub-${s}`);
      if (btn) btn.setAttribute("aria-pressed", s === sub ? "true" : "false");
    });
    $("panel-ref").hidden = sub !== "ref";
    $("panel-catalog").hidden = sub === "ref";
    $("shard-bar").hidden = !(sub === "all" || sub === "pubplant");
    $("level-filter-wrap").hidden = sub === "ref";
    $("repo-filter-wrap").hidden = sub === "ref" || sub === "refseq";
    $("pp-filter-wrap").hidden = sub === "ref";
    if (sub === "pubplant" && state.loadedGenomeShards.size === 0) {
      updateShardBar();
    }
    if (triggerRender) {
      state.page = 1;
      renderGenomes();
    }
  }

  /* ---------- Overview ---------- */
  function renderOverview() {
    const c = state.data.counts;
    const rt = state.data.refseq_totals;
    $("nav-count-genomes").textContent = fmtCompact(c.total_listed_records);
    $("nav-count-genes").textContent = fmtCompact(rt.genes_total);
    $("nav-count-proteins").textContent = fmtCompact(rt.proteins_total);
    $("nav-count-lit").textContent = fmtCompact(c.literature_papers);
    $("nav-count-tree").textContent = `${c.clade_groups}`;

    $("ov-total").textContent = fmtNum(c.total_listed_records);
    $("ov-angio").textContent = fmtNum(c.pubplant_angiosperm_species);
    $("ov-refseq").textContent = fmtNum(c.ncbi_refseq_assemblies);
    $("ov-proteins").textContent = fmtCompact(rt.proteins_total);

    $("hl-total").textContent = fmtNum(c.total_listed_records);
    $("hl-total-desc").textContent = `${fmtNum(c.ncbi_assemblies)} NCBI assemblies (${fmtNum(c.ncbi_distinct_species)} species) + ${fmtNum(c.pubplant_only_external_metadata)} PubPlant-only metadata-only entries.`;
    $("hl-pp").textContent = fmtNum(c.pubplant_angiosperm_species);
    $("hl-pp-desc").textContent = `${fmtNum(c.pubplant_embryophyta_species)} PubPlant land plant spp. (${state.data.summary.pubplant_matched_pct}% matched to NCBI; ${fmtNum(c.pubplant_outgroup_algae_excluded)} algae excluded).`;
    $("hl-refseq").textContent = `${c.ncbi_refseq_assemblies} / 211`;
    $("hl-refseq-desc").textContent = `208 NCBI EGAP BUSCO scores (mixed lineages shown per row) + 3 local compleasm protein supplements (${state.data.summary.total_refseq_gb} Gb combined DNA).`;
    $("hl-genes").textContent = fmtCompact(rt.genes_total);
    $("hl-genes-desc").textContent = `${fmtNum(rt.protein_coding_genes)} protein-coding genes, ${fmtNum(rt.proteins_total)} proteins (${fmtNum(rt.genes_with_go)} w/ GO), and ${fmtNum(rt.nlr_candidate_proteins)} heuristic NLR hints.`;

    $("ink-count-ref").textContent = fmtNum(c.reference_genomes);
    $("ink-count-all").textContent = fmtNum(c.total_listed_records);
    $("ink-count-genes").textContent = fmtCompact(rt.genes_total);
    $("ink-count-proteins").textContent = fmtCompact(rt.proteins_total);
    $("ink-count-lit").textContent = fmtNum(c.literature_papers);

    $("footer-schema").textContent = `v${state.data.schema_version}`;
    $("footer-version").textContent = state.data.release.version;
    $("footer-updated").textContent = state.data.release.updated_at.slice(0, 10);

    // 7 clade cards
    const grid = $("clades-grid");
    grid.innerHTML = (state.data.clades.clades || []).map((cl) => `
      <button type="button" class="phylum-card" data-clade-jump="${esc(cl.clade_group)}">
        <div class="phylum-card-head">
          <span class="phylum-card-name">${esc(cl.clade_group)}</span>
          <span class="phylum-card-num">${fmtNum(cl.records)}</span>
        </div>
        <span class="phylum-card-common">${esc(cl.common_name || "")}</span>
        <p class="phylum-card-blurb">${esc(cl.blurb || "")}</p>
        <div class="phylum-card-meta">
          <span>${fmtNum(cl.species)} spp.</span>
          <span>${fmtNum(cl.refseq_211)} RefSeq</span>
          <span>${fmtNum(cl.pubplant_only)} Ext.</span>
          <span>${fmtNum(cl.orders_count)} orders</span>
        </div>
      </button>
    `).join("");

    grid.querySelectorAll("[data-clade-jump]").forEach((btn) => {
      btn.addEventListener("click", async () => {
        const cg = btn.dataset.cladeJump;
        state.cladeFilter = cg;
        state.ppFilter = "all";
        state.repoFilter = "all";
        state.levelFilter = "all";
        state.query = "";
        $("global-search").value = "";
        switchView("genomes", { sub: "all" });
        await loadCladeShards(cg);
        renderGenomes();
      });
    });

    // Credits list
    const cl = $("credits-list");
    if (state.credits.length) {
      cl.innerHTML = state.credits.map((it) => `
        <li><a href="${esc(it.commons_url)}" target="_blank" rel="noopener noreferrer">${esc(it.artist)}</a> (${esc(it.date)}) — ${esc(it.subject || it.commons_title)} · ${esc(it.license)}</li>
      `).join("");
    }
  }

  /* ---------- Genomes View ---------- */
  function buildCladeFilterPills() {
    const grp = $("clade-filters");
    const clades = ["all", ...(state.data.clades.clades || []).map((c) => c.clade_group)];
    grp.innerHTML = clades.map((cg) => {
      const label = cg === "all" ? "All clades" : cg;
      const pressed = state.cladeFilter === cg ? "true" : "false";
      return `<button type="button" class="filter-chip" aria-pressed="${pressed}" data-clade="${esc(cg)}">${esc(label)}</button>`;
    }).join("");
    grp.querySelectorAll("[data-clade]").forEach((btn) => {
      btn.addEventListener("click", async () => {
        state.cladeFilter = btn.dataset.clade;
        state.page = 1;
        buildCladeFilterPills();
        if ((state.genomeSub === "all" || state.genomeSub === "pubplant") && state.cladeFilter !== "all") {
          await loadCladeShards(state.cladeFilter);
        }
        renderGenomes();
      });
    });
  }

  function updateShardBar() {
    const shards = state.data.genome_shards || [];
    const loaded = state.loadedGenomeShards.size;
    const loadedRows = [...state.loadedGenomeShards.values()].reduce((acc, r) => acc + r.length, 0);
    const loading = state.loadingGenomeShards.size;
    $("shard-status").textContent = loading
      ? `Loading ${loading} shard(s)...`
      : `Loaded ${loaded} / ${shards.length} shards (${fmtNum(loadedRows)} of ${fmtNum(state.data.counts.total_listed_records)} listed records).`;
    const sel = $("shard-select");
    if (!sel.options.length) {
      sel.innerHTML = shards.map((s) => `<option value="${esc(s.id)}">${esc(s.label)} (${fmtNum(s.rows)}, ${(s.bytes / 1e6).toFixed(2)} MB)</option>`).join("");
    }
  }

  function getActiveCatalogRows() {
    if (state.genomeSub === "refseq") {
      return state.data.refseq_assemblies.map((rs) => ({
        id: rs.acc,
        acc: rs.acc,
        paired: rs.paired,
        repo: "NCBI RefSeq",
        repo_url: ncbiGenomeUrl(rs.acc),
        scope: "refseq-phase2-target",
        level: rs.level,
        status: rs.status,
        src: "RefSeq",
        in_rs211: true,
        is_ref: true,
        has_ann: true,
        genes: rs.pc_genes,
        bioproject: rs.bioproject,
        org: rs.org,
        clade: rs.clade,
        order: rs.order,
        family: rs.family,
        genus: (rs.sp || rs.org || "").split(" ")[0],
        species: rs.sp || rs.org,
        size_bp: Math.round((rs.size_mb || 0) * 1e6),
        n50: null,
        gc_pct: null,
        date: rs.ann_date || "",
        pp_status: rs.local ? "RefSeq core (local Tier A)" : "RefSeq (NCBI / Zenodo)",
        doi: "",
        pub_yr: null,
        is_core: rs.local,
        _rs: rs,
      }));
    }
    const allLoaded = [];
    for (const rows of state.loadedGenomeShards.values()) {
      for (const r of rows) allLoaded.push(r);
    }
    if (state.genomeSub === "pubplant") {
      return allLoaded.filter((r) => r.pp_status.startsWith("PubPlant"));
    }
    return allLoaded;
  }

  function matchesQuery(fields, q) {
    if (!q) return true;
    const ql = q.toLowerCase();
    return fields.some((f) => f && String(f).toLowerCase().includes(ql));
  }

  function renderGenomes() {
    $("count-sub-ref").textContent = fmtNum(state.data.ref_genomes.length);
    $("count-sub-refseq").textContent = fmtNum(state.data.refseq_assemblies.length);
    $("count-sub-pubplant").textContent = fmtNum(state.data.counts.pubplant_embryophyta_species);
    $("count-sub-all").textContent = fmtNum(state.data.counts.total_listed_records);

    const hasFilters = !!(state.query || state.cladeFilter !== "all" || state.levelFilter !== "all" || state.repoFilter !== "all" || state.ppFilter !== "all");
    $("reset-filters").hidden = !hasFilters;
    $("search-clear").hidden = !state.query;
    if ($("search-kbd")) $("search-kbd").hidden = !!state.query;

    if (state.genomeSub === "ref") {
      renderRefCore();
      return;
    }

    updateShardBar();
    let rows = getActiveCatalogRows();
    const q = state.query.trim();
    rows = rows.filter((r) => {
      if (state.cladeFilter !== "all" && r.clade !== state.cladeFilter) return false;
      if (state.levelFilter !== "all") {
        if (state.levelFilter === "external" && r.src !== "External") return false;
        if (state.levelFilter !== "external" && r.level !== state.levelFilter) return false;
      }
      if (state.repoFilter !== "all") {
        if (state.repoFilter === "External" && r.src !== "External") return false;
        if (state.repoFilter !== "External" && r.repo !== state.repoFilter) return false;
      }
      if (state.ppFilter !== "all" && r.pp_status !== state.ppFilter && state.genomeSub !== "refseq") return false;
      if (state.taxidParam && String(r.taxid || "") !== state.taxidParam && String(r.sp_taxid || "") !== state.taxidParam) return false;
      return matchesQuery([r.org, r.species, r.family, r.order, r.clade, r.acc, r.paired, r.bioproject, r.doi, r.repo, r.taxid], q);
    });

    if (state.sortBy === "size_desc") rows.sort((a, b) => (b.size_bp || 0) - (a.size_bp || 0));
    else if (state.sortBy === "size_asc") rows.sort((a, b) => (a.size_bp || 1e15) - (b.size_bp || 1e15));
    else if (state.sortBy === "n50_desc") rows.sort((a, b) => (b.n50 || 0) - (a.n50 || 0));
    else if (state.sortBy === "date_desc") rows.sort((a, b) => String(b.date || "").localeCompare(String(a.date || "")));

    state.lastFilteredGenomes = rows;
    const headingMap = {
      refseq: "NCBI RefSeq Embryophyta (211 assemblies)",
      pubplant: "PubPlant Angiosperms & Land Plants",
      all: "All Listed Embryophyta Genomes (NCBI + External)",
    };
    $("catalog-heading").textContent = headingMap[state.genomeSub] || "Genome catalog";

    if ((state.genomeSub === "all" || state.genomeSub === "pubplant") && state.loadedGenomeShards.size === 0) {
      $("catalog-summary").textContent = "Click a clade chip above, pick a shard, or click 'Load all shards (4.1 MB)' to search the full 10,733-record catalog.";
      $("catalog-tbody").innerHTML = "";
      $("catalog-pagination").hidden = true;
      $("catalog-empty").hidden = false;
      $("catalog-empty").textContent = "No genome shards loaded yet — click 'Load all shards (4.1 MB)' or choose a clade above.";
      return;
    }

    const total = rows.length;
    const pages = Math.max(1, Math.ceil(total / state.pageSize));
    if (state.page > pages) state.page = pages;
    const start = (state.page - 1) * state.pageSize;
    const slice = rows.slice(start, start + state.pageSize);

    $("catalog-summary").textContent = `${fmtNum(total)} matching records (showing ${total ? start + 1 : 0}–${Math.min(start + state.pageSize, total)}).`;
    $("catalog-empty").hidden = total > 0;
    $("catalog-empty").textContent = "No genomes match the current search and filters.";
    $("catalog-pagination").hidden = total <= state.pageSize;
    $("pagination-info").textContent = `Page ${state.page} of ${pages} (${fmtNum(total)} rows)`;
    $("page-prev").disabled = state.page <= 1;
    $("page-next").disabled = state.page >= pages;

    $("catalog-tbody").innerHTML = slice.map((r) => {
      const accHtml = r.acc
        ? `<a href="${esc(ncbiGenomeUrl(r.acc))}" target="_blank" rel="noopener noreferrer" class="mono-id">${esc(r.acc)}</a>` +
          (r.paired ? `<div class="cell-sub mono">${esc(r.paired)}</div>` : "")
        : `<span class="badge badge-ext">No NCBI acc</span><div class="cell-sub">${esc(r.repo)}</div>`;

      const statusBadgeHtml = r.status === "suppressed"
        ? ` <span class="badge badge-suppressed">suppressed</span>`
        : "";
      const scopeBadgeHtml = r.src === "External"
        ? `<span class="badge badge-ext">metadata-only</span>`
        : r.in_rs211
          ? `<span class="badge badge-local">RefSeq</span>${statusBadgeHtml}`
          : `<span class="badge badge-hosted">GenBank</span>`;

      const doiHtml = r.doi
        ? `<a href="${esc(doiUrl(r.doi))}" target="_blank" rel="noopener noreferrer" class="mono-id" style="font-size:0.75rem;">${esc(r.doi)}</a>`
        : (r.repo_url && r.src === "External" ? `<a href="${esc(safeUrl(r.repo_url))}" target="_blank" rel="noopener noreferrer">Repo link</a>` : "—");

      const ppSub = r._rs
        ? (r._rs.local ? `<span class="badge badge-local">Local Tier A</span>` : `<span class="badge badge-hosted">NCBI / Zenodo</span>`)
        : `<div class="cell-sub">${esc(r.pp_status)}</div>`;

      return `
        <tr>
          <td>
            <button type="button" class="species-btn italic" data-genome-detail="${esc(r.id)}">${esc(r.org || r.species)}</button>
            ${r.species && r.species !== r.org ? `<div class="cell-sub italic">${esc(r.species)}</div>` : ""}
          </td>
          <td><div>${esc(r.clade)}</div><div class="cell-sub">${esc(r.family || r.order || "")}</div></td>
          <td>${accHtml}</td>
          <td class="num"><div>${fmtSize(r.size_bp)}</div><div class="cell-sub mono">${r.n50 ? "N50 " + fmtN50(r.n50) : ""}${r.gc_pct != null ? " · " + r.gc_pct + "%" : ""}</div></td>
          <td><div>${esc(r.level || "External")}</div><div style="margin-top:3px;">${scopeBadgeHtml}</div></td>
          <td>${ppSub}${r.doi ? `<div class="cell-sub">${doiHtml}</div>` : (r.src === "External" ? `<div class="cell-sub">${doiHtml}</div>` : "")}</td>
          <td class="mono" style="font-size:0.78rem;white-space:nowrap;">${esc(r.date || (r.pub_yr ? String(r.pub_yr) : "—"))}</td>
        </tr>`;
    }).join("");

    $("catalog-tbody").querySelectorAll("[data-genome-detail]").forEach((btn) => {
      btn.addEventListener("click", () => {
        const row = slice.find((x) => x.id === btn.dataset.genomeDetail);
        if (row) openGenomeDrawer(row, btn);
      });
    });
  }

  function renderRefCore() {
    const q = state.query.trim();
    const rows = state.data.ref_genomes.filter((r) => {
      if (state.cladeFilter !== "all" && r.clade_group !== state.cladeFilter) return false;
      return matchesQuery([r.organism_name, r.species, r.family, r.order, r.clade_group, r.assembly_accession, r.rationale, r.publication_doi], q);
    });
    $("ref-empty").hidden = rows.length > 0;
    $("ref-tbody").innerHTML = rows.map((r) => {
      const rs = state.rsByAcc.get(r.assembly_accession);
      const scopeHtml = r.local_genes_proteins_tier_a
        ? `<span class="badge badge-local">RefSeq · Local Tier A</span>`
        : `<span class="badge badge-ext">metadata-only (non-RefSeq)</span>`;
      const genesCell = rs
        ? `<div>${fmtNum(rs.genes)} genes</div><div class="cell-sub mono">${fmtNum(rs.prots)} prots</div>`
        : `<span class="cell-sub">Not in RefSeq 211</span>`;
      const bridgeHtml = r.local_genes_proteins_tier_a
        ? `<button type="button" class="copy-mini" data-jump-genes="${esc(r.assembly_accession)}">Genes</button> ` +
          `<button type="button" class="copy-mini" data-jump-prots="${esc(r.assembly_accession)}">Proteins</button> ` +
          `<a href="${esc(openPlantNlrUrl(r.species))}" target="_blank" rel="noopener noreferrer" style="font-size:0.74rem;">OpenPlantNLR↗</a>`
        : `<a href="${esc(openPlantNlrUrl(r.species))}" target="_blank" rel="noopener noreferrer" style="font-size:0.74rem;">OpenPlantNLR↗</a>`;
      return `
        <tr>
          <td><div class="italic" style="font-weight:600;">${esc(r.organism_name)}</div><div class="cell-sub">${esc(r.rationale)}</div></td>
          <td><div>${esc(r.clade_group)}</div><div class="cell-sub">${esc(r.family || r.order)}</div></td>
          <td><a href="${esc(ncbiGenomeUrl(r.assembly_accession))}" target="_blank" rel="noopener noreferrer" class="mono-id">${esc(r.assembly_accession)}</a><div style="margin-top:3px;">${scopeHtml}</div></td>
          <td class="num">${fmtSizeMb(r.size_mb)}</td>
          <td>${genesCell}</td>
          <td>${rs ? buscoCellHtml(rs) : `<span class="cell-sub">GenBank only</span>`}</td>
          <td>${bridgeHtml}</td>
        </tr>`;
    }).join("");

    $("ref-tbody").querySelectorAll("[data-jump-genes]").forEach((btn) => {
      btn.addEventListener("click", () => {
        state.genesAsm = btn.dataset.jumpGenes;
        $("genes-asm-select").value = state.genesAsm;
        state.genesPage = 1;
        switchView("genes");
      });
    });
    $("ref-tbody").querySelectorAll("[data-jump-prots]").forEach((btn) => {
      btn.addEventListener("click", () => {
        state.proteinsAsm = btn.dataset.jumpProts;
        $("proteins-asm-select").value = state.proteinsAsm;
        state.proteinsPage = 1;
        switchView("proteins");
      });
    });
  }

  /* ---------- Histograms helper ---------- */
  function renderHistogramCard(title, obj) {
    const entries = Object.entries(obj || {});
    const maxVal = Math.max(1, ...entries.map(([, v]) => v));
    return `
      <div class="hist-card">
        <h3>${esc(title)}</h3>
        ${entries.map(([lbl, val]) => `
          <div class="hist-row">
            <span class="mono hist-label" title="${esc(lbl)}">${esc(lbl)}</span>
            <div class="hist-track"><div class="hist-fill" style="width:${(100 * val / maxVal).toFixed(1)}%;"></div></div>
            <span class="hist-val">${fmtCompact(val)}</span>
          </div>
        `).join("")}
      </div>`;
  }

  /* ---------- Genes Tab ---------- */
  function renderGenesRollup() {
    const rt = state.data.refseq_totals;
    const allRs = state.data.refseq_assemblies;

    // Aggregate gene length hist & top biotypes across all 211
    const gHist = {};
    for (const rs of allRs) {
      for (const [k, v] of Object.entries(rs.gene_hist || {})) gHist[k] = (gHist[k] || 0) + v;
    }
    const topBio = Object.fromEntries(Object.entries(rt.biotypes || {}).slice(0, 7));
    $("genes-hist-grid").innerHTML =
      renderHistogramCard("Gene length distribution (bp, all 211 RefSeqs)", gHist) +
      renderHistogramCard("Top gene biotypes (all 211 RefSeqs)", topBio);

    let rows = allRs;
    if (state.genesRollupFilter === "local") rows = allRs.filter((r) => r.local);
    else if (state.genesRollupFilter === "hosted") rows = allRs.filter((r) => !r.local);
    $("genes-rollup-summary").textContent = `Showing ${rows.length} of 211 RefSeq assemblies (${fmtNum(rt.genes_total)} total genes; ${fmtNum(rt.protein_coding_genes)} protein-coding).`;

    $("genes-rollup-tbody").innerHTML = rows.map((r) => {
      const sup = r.status === "suppressed" ? ` <span class="badge badge-suppressed">suppressed</span>` : "";
      const action = r.local
        ? `<button type="button" class="copy-mini" data-pick-gene-asm="${esc(r.acc)}">Inspect locally</button>`
        : `<a href="${esc(ncbiGenomeUrl(r.acc))}" target="_blank" rel="noopener noreferrer" style="font-size:0.74rem;">NCBI↗</a>`;
      return `
        <tr>
          <td><span class="italic" style="font-weight:500;">${esc(r.org)}</span>${sup}<div class="cell-sub mono">${esc(r.acc)}</div></td>
          <td><div>${esc(r.clade)}</div><div class="cell-sub">${esc(r.family)}</div></td>
          <td class="num">${fmtNum(r.genes)}</td>
          <td class="num">${fmtNum(r.pc_genes)}</td>
          <td class="num">${fmtNum(r.go_g)}</td>
          <td class="num">${fmtNum(r.nlr_g)}</td>
          <td>${hostingBadge(r)} ${action}</td>
        </tr>`;
    }).join("");

    $("genes-rollup-tbody").querySelectorAll("[data-pick-gene-asm]").forEach((btn) => {
      btn.addEventListener("click", () => {
        state.genesAsm = btn.dataset.pickGeneAsm;
        $("genes-asm-select").value = state.genesAsm;
        state.genesPage = 1;
        ensureGenesShard(state.genesAsm);
        $("genes-asm-select").scrollIntoView({ behavior: "smooth", block: "center" });
      });
    });

    const sel = $("genes-asm-select");
    if (!sel.options.length) {
      const locals = allRs.filter((r) => r.local);
      sel.innerHTML = locals.map((r) => `<option value="${esc(r.acc)}">${esc(r.org)} (${r.acc} — ${fmtNum(r.genes)} genes)</option>`).join("");
      sel.value = state.genesAsm;
    }
  }

  async function ensureGenesShard(acc) {
    if (state.genesCache.has(acc)) {
      renderGenesTable();
      return;
    }
    const status = $("genes-status");
    status.hidden = false;
    status.textContent = `Loading local Tier A gene shard for ${acc}...`;
    try {
      const payload = await fetchMaybeGzJson(`./data/shards/genes/${encodeURIComponent(acc)}.json.gz`);
      state.genesCache.set(acc, payload);
      status.hidden = true;
    } catch (err) {
      status.textContent = `Could not load ./data/shards/genes/${acc}.json.gz: ${err.message}`;
    }
    renderGenesTable();
  }

  function renderGenesTable() {
    const payload = state.genesCache.get(state.genesAsm);
    if (!payload) return;
    const rows = payload.rows || [];
    // Columns: [gene_id, locus_tag, symbol, product, biotype, chrom, start, end, strand, length_bp, isoforms, primary_prot, go_count, nlr_candidate]
    const bioSel = $("genes-biotype-filter");
    const curBio = state.genesBiotype;
    const bios = [...new Set(rows.map((r) => r[4]))].sort();
    bioSel.innerHTML = `<option value="all">All biotypes</option>` + bios.map((b) => `<option value="${esc(b)}">${esc(b)}</option>`).join("");
    bioSel.value = bios.includes(curBio) ? curBio : "all";

    const q = state.genesQuery.trim().toLowerCase();
    const filtered = rows.filter((r) => {
      if (state.genesBiotype !== "all" && r[4] !== state.genesBiotype) return false;
      if (state.genesNlrOnly && !r[13]) return false;
      if (state.genesGoOnly && !r[12]) return false;
      if (!q) return true;
      return String(r[0]).includes(q) || String(r[1]).toLowerCase().includes(q) || String(r[2]).toLowerCase().includes(q) || String(r[3]).toLowerCase().includes(q) || String(r[5]).toLowerCase().includes(q) || String(r[11]).toLowerCase().includes(q);
    });
    state.genesFiltered = filtered;

    $("genes-search-clear").hidden = !state.genesQuery;
    const total = filtered.length;
    const pages = Math.max(1, Math.ceil(total / 50));
    if (state.genesPage > pages) state.genesPage = pages;
    const start = (state.genesPage - 1) * 50;
    const slice = filtered.slice(start, start + 50);

    $("genes-summary").textContent = `${payload.organism} (${payload.accession}): ${fmtNum(total)} matching genes of ${fmtNum(rows.length)}.`;
    $("genes-empty").hidden = total > 0;
    $("genes-pagination").hidden = total <= 50;
    $("genes-pagination-info").textContent = `Page ${state.genesPage} of ${pages} (${fmtNum(total)} rows)`;
    $("genes-page-prev").disabled = state.genesPage <= 1;
    $("genes-page-next").disabled = state.genesPage >= pages;

    $("genes-tbody").innerHTML = slice.map((r) => `
      <tr>
        <td><a href="${esc(ncbiGeneUrl(r[0]))}" target="_blank" rel="noopener noreferrer" class="mono-id">${esc(r[0])}</a><div class="cell-sub mono">${esc(r[1])}</div></td>
        <td class="mono">${esc(r[2] || "—")}</td>
        <td>${esc(r[3] || "—")}${r[13] ? ` <span class="badge badge-nlr">NLR screen</span>` : ""}</td>
        <td><span class="mono" style="font-size:0.78rem;">${esc(r[4])}</span>${r[12] ? `<div class="cell-sub">${r[12]} GO</div>` : ""}</td>
        <td class="mono" style="font-size:0.76rem;white-space:nowrap;">${esc(r[5])}:${fmtNum(r[6])}–${fmtNum(r[7])} (${esc(r[8])})</td>
        <td class="num"><div>${fmtNum(r[9])} bp</div><div class="cell-sub">${r[10]} iso</div></td>
        <td>${r[11] ? `<a href="${esc(ncbiProteinUrl(r[11]))}" target="_blank" rel="noopener noreferrer" class="mono-id" style="font-size:0.75rem;">${esc(r[11])}</a>` : "—"}</td>
      </tr>
    `).join("");
  }

  /* ---------- Proteins Tab ---------- */
  function renderProteinsRollup() {
    const rt = state.data.refseq_totals;
    const allRs = state.data.refseq_assemblies;

    const aHist = {};
    const buscoBuckets = { ">=98%": 0, "95-97.9%": 0, "90-94.9%": 0, "80-89.9%": 0, "<80%": 0, "NCBI unreported (supp)": 0 };
    for (const rs of allRs) {
      for (const [k, v] of Object.entries(rs.aa_hist || {})) aHist[k] = (aHist[k] || 0) + v;
      if (rs.busco.source === "Not reported by NCBI") buscoBuckets["NCBI unreported (supp)"] += 1;
      else if (rs.busco.complete_pct >= 98) buscoBuckets[">=98%"] += 1;
      else if (rs.busco.complete_pct >= 95) buscoBuckets["95-97.9%"] += 1;
      else if (rs.busco.complete_pct >= 90) buscoBuckets["90-94.9%"] += 1;
      else if (rs.busco.complete_pct >= 80) buscoBuckets["80-89.9%"] += 1;
      else buscoBuckets["<80%"] += 1;
    }

    $("proteins-hist-grid").innerHTML =
      renderHistogramCard("Protein length distribution (aa, all 211 RefSeqs)", aHist) +
      renderHistogramCard("NCBI RefSeq BUSCO completeness (mixed lineages)", buscoBuckets);

    let rows = allRs;
    if (state.proteinsRollupFilter === "local") rows = allRs.filter((r) => r.local);
    else if (state.proteinsRollupFilter === "hosted") rows = allRs.filter((r) => !r.local);
    else if (state.proteinsRollupFilter === "unreported") rows = allRs.filter((r) => r.busco.source === "Not reported by NCBI");
    $("proteins-rollup-summary").textContent = `Showing ${rows.length} of 211 RefSeq assemblies (${fmtNum(rt.proteins_total)} proteins; ${fmtNum(rt.longest_isoform_proteins)} longest isoforms).`;

    $("proteins-rollup-tbody").innerHTML = rows.map((r) => {
      const sup = r.status === "suppressed" ? ` <span class="badge badge-suppressed">suppressed</span>` : "";
      const action = r.local
        ? `<button type="button" class="copy-mini" data-pick-prot-asm="${esc(r.acc)}">Inspect locally</button>`
        : `<a href="${esc(ncbiGenomeUrl(r.acc))}" target="_blank" rel="noopener noreferrer" style="font-size:0.74rem;">NCBI↗</a>`;
      return `
        <tr>
          <td><span class="italic" style="font-weight:500;">${esc(r.org)}</span>${sup}<div class="cell-sub mono">${esc(r.acc)}</div></td>
          <td class="num"><div>${fmtNum(r.prots)}</div><div class="cell-sub">+${fmtNum(r.iso_extra)} iso</div></td>
          <td class="num">${r.mean_aa} aa</td>
          <td class="num">${fmtNum(r.nlr_p)}</td>
          <td>${buscoCellHtml(r)}</td>
          <td>${hostingBadge(r)} ${action}</td>
        </tr>`;
    }).join("");

    $("proteins-rollup-tbody").querySelectorAll("[data-pick-prot-asm]").forEach((btn) => {
      btn.addEventListener("click", () => {
        state.proteinsAsm = btn.dataset.pickProtAsm;
        $("proteins-asm-select").value = state.proteinsAsm;
        state.proteinsPage = 1;
        ensureProteinsShard(state.proteinsAsm);
        $("proteins-asm-select").scrollIntoView({ behavior: "smooth", block: "center" });
      });
    });

    const sel = $("proteins-asm-select");
    if (!sel.options.length) {
      const locals = allRs.filter((r) => r.local);
      sel.innerHTML = locals.map((r) => `<option value="${esc(r.acc)}">${esc(r.org)} (${r.acc} — ${fmtNum(r.prots)} proteins)</option>`).join("");
      sel.value = state.proteinsAsm;
    }
  }

  async function ensureProteinsShard(acc) {
    if (state.proteinsCache.has(acc)) {
      renderProteinsTable();
      return;
    }
    const status = $("proteins-status");
    status.hidden = false;
    status.textContent = `Loading local Tier A protein shard for ${acc}...`;
    try {
      const payload = await fetchMaybeGzJson(`./data/shards/proteins/${encodeURIComponent(acc)}.json.gz`);
      state.proteinsCache.set(acc, payload);
      status.hidden = true;
    } catch (err) {
      status.textContent = `Could not load ./data/shards/proteins/${acc}.json.gz: ${err.message}`;
    }
    renderProteinsTable();
  }

  function renderProteinsTable() {
    const payload = state.proteinsCache.get(state.proteinsAsm);
    if (!payload) return;
    const rows = payload.rows || [];
    // Columns: [protein_acc, gene_id, locus_tag, product, length_aa, mw_kda, is_longest, sha256, go_count, nlr_candidate]
    const q = state.proteinsQuery.trim().toLowerCase();
    const filtered = rows.filter((r) => {
      if (state.proteinsLongestOnly && !r[6]) return false;
      if (state.proteinsNlrOnly && !r[9]) return false;
      if (!q) return true;
      return String(r[0]).toLowerCase().includes(q) || String(r[1]).includes(q) || String(r[2]).toLowerCase().includes(q) || String(r[3]).toLowerCase().includes(q) || String(r[7]).toLowerCase().includes(q);
    });
    state.proteinsFiltered = filtered;

    $("proteins-search-clear").hidden = !state.proteinsQuery;
    const total = filtered.length;
    const pages = Math.max(1, Math.ceil(total / 50));
    if (state.proteinsPage > pages) state.proteinsPage = pages;
    const start = (state.proteinsPage - 1) * 50;
    const slice = filtered.slice(start, start + 50);

    $("proteins-summary").textContent = `${payload.organism} (${payload.accession}): ${fmtNum(total)} matching proteins of ${fmtNum(rows.length)}.`;
    $("proteins-empty").hidden = total > 0;
    $("proteins-pagination").hidden = total <= 50;
    $("proteins-pagination-info").textContent = `Page ${state.proteinsPage} of ${pages} (${fmtNum(total)} rows)`;
    $("proteins-page-prev").disabled = state.proteinsPage <= 1;
    $("proteins-page-next").disabled = state.proteinsPage >= pages;

    $("proteins-tbody").innerHTML = slice.map((r) => `
      <tr>
        <td><a href="${esc(ncbiProteinUrl(r[0]))}" target="_blank" rel="noopener noreferrer" class="mono-id">${esc(r[0])}</a></td>
        <td><a href="${esc(ncbiGeneUrl(r[1]))}" target="_blank" rel="noopener noreferrer" class="mono-id" style="font-size:0.78rem;">${esc(r[1] || "—")}</a><div class="cell-sub mono">${esc(r[2])}</div></td>
        <td>${esc(r[3] || "—")}${r[9] ? ` <span class="badge badge-nlr">OpenPlantNLR?</span>` : ""}</td>
        <td class="num"><div>${fmtNum(r[4])} aa</div><div class="cell-sub mono">${r[5]} kDa</div></td>
        <td>${r[6] ? `<span class="badge badge-tier-a">Longest</span>` : `<span class="badge badge-hosted">Isoform</span>`}${r[8] ? `<div class="cell-sub">${r[8]} GO</div>` : ""}</td>
        <td><span class="sha-cell"><code title="${esc(r[7])}">${esc(r[7].slice(0, 12))}…</code><button type="button" class="copy-mini" data-copy-sha="${esc(r[7])}">Copy</button></span></td>
      </tr>
    `).join("");

    $("proteins-tbody").querySelectorAll("[data-copy-sha]").forEach((btn) => {
      btn.addEventListener("click", () => copyText(btn.dataset.copySha, btn));
    });
  }

  /* ---------- Literature Tab ---------- */
  function renderLiterature() {
    const entries = state.litEntries || state.data.lit_summary.preview || [];
    const cladeSel = $("lit-clade-filter");
    if (cladeSel.options.length <= 1) {
      for (const c of state.data.clades.clades || []) {
        cladeSel.add(new Option(c.clade_group, c.clade_group));
      }
    }
    const q = state.litQuery.trim().toLowerCase();
    let rows = entries.filter((e) => {
      if (state.litClade !== "all" && !(e.clades || []).includes(state.litClade)) return false;
      if (state.litMatch !== "all" && e.match_status !== state.litMatch) return false;
      if (!q) return true;
      return matchesQuery([e.title, e.authors, e.journal, e.doi, e.primary_family, ...(e.species || []), ...(e.assembly_accessions || []), ...(e.repositories || [])], q);
    });

    const sortMap = {
      year_desc: (a, b) => (b.year || 0) - (a.year || 0) || b.species_count - a.species_count,
      year_asc: (a, b) => (a.year || 9999) - (b.year || 9999),
      family_asc: (a, b) => (a.primary_family || "zzz").localeCompare(b.primary_family || "zzz"),
      clade_asc: (a, b) => (a.primary_clade || "zzz").localeCompare(b.primary_clade || "zzz"),
      repo_asc: (a, b) => (a.primary_repository || "zzz").localeCompare(b.primary_repository || "zzz"),
      match_asc: (a, b) => (a.match_status || "").localeCompare(b.match_status || ""),
      species_desc: (a, b) => b.species_count - a.species_count,
    };
    rows.sort(sortMap[state.litSort] || sortMap.year_desc);

    $("lit-search-clear").hidden = !state.litQuery;
    const total = rows.length;
    const pages = Math.max(1, Math.ceil(total / 50));
    if (state.litPage > pages) state.litPage = pages;
    const start = (state.litPage - 1) * 50;
    const slice = rows.slice(start, start + 50);

    const statusSuffix = state.litLoading ? " (loading full 1,993-paper shard...)" : (state.litEntries ? "" : " (preview)");
    $("lit-summary").textContent = `${fmtNum(total)} peer-reviewed publications${statusSuffix}.`;
    $("lit-empty").hidden = total > 0;
    $("lit-pagination").hidden = total <= 50;
    $("lit-pagination-info").textContent = `Page ${state.litPage} of ${pages} (${fmtNum(total)} papers)`;
    $("lit-page-prev").disabled = state.litPage <= 1;
    $("lit-page-next").disabled = state.litPage >= pages;

    $("lit-tbody").innerHTML = slice.map((e) => {
      const mBadge = e.match_status === "PubPlant + NCBI matched"
        ? "badge-tier-a"
        : e.match_status === "Mixed (NCBI + External)"
          ? "badge-tier-b"
          : "badge-ext";
      const accsHtml = (e.assembly_accessions || []).slice(0, 2).map((a) => `<a href="${esc(ncbiGenomeUrl(a))}" target="_blank" rel="noopener noreferrer" class="mono-id" style="font-size:0.73rem;">${esc(a)}</a>`).join(" ");
      return `
        <tr>
          <td class="mono">${esc(e.year || "—")}</td>
          <td><div style="font-weight:500;">${esc(e.title)}</div><div class="cell-sub">${esc(e.authors)}${e.journal ? ` · <em>${esc(e.journal)}</em>` : ""}</div></td>
          <td><div class="italic">${esc(e.primary_species)}${e.species_count > 1 ? ` <span class="cell-sub">+${e.species_count - 1}</span>` : ""}</div><div class="cell-sub">${esc(e.primary_family)}</div></td>
          <td>${esc(e.primary_clade)}</td>
          <td><span class="badge ${mBadge}">${esc(e.match_status === "PubPlant-only (non-NCBI, metadata-only)" ? "External (metadata-only)" : e.match_status)}</span><div class="cell-sub">${esc(e.primary_repository)}</div></td>
          <td><a href="${esc(doiUrl(e.doi))}" target="_blank" rel="noopener noreferrer" class="mono-id" style="font-size:0.74rem;">${esc(e.doi)}</a>${accsHtml ? `<div class="cell-sub">${accsHtml}</div>` : ""}</td>
        </tr>`;
    }).join("");
  }

  /* ---------- Clade Tree Tab ---------- */
  function renderCladeTree() {
    const fams = state.data.clades.major_families || [];
    $("major-families-grid").innerHTML = fams.map((f) => `
      <button type="button" class="fam-card" data-fam-jump="${esc(f.family)}" data-fam-clade="${esc(f.clade_group)}">
        <span class="fam-card-name">${esc(f.family)}</span>
        <span class="fam-card-clade">${esc(f.clade_group)} · ${esc(f.order)}</span>
        <span class="fam-card-stats">${fmtNum(f.pubplant_species)} PP spp. · ${fmtNum(f.records)} rec · ${f.refseq_211} RefSeq</span>
      </button>
    `).join("");

    $("major-families-grid").querySelectorAll("[data-fam-jump]").forEach((btn) => {
      btn.addEventListener("click", async () => {
        state.query = btn.dataset.famJump;
        state.cladeFilter = btn.dataset.famClade;
        $("global-search").value = state.query;
        buildCladeFilterPills();
        switchView("genomes", { sub: "all" });
        await loadCladeShards(state.cladeFilter);
        renderGenomes();
      });
    });

    const treeEl = $("clade-tree");
    const clades = state.data.clades.clades || [];
    treeEl.innerHTML = `<ul class="tree-list">${clades.map((cl) => {
      const open = state.expandedClades.has(cl.slug);
      const ordersHtml = open ? `<ul class="tree-list">${cl.orders.slice(0, 40).map((od) => {
        const oKey = `${cl.slug}/${od.slug}`;
        const oOpen = state.expandedOrders.has(oKey);
        const famsHtml = oOpen ? `<ul class="tree-list">${od.families.slice(0, 30).map((fm) => `
          <li class="tree-node">
            <div class="tree-row">
              <button type="button" class="tree-label" data-tree-jump="${esc(fm.family)}" data-tree-clade="${esc(cl.clade_group)}">${esc(fm.family)} <span class="cell-sub">(family)</span></button>
              <span class="tree-stats">${fmtNum(fm.records)} rec · ${fmtNum(fm.pubplant_species)} PP · ${fm.refseq_211} RS</span>
            </div>
          </li>`).join("")}</ul>` : "";
        return `
          <li class="tree-node">
            <div class="tree-row">
              <button type="button" class="tree-toggle" data-toggle-order="${esc(oKey)}" aria-expanded="${oOpen}">${oOpen ? "−" : "+"}</button>
              <button type="button" class="tree-label" data-tree-jump="${esc(od.order)}" data-tree-clade="${esc(cl.clade_group)}">${esc(od.order)}</button>
              <span class="tree-stats">${fmtNum(od.records)} rec · ${od.families_count} fams · ${od.refseq_211} RS</span>
            </div>
            ${famsHtml}
          </li>`;
      }).join("")}</ul>` : "";

      return `
        <li class="tree-node">
          <div class="tree-row">
            <button type="button" class="tree-toggle" data-toggle-clade="${esc(cl.slug)}" aria-expanded="${open}">${open ? "−" : "+"}</button>
            <button type="button" class="tree-label" style="font-weight:600;" data-tree-jump="" data-tree-clade="${esc(cl.clade_group)}">${esc(cl.clade_group)}</button>
            <span class="tree-stats">${fmtNum(cl.records)} rec · ${fmtNum(cl.species)} spp. · ${fmtNum(cl.pubplant_only)} Ext. · ${cl.refseq_211} RS</span>
          </div>
          ${ordersHtml}
        </li>`;
    }).join("")}</ul>`;

    treeEl.querySelectorAll("[data-toggle-clade]").forEach((btn) => {
      btn.addEventListener("click", () => {
        const k = btn.dataset.toggleClade;
        if (state.expandedClades.has(k)) state.expandedClades.delete(k);
        else state.expandedClades.add(k);
        renderCladeTree();
      });
    });
    treeEl.querySelectorAll("[data-toggle-order]").forEach((btn) => {
      btn.addEventListener("click", () => {
        const k = btn.dataset.toggleOrder;
        if (state.expandedOrders.has(k)) state.expandedOrders.delete(k);
        else state.expandedOrders.add(k);
        renderCladeTree();
      });
    });
    treeEl.querySelectorAll("[data-tree-jump]").forEach((btn) => {
      btn.addEventListener("click", async () => {
        state.cladeFilter = btn.dataset.treeClade;
        state.query = btn.dataset.treeJump;
        $("global-search").value = state.query;
        buildCladeFilterPills();
        switchView("genomes", { sub: "all" });
        await loadCladeShards(state.cladeFilter);
        renderGenomes();
      });
    });

    const og = state.data.summary.pubplant_outgroup_by_division || {};
    $("outgroups-tbody").innerHTML = Object.entries(og).map(([k, v]) => `
      <tr><th scope="row">${esc(k)}</th><td class="num">${fmtNum(v)}</td></tr>
    `).join("");
  }

  /* ---------- Detail Drawer ---------- */
  function openGenomeDrawer(row, triggerBtn) {
    state.lastFocused = triggerBtn || document.activeElement;
    $("drawer-kicker").textContent = `${row.clade}${row.family ? " · " + row.family : ""}`;
    $("drawer-title").textContent = row.org || row.species;
    const links = [];
    if (row.acc) links.push(`<a class="btn btn--secondary btn--sm" href="${esc(ncbiGenomeUrl(row.acc))}" target="_blank" rel="noopener noreferrer">NCBI Datasets ↗</a>`);
    if (row.doi) links.push(`<a class="btn btn--secondary btn--sm" href="${esc(doiUrl(row.doi))}" target="_blank" rel="noopener noreferrer">Publication DOI ↗</a>`);
    if (row.repo_url && row.src === "External") links.push(`<a class="btn btn--secondary btn--sm" href="${esc(safeUrl(row.repo_url))}" target="_blank" rel="noopener noreferrer">Source Repo ↗</a>`);
    links.push(`<a class="btn btn--secondary btn--sm" href="${esc(openPlantNlrUrl(row.species || row.org))}" target="_blank" rel="noopener noreferrer">OpenPlantNLR ↗</a>`);

    $("drawer-body").innerHTML = `
      <div class="hero-actions" style="margin-bottom:18px;">${links.join("")}</div>
      <dl class="kv-list">
        <dt>Record ID</dt><dd class="mono">${esc(row.id)}</dd>
        <dt>Assembly accession</dt><dd class="mono">${esc(row.acc || "None (non-NCBI, metadata-only)")}</dd>
        <dt>Paired accession</dt><dd class="mono">${esc(row.paired || "—")}</dd>
        <dt>Source repository</dt><dd>${esc(row.repo)}</dd>
        <dt>Record scope</dt><dd><span class="badge ${row.src === "External" ? "badge-ext" : (row.in_rs211 ? "badge-local" : "badge-hosted")}">${esc(row.scope)}</span></dd>
        <dt>Assembly level / status</dt><dd>${esc(row.level || "External")} / ${esc(row.status)}</dd>
        <dt>PubPlant status</dt><dd>${esc(row.pp_status)}</dd>
        <dt>Genome size / N50</dt><dd>${fmtSize(row.size_bp)} / ${fmtN50(row.n50)}</dd>
        <dt>GC %</dt><dd>${row.gc_pct != null ? row.gc_pct + "%" : "—"}</dd>
        <dt>TaxID / Species TaxID</dt><dd class="mono">${esc(row.taxid || "—")} / ${esc(row.sp_taxid || "—")}</dd>
        <dt>BioProject</dt><dd class="mono">${esc(row.bioproject || "—")}</dd>
        <dt>Order / Family / Genus</dt><dd>${esc(row.order || "—")} / ${esc(row.family || "—")} / <span class="italic">${esc(row.genus || "—")}</span></dd>
        <dt>Released / Pub year</dt><dd class="mono">${esc(row.date || row.pub_yr || "—")}</dd>
      </dl>
    `;
    $("drawer-backdrop").hidden = false;
    $("detail-drawer").hidden = false;
    $("drawer-close").focus();
  }

  function closeDrawer() {
    $("drawer-backdrop").hidden = true;
    $("detail-drawer").hidden = true;
    if (state.lastFocused && typeof state.lastFocused.focus === "function") state.lastFocused.focus();
  }

  /* ---------- Wiring & Init ---------- */
  function bindEvents() {
    $("brand-home").addEventListener("click", () => switchView("overview"));
    $("hero-open-genomes").addEventListener("click", () => switchView("genomes", { sub: "refseq" }));
    $("hero-open-ref").addEventListener("click", () => switchView("genomes", { sub: "ref" }));
    $("jump-refseq-btn").addEventListener("click", () => setGenomeSub("refseq"));

    document.querySelectorAll(".nav-tab").forEach((btn) => {
      btn.addEventListener("click", () => switchView(btn.dataset.view));
    });
    document.querySelectorAll("[data-open-view]").forEach((btn) => {
      btn.addEventListener("click", () => switchView(btn.dataset.openView));
    });
    document.querySelectorAll("[data-jump]").forEach((btn) => {
      btn.addEventListener("click", async () => {
        const tgt = btn.dataset.jump;
        if (tgt === "ref" || tgt === "refseq") {
          switchView("genomes", { sub: tgt });
        } else if (tgt === "pubplant") {
          switchView("genomes", { sub: "pubplant" });
          if (state.loadedGenomeShards.size === 0) await loadAllGenomeShards();
          renderGenomes();
        } else if (tgt === "all") {
          switchView("genomes", { sub: "all" });
          if (state.loadedGenomeShards.size === 0) await loadAllGenomeShards();
          renderGenomes();
        }
      });
    });

    ["ref", "refseq", "pubplant", "all"].forEach((s) => {
      $(`sub-${s}`).addEventListener("click", () => setGenomeSub(s));
    });

    $("load-shard-btn").addEventListener("click", () => ensureGenomeShard($("shard-select").value));
    $("load-all-shards-btn").addEventListener("click", () => loadAllGenomeShards());

    let searchTimer = null;
    $("global-search").addEventListener("input", (e) => {
      state.query = e.target.value;
      clearTimeout(searchTimer);
      searchTimer = setTimeout(() => { state.page = 1; renderGenomes(); }, 100);
    });
    $("search-clear").addEventListener("click", () => {
      state.query = "";
      $("global-search").value = "";
      state.page = 1;
      renderGenomes();
    });
    $("reset-filters").addEventListener("click", () => {
      state.query = "";
      state.cladeFilter = "all";
      state.levelFilter = "all";
      state.repoFilter = "all";
      state.ppFilter = "all";
      state.sortBy = "default";
      state.taxidParam = "";
      $("global-search").value = "";
      $("level-filter").value = "all";
      $("repo-filter").value = "all";
      $("pp-filter").value = "all";
      $("sort-select").value = "default";
      buildCladeFilterPills();
      state.page = 1;
      renderGenomes();
    });
    document.querySelectorAll("[data-query]").forEach((btn) => {
      btn.addEventListener("click", async () => {
        state.query = btn.dataset.query;
        $("global-search").value = state.query;
        if (state.genomeSub === "ref") setGenomeSub("refseq", false);
        state.page = 1;
        renderGenomes();
      });
    });

    $("level-filter").addEventListener("change", (e) => { state.levelFilter = e.target.value; state.page = 1; renderGenomes(); });
    $("repo-filter").addEventListener("change", (e) => { state.repoFilter = e.target.value; state.page = 1; renderGenomes(); });
    $("pp-filter").addEventListener("change", (e) => { state.ppFilter = e.target.value; state.page = 1; renderGenomes(); });
    $("sort-select").addEventListener("change", (e) => { state.sortBy = e.target.value; state.page = 1; renderGenomes(); });
    $("page-size-select").addEventListener("change", (e) => { state.pageSize = Number(e.target.value) || 50; state.page = 1; renderGenomes(); });
    $("page-prev").addEventListener("click", () => { if (state.page > 1) { state.page -= 1; renderGenomes(); } });
    $("page-next").addEventListener("click", () => { state.page += 1; renderGenomes(); });
    $("export-tsv-btn").addEventListener("click", () => {
      downloadTsv(
        "openplants_filtered.tsv",
        ["record_id", "assembly_accession", "source_repository", "record_scope", "organism_name", "clade_group", "family", "assembly_level", "size_bp", "pubplant_status", "publication_doi"],
        state.lastFilteredGenomes.map((r) => [r.id, r.acc, r.repo, r.scope, r.org, r.clade, r.family, r.level, r.size_bp, r.pp_status, r.doi])
      );
    });

    // Genes controls
    $("genes-rollup-filter").addEventListener("change", (e) => { state.genesRollupFilter = e.target.value; renderGenesRollup(); });
    $("genes-asm-select").addEventListener("change", (e) => { state.genesAsm = e.target.value; state.genesPage = 1; ensureGenesShard(state.genesAsm); });
    $("genes-search").addEventListener("input", (e) => { state.genesQuery = e.target.value; state.genesPage = 1; renderGenesTable(); });
    $("genes-search-clear").addEventListener("click", () => { state.genesQuery = ""; $("genes-search").value = ""; state.genesPage = 1; renderGenesTable(); });
    $("genes-biotype-filter").addEventListener("change", (e) => { state.genesBiotype = e.target.value; state.genesPage = 1; renderGenesTable(); });
    $("genes-toggle-nlr").addEventListener("change", (e) => { state.genesNlrOnly = e.target.checked; state.genesPage = 1; renderGenesTable(); });
    $("genes-toggle-go").addEventListener("change", (e) => { state.genesGoOnly = e.target.checked; state.genesPage = 1; renderGenesTable(); });
    $("genes-page-prev").addEventListener("click", () => { if (state.genesPage > 1) { state.genesPage -= 1; renderGenesTable(); } });
    $("genes-page-next").addEventListener("click", () => { state.genesPage += 1; renderGenesTable(); });
    $("genes-export-tsv-btn").addEventListener("click", () => {
      downloadTsv(
        `${state.genesAsm}_genes_filtered.tsv`,
        ["gene_id", "locus_tag", "symbol", "product", "biotype", "chrom", "start", "end", "strand", "length_bp", "isoforms", "primary_prot", "go_count", "nlr_candidate"],
        state.genesFiltered
      );
    });

    // Proteins controls
    $("proteins-rollup-filter").addEventListener("change", (e) => { state.proteinsRollupFilter = e.target.value; renderProteinsRollup(); });
    $("proteins-asm-select").addEventListener("change", (e) => { state.proteinsAsm = e.target.value; state.proteinsPage = 1; ensureProteinsShard(state.proteinsAsm); });
    $("proteins-search").addEventListener("input", (e) => { state.proteinsQuery = e.target.value; state.proteinsPage = 1; renderProteinsTable(); });
    $("proteins-search-clear").addEventListener("click", () => { state.proteinsQuery = ""; $("proteins-search").value = ""; state.proteinsPage = 1; renderProteinsTable(); });
    $("proteins-toggle-longest").addEventListener("change", (e) => { state.proteinsLongestOnly = e.target.checked; state.proteinsPage = 1; renderProteinsTable(); });
    $("proteins-toggle-nlr").addEventListener("change", (e) => { state.proteinsNlrOnly = e.target.checked; state.proteinsPage = 1; renderProteinsTable(); });
    $("proteins-page-prev").addEventListener("click", () => { if (state.proteinsPage > 1) { state.proteinsPage -= 1; renderProteinsTable(); } });
    $("proteins-page-next").addEventListener("click", () => { state.proteinsPage += 1; renderProteinsTable(); });
    $("proteins-export-tsv-btn").addEventListener("click", () => {
      downloadTsv(
        `${state.proteinsAsm}_proteins_filtered.tsv`,
        ["protein_acc", "gene_id", "locus_tag", "product", "length_aa", "mw_kda", "is_longest", "sha256", "go_count", "nlr_candidate"],
        state.proteinsFiltered
      );
    });

    // Literature controls
    $("lit-search").addEventListener("input", (e) => { state.litQuery = e.target.value; state.litPage = 1; renderLiterature(); });
    $("lit-search-clear").addEventListener("click", () => { state.litQuery = ""; $("lit-search").value = ""; state.litPage = 1; renderLiterature(); });
    $("lit-clade-filter").addEventListener("change", (e) => { state.litClade = e.target.value; state.litPage = 1; renderLiterature(); });
    $("lit-match-filter").addEventListener("change", (e) => { state.litMatch = e.target.value; state.litPage = 1; renderLiterature(); });
    $("lit-sort").addEventListener("change", (e) => { state.litSort = e.target.value; state.litPage = 1; renderLiterature(); });
    $("lit-page-prev").addEventListener("click", () => { if (state.litPage > 1) { state.litPage -= 1; renderLiterature(); } });
    $("lit-page-next").addEventListener("click", () => { state.litPage += 1; renderLiterature(); });

    // Tree controls
    $("tree-expand-all").addEventListener("click", () => {
      for (const cl of state.data.clades.clades || []) {
        state.expandedClades.add(cl.slug);
        for (const od of cl.orders) state.expandedOrders.add(`${cl.slug}/${od.slug}`);
      }
      renderCladeTree();
    });
    $("tree-collapse-all").addEventListener("click", () => {
      state.expandedClades.clear();
      state.expandedOrders.clear();
      renderCladeTree();
    });

    // Drawer close
    $("drawer-close").addEventListener("click", closeDrawer);
    $("drawer-backdrop").addEventListener("click", closeDrawer);
    document.addEventListener("keydown", (e) => {
      if (e.key === "Escape" && !$("detail-drawer").hidden) closeDrawer();
    });
  }

  async function init() {
    try {
      state.data = await loadPortalData();
      state.colIdx = Object.fromEntries((state.data.genome_cols || []).map((k, idx) => [k, idx]));
      for (const rs of state.data.refseq_assemblies || []) state.rsByAcc.set(rs.acc, rs);

      try {
        const resp = await fetch("./assets/images/CREDITS.json", { cache: "no-store" });
        if (resp.ok) state.credits = await resp.json();
      } catch (_err) {
        state.credits = [];
      }

      // Default clade tree expansion
      if (state.data.clades.clades && state.data.clades.clades.length) {
        state.expandedClades.add("eudicots");
        state.expandedClades.add("monocots");
      }

      bindEvents();
      buildCladeFilterPills();
      renderOverview();

      // URL federation params (?q=&taxid=&checksum=)
      const params = new URLSearchParams(window.location.search);
      const q = params.get("q") || "";
      const taxid = params.get("taxid") || "";
      const checksum = params.get("checksum") || "";
      if (checksum) {
        state.proteinsQuery = checksum;
        $("proteins-search").value = checksum;
        $("proteins-param-banner").hidden = false;
        $("proteins-param-banner").textContent = `Filtered by URL checksum: ${checksum}`;
        switchView("proteins");
      } else if (q || taxid) {
        state.query = q;
        state.taxidParam = taxid;
        $("global-search").value = q;
        if (taxid) {
          $("active-param-banner").hidden = false;
          $("active-param-banner").textContent = `Filtered by URL taxid: ${taxid}`;
        }
        switchView("genomes", { sub: "all" });
        await loadAllGenomeShards();
        renderGenomes();
      }
    } catch (err) {
      const el = $("load-error");
      el.hidden = false;
      el.textContent = `Failed to initialize OpenPlants portal data: ${err.message}`;
    }
  }

  document.addEventListener("DOMContentLoaded", init);
})();
