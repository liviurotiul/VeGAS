(function () {
  const $ = (id) => document.getElementById(id);
  const TYPE_COLOR = { SNP: "#f43f5e", INS: "#a855f7", DEL: "#f59e0b", MNP: "#ec4899" };
  const NT_COLOR = { A: "#4ade80", C: "#60a5fa", G: "#fb923c", T: "#f87171", "-": "#e2e8f0" };
  const HINT = "Click pe o citire (sau pe orice poziție) pentru a vedea nucleotidul de acolo și ce alte nucleotide sunt aliniate pe aceeași poziție.";

  let viewer = null;
  let job = null; // {id, result}

  const esc = (s) => String(s).replace(/[&<>]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;" }[c]));
  const nt = (b) => `<b style="color:${NT_COLOR[b] || "#94a3b8"}">${b === "-" ? "deleție" : esc(b)}</b>`;

  async function api(path, opts) {
    const r = await fetch(path, opts);
    let data = null;
    try {
      data = await r.json();
    } catch (e) {}
    if (!r.ok) throw new Error((data && data.error) || `HTTP ${r.status}`);
    return data;
  }

  // XHR (not fetch) so upload progress is available; the File is streamed from disk.
  function upload(id, kind, file, onProgress) {
    return new Promise((resolve, reject) => {
      const x = new XMLHttpRequest();
      x.open("PUT", `/api/jobs/${id}/upload/${kind}`);
      x.upload.onprogress = (e) => e.lengthComputable && onProgress(e.loaded / e.total);
      x.onload = () => (x.status === 200 ? resolve() : reject(new Error("Încărcarea a eșuat: " + x.responseText)));
      x.onerror = () => reject(new Error("Încărcarea a eșuat (serverul nu răspunde)"));
      x.send(file);
    });
  }

  function setProgress(frac) {
    $("progress").hidden = frac === null;
    if (frac !== null) $("progressBar").style.width = Math.round(frac * 100) + "%";
  }

  // ---- bases panel
  function readBaseAt(read, p) {
    let rp = read.pos;
    let qp = 0;
    for (const [op, len] of read.cigar) {
      if (op === "M") {
        if (p < rp + len) {
          if (p < rp) return null;
          const i = qp + p - rp;
          return { base: read.seq[i], qual: read.qual.charCodeAt(i) - 33 };
        }
        rp += len;
        qp += len;
      } else if (op === "D" || op === "N") {
        if (p < rp + len) return p < rp ? null : { base: "-", qual: null };
        rp += len;
      } else if (op === "I" || op === "S") qp += len;
    }
    return null;
  }

  let panelToken = 0;
  async function showBase(ci, p, read) {
    const panel = $("aaPanel");
    const r = job.result;
    const c = r.contigs[ci];
    const P = r.params;
    const token = ++panelToken;
    viewer.setMark(p, 1);
    let d;
    try {
      d = await api(`/api/jobs/${job.id}/region?contig=${ci}&start=${p}&end=${p + 1}&mode=bases&reads=0`);
    } catch (e) {
      panel.className = "aa note";
      panel.textContent = "Eroare: " + e.message;
      return;
    }
    if (token !== panelToken) return;
    const ref = d.ref[p - d.refStart] || "N";
    const counts = ["A", "C", "G", "T", "-"].map((b, k) => [b, d.counts[k]]);
    const total = counts.reduce((s, [, n]) => s + n, 0);

    let html = `<h3>${esc(c.name)}:${(p + 1).toLocaleString()} · referință ${nt(ref)}</h3>`;
    if (read) {
      const rb = readBaseAt(read, p);
      html += `<div>Citirea selectată <b>${esc(read.name)}</b> (${read.rev ? "−" : "+"}, MAPQ ${read.mapq}): `;
      if (!rb) html += "nu acoperă această poziție";
      else {
        html += nt(rb.base);
        if (rb.qual !== null) html += ` <small>Q${rb.qual}${rb.qual < P.min_baseq ? " — sub pragul de calitate, nu e numărată mai jos" : ""}</small>`;
        html += rb.base === ref ? " <small>(ca referința)</small>" : ' <span class="pill mut">diferă de referință</span>';
      }
      html += "</div>";
    }
    html += `<div style="margin:10px 0 4px"><small>Nucleotide aliniate pe această poziție (${total.toLocaleString()} citiri, MAPQ ≥ ${P.min_mapq}, baze ≥ Q${P.min_baseq}):</small></div>`;
    if (!total) html += "<small>Nicio citire acoperă această poziție.</small>";
    for (const [b, n] of counts.sort((x, y) => y[1] - x[1])) {
      if (!n) continue;
      const pct = (n / total) * 100;
      html += `<div class="row"><span>${nt(b)}${b === ref ? " <small>(ref)</small>" : ""}</span>` +
        `<span class="bar"><i class="${b === ref ? "ref" : ""}" style="width:${pct}%"></i></span>` +
        `<span>${n.toLocaleString()} (${pct.toFixed(1)}%)</span></div>`;
    }
    for (const [, seq, n] of d.ins) html += `<div class="row"><span>inserție după poziție</span><span>+${esc(seq)}</span><span>${n}</span></div>`;
    panel.className = "aa";
    panel.innerHTML = html;
  }

  // ---- results
  function showResults(id, result) {
    job = { id, result };
    const s = result.stats;
    const cards = [
      [s.reads.toLocaleString(), "citiri"],
      [((s.mapped / Math.max(1, s.reads)) * 100).toFixed(1) + "%", "aliniate"],
      [s.mean_depth.toFixed(1) + "x", "adâncime medie"],
      [(s.breadth * 100).toFixed(1) + "%", `acoperit ≥${result.params.min_depth}x`],
      [s.variants, "variante"],
      ["Q" + result.params.min_baseq, "calitate baze minimă"],
    ];
    $("cards").innerHTML = cards.map(([v, l]) => `<div class="card"><b>${v}</b><span>${l}</span></div>`).join("");
    $("results").hidden = false;
    $("viewerSection").hidden = false;
    $("varSection").hidden = false;

    const sel = $("contig");
    sel.innerHTML = result.contigs.map((c, i) => `<option value="${i}">${esc(c.name)} (${c.len.toLocaleString()} bp)</option>`).join("");
    if (!viewer) {
      viewer = new Viewer($("viewer"), (ci, a, b) => ($("region").value = `${a}-${b}`), showBase);
      sel.addEventListener("change", () => viewer.setContig(Number(sel.value)));
      $("zin").addEventListener("click", () => viewer.zoom(0.5));
      $("zout").addEventListener("click", () => viewer.zoom(2));
      $("zall").addEventListener("click", () => viewer.setContig(viewer.ci));
      const go = () => {
        const m = $("region").value.replace(/,/g, "").match(/(\d+)\s*[-:]\s*(\d+)/);
        if (m) viewer.setRegion(Number(m[1]) - 1, Number(m[2]));
      };
      $("go").addEventListener("click", go);
      $("region").addEventListener("keydown", (e) => e.key === "Enter" && go());
    }
    viewer.setSource({
      contigs: result.contigs,
      records: result.records,
      params: result.params,
      fetchRegion: (ci, a, b, mode) =>
        api(`/api/jobs/${id}/region?contig=${ci}&start=${a}&end=${b}&mode=${mode}&reads=1`),
    });
    const panel = $("aaPanel");
    panel.className = "aa note";
    panel.textContent = HINT;

    $("varBody").innerHTML = result.records.map((r, i) =>
      `<tr data-i="${i}"><td>${esc(r.chrom)}</td><td>${r.pos.toLocaleString()}</td>` +
      `<td><span class="tag" style="background:${TYPE_COLOR[r.type]}">${r.type}</span></td>` +
      `<td>${esc(r.ref)}</td><td>${esc(r.alt)}</td><td>${r.dp}</td><td>${r.af.toFixed(2)}</td><td>${r.qual}</td></tr>`).join("") ||
      '<tr><td colspan="8">Nicio variantă detectată.</td></tr>';
    $("varBody").onclick = (e) => {
      const tr = e.target.closest("tr[data-i]");
      if (!tr) return;
      const r = result.records[Number(tr.dataset.i)];
      const ci = result.contigs.findIndex((c) => c.name === r.chrom);
      if (ci !== Number(sel.value)) {
        sel.value = ci;
        viewer.setContig(ci);
      }
      viewer.goTo(r.pos, 80);
      $("viewerSection").scrollIntoView({ behavior: "smooth" });
    };

    const files = [["bam", ".bam"], ["bai", ".bam.bai"], ["vcf", ".vcf"], ["fasta", ".consensus.fasta"]];
    $("downloads").replaceChildren(
      ...files.map(([k, label]) => {
        const a = document.createElement("a");
        a.href = `/api/jobs/${id}/file/${k}`;
        a.textContent = "Descarcă " + label;
        return a;
      })
    );
  }

  // ---- run
  const num = (id) => ($(id).value === "" ? null : Number($(id).value));

  function collectParams() {
    const custom = $("qmode").value === "custom";
    return {
      aligner: $("aligner").value,
      preset: $("preset").value,
      bwa_k: num("bwa_k"), bwa_A: num("bwa_A"), bwa_B: num("bwa_B"), bwa_O: num("bwa_O"), bwa_E: num("bwa_E"),
      min_mapq: num("mapq"),
      min_baseq: custom ? num("q") : 13,
      min_depth: num("depth"),
      min_frac: num("frac"),
      min_qual: num("qual"),
      count_orphans: $("orphans").value === "1",
    };
  }

  async function run() {
    const status = $("status");
    status.classList.remove("err");
    $("downloads").replaceChildren();
    const ref = $("ref").files[0];
    const r1 = $("r1").files[0];
    const r2 = $("r2").files[0];
    if (!ref || !r1) {
      status.textContent = "Alege referința și R1.";
      status.classList.add("err");
      return;
    }
    $("run").disabled = true;
    try {
      const { id } = await api("/api/jobs", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({ params: collectParams(), names: { ref: ref.name, r1: r1.name, r2: r2 ? r2.name : undefined } }),
      });
      const items = [["ref", ref, "referința"], ["r1", r1, "R1"]];
      if (r2) items.push(["r2", r2, "R2"]);
      for (const [kind, file, label] of items) {
        await upload(id, kind, file, (f) => {
          status.textContent = `Se încarcă ${label}: ${Math.round(f * 100)}%`;
          setProgress(f);
        });
      }
      setProgress(null);
      await api(`/api/jobs/${id}/start`, { method: "POST" });
      let since = 0;
      for (;;) {
        const st = await api(`/api/jobs/${id}/status?since=${since}`);
        since = st.next;
        if (st.log.length) status.textContent = st.log[st.log.length - 1].split("\n").pop();
        if (st.state === "error") throw new Error(st.error);
        if (st.state === "done") {
          status.textContent = `Gata în ${st.result.seconds.toFixed(1)} s.`;
          showResults(id, st.result);
          break;
        }
        await new Promise((r) => setTimeout(r, 700));
      }
    } catch (e) {
      status.textContent = "Eroare: " + e.message;
      status.classList.add("err");
      setProgress(null);
    } finally {
      $("run").disabled = false;
    }
  }

  async function init() {
    $("qmode").addEventListener("change", () => {
      const custom = $("qmode").value === "custom";
      $("q").disabled = !custom;
      if (!custom) $("q").value = 13;
    });
    const syncAligner = () => {
      const bwa = $("aligner").value === "bwa";
      document.querySelectorAll(".bwa").forEach((el) => (el.hidden = !bwa));
      $("presetWrap").hidden = bwa;
    };
    $("aligner").addEventListener("change", syncAligner);
    $("run").addEventListener("click", run);
    try {
      const info = await api("/api/info");
      const names = { bowtie2: "bowtie2", bwa: "BWA-MEM" };
      $("aligner").innerHTML = ["bowtie2", "bwa"]
        .map((k) => `<option value="${k}"${info.tools[k] ? "" : " disabled"}>${names[k]}${info.tools[k] ? " " + info.tools[k] : " (neinstalat)"}</option>`)
        .join("");
      if (!info.tools.bowtie2 && info.tools.bwa) $("aligner").value = "bwa";
      $("toolsLine").textContent = Object.entries(info.tools).filter(([, v]) => v).map(([k, v]) => `${k} ${v}`).join(" · ") + " · rulează local";
      if (!info.tools.samtools || !info.tools.bcftools) {
        $("status").textContent = "Lipsesc samtools sau bcftools: instalează-le (de ex. conda install -c bioconda samtools bcftools).";
        $("status").classList.add("err");
      }
    } catch (e) {
      $("status").textContent = "Serverul local nu răspunde. Pornește: python3 server.py";
      $("status").classList.add("err");
    }
    syncAligner();
  }

  init();
})();
