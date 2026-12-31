(function () {
  const DATA = window.TPD_DATA;
  if (!DATA) {
    document.body.innerHTML = "<h2 style='padding:40px;color:#fff'>未找到 data.js，请先运行 python3 run_tracker.py --build-web-only</h2>";
    return;
  }

  const state = {
    ta: "ALL",
    search: "",
    tier: "NON_BENCHMARK",
    modality: "ALL",
    depmap: "ALL",
    minDps: 0.50,
    sortKey: "DPS_v3",
    sortAsc: false,
  };

  // Top dossiers. Numbers are the v4 re-run (target x ligase co-expression
  // window); two v3 rationales were withdrawn by docs/audit_v3_to_v4.md.
  const DOSSIERS = [
    {
      priority: "P0",
      symbol: "SOS1",
      ta: "泛 KRAS 突变肿瘤",
      dps: "0.954（肿瘤 #1）",
      modality: "口服 PROTAC / 分子胶",
      e3: "DCAF16 (+1.99)，次选 CRBN (+1.74)",
      pain: "SOS1::KRAS 抑制剂只阻断一个蛋白-蛋白界面，SOS1 的多结构域支架功能和下游反馈重激活仍在。",
      why: "DepMap 195 株选择性依赖（min −2.16），已有成熟纳摩尔弹头可直接改造为降解剂；共表达容量在实体瘤起源组织 18.4 TPM、血/心/肝 3.9 TPM。",
      killer: "KRAS G12C 耐药细胞：24h Dmax >80% 且 p-ERK 压制深度显著优于等剂量 SOS1 抑制剂，血液毒理无剂量限制性骨髓抑制。",
    },
    {
      priority: "P0",
      symbol: "ERBB3 (HER3)",
      ta: "肿瘤学（耐药总枢纽）",
      dps: "0.906（肿瘤 #4）",
      modality: "膜蛋白 AbTAC / LYTAC（经 IGF2R 溶酶体路由）",
      e3: "IGF2R / CI-M6PR (+1.64)，次选 MRC1 (+1.11)",
      pain: "典型假激酶，缺乏有效 ATP 催化口袋，传统激酶抑制剂无从下手；单抗难以阻止膜上残留蛋白的非配体依赖异源二聚。",
      why: "DepMap 100 株选择性依赖（min −2.88）。彻底清除 HER3 物理支架后，拆毁 EGFR/HER2/c-MET 激活 PI3K/AKT 的逃逸枢纽。",
      killer: "奥希替尼耐药肺癌（PC9-OR）：24h Dmax >85%，对 p-AKT(S473) 的压制深度较阻断单抗提升 ≥50%。",
    },
    {
      priority: "P1",
      symbol: "TYK2",
      ta: "自身免疫与炎症 (I&I)",
      dps: "0.875（I&I #3）",
      modality: "口服高选择性 PROTAC（JH2 弹头）",
      e3: "DCAF15 (+1.69)：脾/血/淋巴/肠共表达容量 40.2 TPM vs 心/肝/脑 11.8 TPM",
      pain: "JH1 抑制剂易脱靶 JAK1/2/3 引发黑框毒性；已上市 JH2 变构抑制剂 Deucravacitinib 保留蛋白实体，未能消除 TYK2 的非催化支架功能。",
      why: "Open Targets 遗传分 0.98。JH2 弹头 + 三元复合物同步清零催化与支架信号。窗口按靶点与 DCAF15 的共表达计算，不是 DCAF15 自身的组织比值。",
      killer: "原代 PBMC（IL-23/IFN-α 刺激）：JAK1/2/3 蛋白零降解，CXCL10/IL-17F 压制深度优于高剂量 Deucravacitinib。",
    },
    {
      priority: "P1",
      symbol: "PCSK9",
      ta: "心血管（分泌型）",
      dps: "0.858（心血管 #4）",
      modality: "肝细胞内 UPS 降解（分泌蛋白在合成位点清除）",
      e3: "DCAF11 (+2.40)，次选 RNF114 (+2.40)",
      pain: "单抗需注射且半衰期受限，siRNA 虽长效但无法覆盖胞内合成后分泌前的池。",
      why: "分泌蛋白在血浆起效、由肝细胞合成，因此肝脏是必须抵达的器官而非毒性器官——流水线对分泌型靶点把合成器官并入疾病器官并从毒性侧移除。共表达容量 5.2 vs 0.2 TPM。",
      killer: "原代人肝细胞：分泌型 PCSK9 下降 >80% 且胞内前体同步清除；肝功能指标 28 天无异常。",
    },
    {
      priority: "⚠ P0（递送未解决）",
      symbol: "TGFBR1 (ALK5)",
      ta: "MASH 肝纤维化 / 心血管（两领域仍 #1）",
      dps: "0.870 / 0.949",
      modality: "eTPD (LYTAC / AbTAC)",
      e3: "MRC1 (+1.14 / +2.02)；ASGR1 已判定不可用",
      pain: "口服系统性 ALK5 抑制剂受制于动物在靶瓣膜毒性：6 个月毒理出现新毒性后 FDA 曾对 galunisertib 首次人体试验下临床暂停令，补做间歇给药毒理才解除，最终锁定服 14 天停 14 天——与慢性纤维化需要的持续给药正面冲突。⚠ 但人体上从未观察到心血管毒性（n=79，超声心动+肌钙蛋白+BNP 全程监测），所以真实卖点是「风险未被排除」而非「风险已被证实」。",
      why: "两轮复核后问题不在表达比值，而在细胞类型。① ALK5 抑制剂的抗纤维化药效细胞是肝星状细胞/肌成纤维细胞（EW-7197 作用于 LX-2 与原代 HSC，doi:10.1007/s00018-014-1798-6）；② 瓣膜毒性细胞是瓣膜间质细胞 VIC，其在 TGF-β 下向肌成纤维细胞转分化（doi:10.1111/cpr.13435、doi:10.1152/ajpcell.00977.2024）。药效细胞与毒性细胞是同一类肌成纤维细胞，器官选择性解决不了这个问题。③ GalNAc/ASGPR 降解剂只在 ASGPR 阳性肝细胞内起作用（doi:10.1021/acscentsci.6c01416）——已发表的肝纤维化 LYTAC 正因为降解臂够不到 HSC，才不得不额外挂一个 HSC 拮抗臂（doi:10.1021/jacs.5c13607）。目前没有已验证的肝星状细胞定向摄取受体，这才是真正的拦路石。",
      killer: "先做递送可行性，而不是选择性：在人原代 HSC 上证明存在可用的内吞-溶酶体路由（候选受体的配体内化 + 货物降解读出）。拿不到这个，TGFBR1 的器官限制性降解没有分子形态，排名再高也落不了地。",
    },
    {
      priority: "P0（依据已重建）",
      symbol: "CSF1R",
      ta: "CNS 神经炎症",
      dps: "0.860（CNS #1）",
      modality: "eTPD (LYTAC / AbTAC)，小胶质细胞定向",
      e3: "TREM2 (+2.84)，次选 SORT1 (+0.33)",
      pain: "Pexidartinib 肝毒性限制慢性给药；小胶质细胞需要的是脉冲式重置而非持续抑制。",
      why: "v3 引用的 CRBN 脑/肝梯度流水线从未使用过，按真实表达重算 CI-M6PR 路由窗口是 −1.40（偏外周）。换成小胶质细胞自身的内吞受体后依据成立：CSF1R 与 TREM2 同属小胶质细胞，min(CSF1R, TREM2) 在脑区 8.5 TPM、在血/肝/心 0.3 TPM，窗口 +2.84。TREM2 肝脏 0.22 TPM，等于从构造上避开 pexidartinib 的肝毒性，比原来的 CRBN 梯度论据更强。",
      killer: "本条需要两个模块，必须分开验：① 降解模块——人 iPSC 小胶质细胞上 TREM2 介导的 CSF1R 降解 Dmax >70%，且在单核/巨噬细胞上无降解；② 递送模块——TfR1/CD98hc 穿梭或 Angiopep-2/LRP1 载体的脑暴露（doi:10.1186/s12987-026-00812-7、doi:10.1002/advs.77972）。本图谱的 GTEx 窗口只评第一个模块，血脑屏障转胞吞不在矩阵里。",
    },
  ];

  // 1. Navigation Tabs
  document.querySelectorAll("nav.tabs button").forEach((btn) => {
    btn.addEventListener("click", () => {
      document.querySelectorAll("nav.tabs button").forEach((b) => b.classList.remove("active"));
      document.querySelectorAll(".tab-panel").forEach((p) => p.classList.remove("active"));
      btn.classList.add("active");
      document.getElementById("tab-" + btn.dataset.tab).classList.add("active");
    });
  });

  // Update header badge
  document.getElementById("lastUpdatedBadge").textContent = "更新于 " + (DATA.meta.last_updated || "Unknown");

  // 2. Build KPIs
  function renderKPIs() {
    const all = DATA.targets;
    const ws = all.filter((t) => t.competitive_tier === "Blue-Ocean Whitespace");
    const em = all.filter((t) => t.competitive_tier.startsWith("Emerging"));
    const bm = all.filter((t) => t.competitive_tier.startsWith("Benchmark"));
    const avgDps = (all.reduce((s, x) => s + Number(x.DPS_v3 || 0), 0) / Math.max(1, all.length)).toFixed(3);

    document.getElementById("kpiGrid").innerHTML = `
      <div class="kpi-card"><div class="kpi-label">追踪靶点总数 (5大领域)</div><div class="kpi-value">${all.length}</div><div class="kpi-sub">已通过作用方向与 LOF 质控</div></div>
      <div class="kpi-card"><div class="kpi-label">纯蓝海靶点 (无降解报道)</div><div class="kpi-value" style="color:var(--green)">${ws.length}</div><div class="kpi-sub">临床前早期 Emerging: ${em.length} 个</div></div>
      <div class="kpi-card"><div class="kpi-label">临床降解标杆 (校准集)</div><div class="kpi-value" style="color:var(--purple)">${bm.length}</div><div class="kpi-sub">用于验证 DPS 模型准确性</div></div>
      <div class="kpi-card"><div class="kpi-label">全库平均 DPS_v3</div><div class="kpi-value" style="color:var(--accent-2)">${avgDps}</div><div class="kpi-sub">融合 DepMap + GTEx v8 E3 窗口</div></div>
    `;
  }

  // 3. Build TA Pills
  function renderTaPills() {
    const tas = [{ key: "ALL", label: "全部治疗领域" }];
    const seen = new Set();
    DATA.targets.forEach((t) => {
      if (!seen.has(t.ta_key)) {
        seen.add(t.ta_key);
        tas.push({ key: t.ta_key, label: t.ta_label });
      }
    });
    const container = document.getElementById("taPills");
    container.innerHTML = tas
      .map((ta) => `<button class="ta-pill ${ta.key === state.ta ? "active" : ""}" data-ta="${ta.key}">${ta.label}</button>`)
      .join("");
    container.querySelectorAll(".ta-pill").forEach((btn) => {
      btn.addEventListener("click", () => {
        state.ta = btn.dataset.ta;
        renderTaPills();
        renderExplorer();
      });
    });
  }

  function getFilteredTargets() {
    return DATA.targets
      .filter((t) => {
        if (state.ta !== "ALL" && t.ta_key !== state.ta) return false;
        if (state.tier === "NON_BENCHMARK" && t.competitive_tier.startsWith("Benchmark")) return false;
        else if (state.tier !== "ALL" && state.tier !== "NON_BENCHMARK" && t.competitive_tier !== state.tier) return false;
        if (state.modality === "UPS" && !t.recommended_modality.startsWith("UPS")) return false;
        if (state.modality === "eTPD" && !t.recommended_modality.startsWith("eTPD")) return false;
        if (state.depmap === "EXCLUDE_PAN" && String(t.depmap_selectivity_class).startsWith("Pan-Essential")) return false;
        else if (state.depmap !== "ALL" && state.depmap !== "EXCLUDE_PAN" && !String(t.depmap_selectivity_class).startsWith(state.depmap)) return false;
        if (Number(t.DPS_v3) < state.minDps) return false;
        if (state.search) {
          const q = state.search.toLowerCase();
          if (!String(t.symbol).toLowerCase().includes(q) && !String(t.name).toLowerCase().includes(q) && !String(t.recommended_E3_or_receptor).toLowerCase().includes(q)) return false;
        }
        return true;
      })
      .sort((a, b) => {
        const va = a[state.sortKey];
        const vb = b[state.sortKey];
        if (typeof va === "number" && typeof vb === "number") return state.sortAsc ? va - vb : vb - va;
        return state.sortAsc ? String(va).localeCompare(String(vb)) : String(vb).localeCompare(String(va));
      });
  }

  // 4. Interactive SVG Scatter Plot
  function renderScatter(rows) {
    const svg = document.getElementById("scatterSvg");
    const tooltip = document.getElementById("scatterTooltip");
    const W = 1100, H = 320, padL = 55, padR = 25, padT = 20, padB = 40;
    const plotW = W - padL - padR, plotH = H - padT - padB;

    let html = "";
    // Grid lines
    for (let i = 0; i <= 5; i++) {
      const y = padT + (plotH * i) / 5;
      const yVal = (1.0 - 0.12 * i).toFixed(2);
      html += `<line x1="${padL}" y1="${y}" x2="${W - padR}" y2="${y}" stroke="#1f2d52" stroke-dasharray="3,3" />`;
      html += `<text x="${padL - 8}" y="${y + 4}" fill="#93a4cc" font-size="11" text-anchor="end">${yVal}</text>`;
    }
    for (let i = 0; i <= 5; i++) {
      const x = padL + (plotW * i) / 5;
      const xVal = (0.2 * i).toFixed(1);
      html += `<line x1="${x}" y1="${padT}" x2="${x}" y2="${H - padB}" stroke="#1f2d52" stroke-dasharray="3,3" />`;
      html += `<text x="${x}" y="${H - 18}" fill="#93a4cc" font-size="11" text-anchor="middle">${xVal}</text>`;
    }
    html += `<text x="${padL + plotW / 2}" y="${H - 3}" fill="#93a4cc" font-size="12" text-anchor="middle">Open Targets 综合/遗传关联得分</text>`;
    html += `<text x="14" y="${padT + plotH / 2}" fill="#93a4cc" font-size="12" text-anchor="middle" transform="rotate(-90 14 ${padT + plotH / 2})">DPS_v3 优先级得分</text>`;

    rows.forEach((r, idx) => {
      const xScore = Math.max(Number(r.ot_genetics_score || 0), Number(r.ot_overall_score || 0));
      const yScore = Number(r.DPS_v3 || 0);
      const cx = padL + Math.min(1, Math.max(0, xScore)) * plotW;
      const cy = padT + Math.min(1, Math.max(0, (1.0 - yScore) / 0.6)) * plotH;
      const radius = Math.max(5, Math.min(15, 4 + Number(r.n_domains || 2) * 0.55));
      const isEtpd = String(r.recommended_modality).startsWith("eTPD");
      const fill = isEtpd ? "rgba(34, 211, 238, 0.72)" : "rgba(79, 140, 255, 0.72)";
      const stroke = isEtpd ? "#67e8f9" : "#93c5fd";
      html += `<circle class="pt" data-idx="${idx}" cx="${cx.toFixed(1)}" cy="${cy.toFixed(1)}" r="${radius.toFixed(1)}" fill="${fill}" stroke="${stroke}" stroke-width="1.3" style="cursor:pointer" />`;
      if (idx < 14) {
        html += `<text x="${(cx + radius + 3).toFixed(1)}" y="${(cy + 3).toFixed(1)}" fill="#e2e8f0" font-size="10.5" pointer-events="none">${r.symbol}</text>`;
      }
    });

    svg.innerHTML = html;
    svg.querySelectorAll("circle.pt").forEach((el) => {
      const r = rows[Number(el.dataset.idx)];
      el.addEventListener("mousemove", (e) => {
        tooltip.style.display = "block";
        tooltip.style.left = e.clientX + 14 + "px";
        tooltip.style.top = e.clientY + 14 + "px";
        tooltip.innerHTML = `<strong>${r.symbol}</strong> (${r.ta_label})<br/>DPS_v3: <b>${Number(r.DPS_v3).toFixed(3)}</b> ｜ 结构域: ${r.n_domains}<br/>模态: ${r.recommended_modality}<br/>最优E3: ${r.recommended_E3_or_receptor} (${Number(r.e3_window_log2fc) >= 0 ? "+" : ""}${r.e3_window_log2fc})`;
      });
      el.addEventListener("mouseleave", () => (tooltip.style.display = "none"));
      el.addEventListener("click", () => openDrawer(r));
    });
  }

  // 5. Render Table & Drawer
  function renderExplorer() {
    const rows = getFilteredTargets();
    document.getElementById("resultCount").textContent = rows.length;
    renderScatter(rows);

    const tbody = document.getElementById("targetTableBody");
    tbody.innerHTML = rows
      .map((r, i) => {
        const tierBadge = r.competitive_tier.startsWith("Blue-Ocean")
          ? `<span class="pill pill-green">纯蓝海</span>`
          : r.competitive_tier.startsWith("Emerging")
          ? `<span class="pill pill-amber">临床前</span>`
          : `<span class="pill pill-purple">临床标杆</span>`;
        const modBadge = r.recommended_modality.startsWith("eTPD")
          ? `<span class="pill pill-cyan">eTPD</span>`
          : `<span class="pill pill-blue">UPS</span>`;
        const dmCls = String(r.depmap_selectivity_class || "");
        const dmColor = dmCls.startsWith("Pan-Essential") ? "pill-red" : dmCls.startsWith("Selective") ? "pill-green" : "pill-blue";
        const l2 = Number(r.e3_window_log2fc || 0);
        return `<tr data-idx="${i}">
          <td>#${r.rank_in_ta}</td>
          <td style="color:var(--muted)">${r.ta_label.split(" ")[0]}</td>
          <td><strong>${r.symbol}</strong></td>
          <td><strong style="color:var(--accent-2)">${Number(r.DPS_v3).toFixed(3)}</strong></td>
          <td>${tierBadge}</td>
          <td>${modBadge}</td>
          <td>${r.recommended_E3_or_receptor}</td>
          <td style="color:${l2 >= 1.5 ? "#34d399" : "#93c5fd"}">${l2 >= 0 ? "+" : ""}${l2.toFixed(2)}</td>
          <td><span class="pill ${dmColor}">${dmCls.split(" ")[0]} (${r.depmap_n_dep || 0}株)</span></td>
          <td>${r.ct_inhibitor_total} <span style="color:#fca5a5">(${r.ct_inhibitor_failed})</span></td>
          <td>${r.ct_degrader_total}</td>
        </tr>`;
      })
      .join("");

    tbody.querySelectorAll("tr").forEach((tr) => {
      tr.addEventListener("click", () => openDrawer(rows[Number(tr.dataset.idx)]));
    });
  }

  function openDrawer(r) {
    const drawer = document.getElementById("detailDrawer");
    const backdrop = document.getElementById("drawerBackdrop");
    const bar = (label, val) => `
      <div class="bar-row">
        <div class="bar-head"><span>${label}</span><strong>${Number(val || 0).toFixed(3)}</strong></div>
        <div class="bar-track"><div class="bar-fill" style="width:${Math.min(100, Number(val || 0) * 100)}%"></div></div>
      </div>`;
    drawer.innerHTML = `
      <button class="drawer-close" id="closeDrawerBtn">关闭 ✕</button>
      <h2 style="font-size:1.35rem;margin-bottom:4px;">${r.symbol}</h2>
      <div style="font-size:0.84rem;color:var(--muted);margin-bottom:14px;">${r.name} ｜ ${r.ta_label}</div>
      <div style="display:flex;gap:8px;flex-wrap:wrap;margin-bottom:16px;">
        <span class="pill pill-cyan">DPS_v3: ${Number(r.DPS_v3).toFixed(3)}</span>
        <span class="pill pill-blue">${r.recommended_modality}</span>
        <span class="pill pill-green">${r.competitive_tier}</span>
      </div>
      <div class="card" style="padding:14px;">
        <div style="font-size:0.84rem;font-weight:700;margin-bottom:8px;">四维 DPS_v3 拆解</div>
        ${bar("S_DoI_v3（降解相对抑制净增益）", r.S_DoI_v3)}
        ${bar("S_Deg（技术可降解性）", r.S_Deg)}
        ${bar("S_TW_v3（E3 组织减毒与安全窗）", r.S_TW_v3)}
        ${bar("S_Clin（遗传因果 + 临床空白）", r.S_Clin)}
      </div>
      <div class="card" style="padding:14px;font-size:0.84rem;">
        <div style="font-weight:700;margin-bottom:8px;">关键多组学与临床画像</div>
        <p><strong>蛋白分类：</strong>${r.protein_class}（${r.n_domains} 个 InterPro 结构域，长度 ${r.length} aa）</p>
        <p style="margin-top:6px;"><strong>DepMap CRISPR：</strong>${r.depmap_selectivity_class}（${r.depmap_n_dep}/${r.depmap_n_screens} 株依赖，最小效应 ${r.depmap_min_effect}，最敏谱系：${r.depmap_top_lineage || "N/A"}）</p>
        <p style="margin-top:6px;"><strong>推荐 E3 / 受体：</strong>${r.recommended_E3_or_receptor}（log2FC = ${r.e3_window_log2fc}）<br/><span style="color:var(--muted)">${r.e3_pairing_rationale}</span></p>
        <p style="margin-top:6px;"><strong>ClinicalTrials.gov：</strong>抑制剂临床 ${r.ct_inhibitor_total} 项（终止/暂停 ${r.ct_inhibitor_failed} 项）｜ 降解剂临床 ${r.ct_degrader_total} 项</p>
        <p style="margin-top:6px;"><strong>亚细胞定位：</strong>${r.subcellular_locations || "N/A"}</p>
        <p style="margin-top:6px;"><strong>作用方向质控：</strong>${r.direction_of_effect}</p>
      </div>
      <div style="display:flex;gap:12px;font-size:0.84rem;">
        <a href="https://platform.opentargets.org/target/${r.ensembl_id}" target="_blank">Open Targets ↗</a>
        ${r.uniprot_acc ? `<a href="https://www.uniprot.org/uniprotkb/${r.uniprot_acc}" target="_blank">UniProt (${r.uniprot_acc}) ↗</a>` : ""}
        <a href="https://clinicaltrials.gov/search?intr=${encodeURIComponent(r.symbol)}" target="_blank">ClinicalTrials.gov ↗</a>
      </div>
    `;
    drawer.classList.add("open");
    backdrop.classList.add("open");
    document.getElementById("closeDrawerBtn").onclick = closeDrawer;
    backdrop.onclick = closeDrawer;
  }

  function closeDrawer() {
    document.getElementById("detailDrawer").classList.remove("open");
    document.getElementById("drawerBackdrop").classList.remove("open");
  }

  // Bind Filter Listeners
  document.getElementById("searchInput").addEventListener("input", (e) => { state.search = e.target.value; renderExplorer(); });
  document.getElementById("tierFilter").addEventListener("change", (e) => { state.tier = e.target.value; renderExplorer(); });
  document.getElementById("modalityFilter").addEventListener("change", (e) => { state.modality = e.target.value; renderExplorer(); });
  document.getElementById("depmapFilter").addEventListener("change", (e) => { state.depmap = e.target.value; renderExplorer(); });
  document.getElementById("dpsSlider").addEventListener("input", (e) => {
    state.minDps = Number(e.target.value);
    document.getElementById("dpsValLabel").textContent = state.minDps.toFixed(2);
    renderExplorer();
  });
  document.querySelectorAll("th[data-sort]").forEach((th) => {
    th.addEventListener("click", () => {
      const k = th.dataset.sort;
      if (state.sortKey === k) state.sortAsc = !state.sortAsc;
      else { state.sortKey = k; state.sortAsc = false; }
      renderExplorer();
    });
  });

  // Export filtered CSV
  document.getElementById("exportCsvBtn").addEventListener("click", () => {
    const rows = getFilteredTargets();
    if (!rows.length) return;
    const keys = Object.keys(rows[0]);
    const csv = [keys.join(",")].concat(rows.map((r) => keys.map((k) => `"${String(r[k] ?? "").replace(/"/g, '""')}"`).join(","))).join("\n");
    const blob = new Blob(["\uFEFF" + csv], { type: "text/csv;charset=utf-8;" });
    const a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = `tpd_targets_filtered_${state.ta}.csv`;
    a.click();
  });

  // 6. TAB 2: E3 Tissue Heatmap & Organ-Pair Calculator
  function initE3Tab() {
    const disSel = document.getElementById("diseaseOrganSelect");
    const toxSel = document.getElementById("toxOrganSelect");
    const opts = DATA.e3_tissues.map((t) => `<option value="${t}">${t}</option>`).join("");
    disSel.innerHTML = opts;
    toxSel.innerHTML = opts;
    disSel.value = DATA.e3_tissues.includes("Liver") ? "Liver" : DATA.e3_tissues[0];
    toxSel.value = DATA.e3_tissues.includes("Heart_Left_Ventricle") ? "Heart_Left_Ventricle" : DATA.e3_tissues[1];

    function updateOrganCalc() {
      const dOrg = disSel.value;
      const tOrg = toxSel.value;
      const ranked = DATA.e3_genes
        .map((g) => {
          const dVal = DATA.e3_matrix[dOrg]?.[g] ?? 0;
          const tVal = DATA.e3_matrix[tOrg]?.[g] ?? 0;
          const l2fc = Math.log2((dVal + 1) / (tVal + 1));
          return { gene: g, dVal, tVal, l2fc };
        })
        .sort((a, b) => b.l2fc - a.l2fc);

      document.getElementById("e3RankList").innerHTML = ranked
        .map((x, idx) => {
          const color = x.l2fc >= 1.0 ? "#34d399" : x.l2fc >= 0 ? "#93c5fd" : "#fca5a5";
          return `<div class="e3-rank-item">
            <div style="display:flex;justify-content:space-between;align-items:center;">
              <strong>#${idx + 1} ${x.gene} ${x.gene === "ASGR1" ? "(肝eTPD受体)" : ""}</strong>
              <span style="font-weight:700;color:${color}">${x.l2fc >= 0 ? "+" : ""}${x.l2fc.toFixed(2)}</span>
            </div>
            <div style="font-size:0.76rem;color:var(--muted);margin-top:4px;">
              病灶: ${x.dVal.toFixed(1)} TPM ｜ 保护器官: ${x.tVal.toFixed(1)} TPM
            </div>
          </div>`;
        })
        .join("");
    }

    disSel.addEventListener("change", updateOrganCalc);
    toxSel.addEventListener("change", updateOrganCalc);
    updateOrganCalc();

    function renderHeatmap(filterStr = "") {
      const q = filterStr.toLowerCase();
      const tissues = DATA.e3_tissues.filter((t) => !q || t.toLowerCase().includes(q));
      const tbl = document.getElementById("e3HeatmapTable");
      let html = `<thead><tr><th>GTEx v8 组织 (TPM)</th>${DATA.e3_genes.map((g) => `<th>${g}</th>`).join("")}</tr></thead><tbody>`;
      tissues.forEach((t) => {
        html += `<tr><td style="font-weight:600">${t}</td>`;
        DATA.e3_genes.forEach((g) => {
          const v = DATA.e3_matrix[t]?.[g] ?? 0;
          const intensity = Math.min(1, Math.log2(v + 1) / 8.5);
          const bg = `rgba(34, 211, 238, ${(0.06 + intensity * 0.72).toFixed(2)})`;
          const textCol = intensity > 0.55 ? "#0b1020" : "#e8eefc";
          html += `<td class="hm-cell" style="background:${bg};color:${textCol}" title="${t} / ${g}: ${v.toFixed(2)} TPM">${v.toFixed(1)}</td>`;
        });
        html += "</tr>";
      });
      html += "</tbody>";
      tbl.innerHTML = html;
    }

    document.getElementById("tissueSearch").addEventListener("input", (e) => renderHeatmap(e.target.value));
    renderHeatmap();
  }

  // 7. TAB 3: Top 5 Dossiers
  function renderDossiers() {
    document.getElementById("dossierGrid").innerHTML = DOSSIERS.map((d) => {
      const pCls = d.priority === "P0" ? "pill-red" : d.priority === "P1" ? "pill-amber" : "pill-blue";
      return `<div class="dossier-card">
        <h3><span>${d.symbol}</span><span class="pill ${pCls}">${d.priority}</span></h3>
        <div style="display:flex;gap:8px;flex-wrap:wrap;margin-bottom:10px;">
          <span class="pill pill-purple">${d.ta}</span>
          <span class="pill pill-cyan">DPS_v3: ${d.dps}</span>
        </div>
        <div class="dossier-section"><strong>推荐模态与 E3：</strong>${d.modality} ｜ ${d.e3}</div>
        <div class="dossier-section"><strong>抑制剂历史痛点：</strong>${d.pain}</div>
        <div class="dossier-section"><strong>降解破局逻辑：</strong>${d.why}</div>
        <div class="dossier-section" style="background:var(--surface-2);padding:10px;border-radius:8px;border:1px solid var(--border);"><strong>最小湿实验 Go/No-Go 门槛：</strong>${d.killer}</div>
      </div>`;
    }).join("");
  }

  // 8. TAB 4: Tracker & Alerts
  function renderTracker() {
    const m = DATA.meta || {};
    document.getElementById("trackerKpiGrid").innerHTML = `
      <div class="kpi-card"><div class="kpi-label">最近全量刷新时间</div><div class="kpi-value" style="font-size:1.25rem">${m.last_updated || "N/A"}</div><div class="kpi-sub">当前快照：${m.current_snapshot || "N/A"}</div></div>
      <div class="kpi-card"><div class="kpi-label">已归档历史快照</div><div class="kpi-value">${m.total_snapshots || 1}</div><div class="kpi-sub">路径：output/history/</div></div>
      <div class="kpi-card"><div class="kpi-label">本轮变动告警数</div><div class="kpi-value" style="color:${(m.alert_count || 0) > 0 ? "var(--amber)" : "var(--green)"}">${m.alert_count || 0}</div><div class="kpi-sub">监控新临床降解剂/抑制剂终止/排名变动</div></div>
    `;
    const alerts = m.alerts || [];
    const box = document.getElementById("alertsContainer");
    if (!alerts.length) {
      box.innerHTML = `<p style="color:var(--muted);font-size:0.88rem;">当前为基线快照（或较上次快照暂无新临床降解剂/抑制剂终止变动）。下次执行 <code>run_tracker.py</code> 时将自动对比快照并高亮展示所有竞品与机会变动。</p>`;
    } else {
      box.innerHTML = alerts
        .map((a) => {
          const cls = a.severity === "high" ? "pill-red" : a.severity === "medium" ? "pill-amber" : "pill-blue";
          return `<div style="padding:10px 12px;border-bottom:1px solid var(--border);display:flex;gap:10px;align-items:center;">
            <span class="pill ${cls}">${a.type}</span>
            <strong>${a.symbol}</strong>
            <span style="color:var(--muted);font-size:0.82rem;">[${a.ta}]</span>
            <span style="font-size:0.86rem;">${a.detail}</span>
          </div>`;
        })
        .join("");
    }
  }

  renderKPIs();
  renderTaPills();
  renderExplorer();
  initE3Tab();
  renderDossiers();
  renderTracker();
})();
