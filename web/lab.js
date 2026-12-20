(() => {
  "use strict";

  const $ = id => document.getElementById(id);
  const set = (id, value) => { $(id).textContent = value; };
  const selected = name => document.querySelector('input[name="' + name + '"]:checked').value;
  const data = window.ONCO_LAB;
  const budgets = [4, 7, 13, 25, 38, 50, 62];
  const active = [25, 38, 50];
  const policies = ["blend", "random", "pooled", "static", "individual"];
  const names = {
    blend: "Blend", random: "Random", pooled: "Pooled", static: "Feature-only",
    individual: "Individual", full: "All 62 reviews"
  };
  const explain = {
    random: "Random opens records in a shuffled order.",
    pooled: "Pooled gives every candidate the same estimated chance of revealing an event.",
    static: "Feature-only chooses records to cover a range of measured profiles, ignoring previous outcomes.",
    individual: "Individual estimates each candidate’s chance of revealing an event separately.",
    full: "Full review fits the model with all 62 records. The dashed line shows that single benchmark."
  };
  const followups = {base: "Original", independent: "Short independent", selective: "Short selective"};
  const shifts = [
    ["0-0", "No added changes"], ["1-0", "Noise"], ["0-1", "Rare group"], ["1-1", "Noise + group"]
  ];
  const cases = new Map([["all", "All 12 conditions"]]);
  const teal = "#006c60", rust = "#ae5217", steel = "#63787a", gray = "#4d6567";
  const fmt = n => n.toLocaleString("en-CA");
  function precise(n, places) {
    const value = Math.abs(n);
    // Two comparisons and one interval end would otherwise round to negative zero.
    return value.toFixed(value > 0 && value < 0.5 * 10 ** -places ? places + 1 : places);
  }
  const signed = (n, places = 5) => (n < 0 ? "−" : n > 0 ? "+" : "") + precise(n, places);
  const band = row => signed(row.low) + " to " + signed(row.high);
  const scenarioKey = r => r.condition === "all" ? "all" : [r.condition, r.noise, r.rare].join("-");
  function index(rows, fields) {
    const map = new Map();
    for (const row of rows) {
      const key = [scenarioKey(row), ...fields.map(k => row[k])].join("/");
      if (map.has(key)) throw new Error("Duplicate simulation entry");
      map.set(key, row);
    }
    return (...parts) => {
      const record = map.get(parts.join("/"));
      if (!record) throw new Error("Missing simulation entry");
      return record;
    };
  }
  if (!data || !["curves", "paired", "groups", "contrasts", "changes"].every(k => Array.isArray(data[k]))) return;
  const curve = index(data.curves, ["budget", "policy"]);
  const paired = index(data.paired, ["budget", "reference", "metric"]);
  const group = index(data.groups, ["budget", "policy"]);
  const changes = index(data.changes, ["budget"]);
  const maxPart = Math.max(...data.changes.map(r => Math.max(r.negative_part,r.positive_part)));
  const score = (s, b, p, metric) => curve(s, b, b === 62 ? "full" : b <= 13 ? "prefix" : p)[metric];
  const comparison = () => {
    const s = $("scenario").value, p = $("reference").value;
    const b = Number(selected("budget")), metric = selected("metric");
    return {s, p, b, metric, row: paired(s, b, p, metric)};
  };

  function setupMatrix() {
    const tbody = $("matrix").querySelector("tbody");
    for (const [key, label] of Object.entries(followups)) {
      const tr = tbody.insertRow();
      const th = document.createElement("th");
      th.scope = "row";
      th.textContent = label;
      tr.append(th);
      const options = document.createElement("optgroup");
      options.label = label + " follow-up";
      for (const [bits, shift] of shifts) {
        const s = key + "-" + bits, title = label + " · " + shift;
        cases.set(s, title);
        options.append(new Option(title, s));
        const button = document.createElement("button");
        button.type = "button";
        button.dataset.scenario = s;
        tr.insertCell().append(button);
      }
      $("scenario").append(options);
    }
  }

  function meter(b) {
    set("count", b);
    set("unread", (62 - b) + " unread");
    set("additional", b - 13);
    $("strip").innerHTML = Array.from({length: 62}, (_, i) => {
      const color = i < 13 ? "#14363a" : i < b ? "#168e77" : "#d2ddd5";
      return `<rect x="${(i % 31) * 12}" y="${i < 31 ? 0 : 17}" width="10" height="13" rx="2" fill="${color}"/>`;
    }).join("");
  }

  // Coordinates depend on the width of the local panel, including after zoom or reflow.
  function drawCurve({s, b, p, metric}) {
    const svg = $("curve"), width = svg.clientWidth, height = svg.clientHeight;
    if (!width || !height) return;
    const left = 40, right = width - 16, top = 33, bottom = height - 44;
    const x = n => left + (n - 4) / 58 * (right - left);
    const y = v => bottom - (v - 0.50) / 0.14 * (bottom - top);
    const point = (n, method) => [x(n), y(score(s, n, method, metric))];
    const poly = (arr, method, color, size, dashed = false) =>
      `<polyline points="${arr.map(n => point(n, method).join(",")).join(" ")}"
        fill="none" stroke="${color}" stroke-linejoin="round" stroke-width="${size}" ${dashed ? 'stroke-dasharray="6 4"' : ""}/>`;
    const out = [
      `<title id="graph-title">Blend compared with ${names[p]}, ${cases.get(s)}</title>`,
      `<desc id="graph-desc">At ${b} reviews, blend scores ${$("blend-score").textContent} and the reference scores ${$("reference-score").textContent}. Exact values appear in the table after this plot.</desc>`,
      `<rect x="${left}" y="${top}" width="${x(13)-left}" height="${bottom-top}" fill="#eff3ef"/>`,
      `<text x="0" y="15" fill="${gray}">Concordance</text>`
    ];
    for (let i = 0; i <= 7; i++) {
      const tick = 0.50 + i * 0.02, py = y(tick);
      out.push(`<line x1="${left}" x2="${right}" y1="${py}" y2="${py}" stroke="${i ? "#dfe5df" : "#99ada7"}"/>`);
      if (height >= 230 || i % 2 === 0 || i === 7) {
        out.push(`<text x="${left - 9}" y="${py+4}" text-anchor="end" fill="${gray}">${tick.toFixed(2)}</text>`);
      }
    }
    out.push(
      `<line x1="${x(b)}" x2="${x(b)}" y1="26" y2="${bottom}" stroke="#468d81" stroke-dasharray="4 4"/>`,
      `<rect x="${x(b) - 19}" y="0" width="38" height="23" rx="6" fill="${teal}"/>`,
      `<text class="target" x="${x(b)}" y="16" fill="white" text-anchor="middle">${b}</text>`,
      `<text x="${(left+right)/2}" y="${height-2}" fill="${gray}" text-anchor="middle">Records reviewed</text>`
    );
    for (const n of budgets) {
      out.push(`<text x="${x(n)}" y="${bottom+20}" text-anchor="middle" fill="${n===b ? teal : gray}" class="${n===b ? "target" : ""}">${n}</text>`);
    }
    const shared = [4, 7, 13], path = [13, ...active, 62];
    out.push(poly(shared, "prefix", steel, 2.6));
    if (p === "full") {
      const py = point(62, "full")[1];
      out.push(`<line x1="${left}" x2="${right}" y1="${py}" y2="${py}" stroke="${rust}" stroke-width="2.4" stroke-dasharray="6 4"/>`);
    }
    out.push(poly(path, "blend", teal, 3));
    if (p !== "full") out.push(poly(path, p, rust, 2.4, true));
    for (const n of [...shared, 62]) {
      const [cx, cy] = point(n, "prefix");
      out.push(`<rect x="${cx-4}" y="${cy-4}" width="8" height="8" transform="rotate(45 ${cx} ${cy})" fill="${steel}" stroke="white"/>`);
    }
    for (const n of active) {
      const [cx, cy] = point(n, "blend");
      if (n === b) out.push(`<circle cx="${cx}" cy="${cy}" r="12" fill="${teal}" fill-opacity=".14"/>`);
      if (p !== "full") {
        const py = point(n, p)[1], r = n === b ? 7.5 : 6;
        out.push(`<rect x="${cx-r}" y="${py-r}" width="${2*r}" height="${2*r}" fill="${rust}" rx="1"><title>${names[p]} at ${n} reviews · ${score(s,n,p,metric).toFixed(5)}</title></rect>`);
      }
      out.push(`<circle cx="${cx}" cy="${cy}" r="${n===b ? 5.6 : 4}" fill="${teal}" stroke="white" stroke-width="1.6"><title>Blend at ${n} reviews · ${score(s,n,"blend",metric).toFixed(5)}</title></circle>`);
    }
    svg.setAttribute("viewBox", `0 0 ${width} ${height}`);
    svg.innerHTML = out.join("");
  }

  function drawBand({row}) {
    const svg = $("interval"), width = svg.clientWidth;
    if (!width) return;
    const low = Math.min(0, row.low), high = Math.max(0, row.high);
    const x = n => 12 + (width - 24) * (n - low) / (high - low);
    const a = x(row.low), z = x(0), c = x(row.mean), d = x(row.high);
    svg.setAttribute("viewBox", `0 0 ${width} 44`);
    svg.innerHTML = `
      <path d="M 3 14 H ${width - 3}" stroke="#7aa59c"/>
      <path d="M ${z} 1 V 26" stroke="white" stroke-dasharray="3 2"/>
      <path d="M ${a} 8 V 20 M ${a} 14 H ${d} M ${d} 8 V 20" stroke="#8cede0" stroke-width="3"/>
      <circle cx="${c}" cy="14" r="5.4" fill="#f3c48a" stroke="#113d3d" stroke-width="1.5"/>
      <text x="${z}" y="40" fill="#e0f5ed" text-anchor="middle">0</text>`;
  }

  function renderResult({s, b, p, metric, row}) {
    const sample = curve(s, b, "blend"), selectedReference = names[p];
    const n = Math.abs(row.mean * 1000);
    const gain = row.mean > 0;
    set("reference-name", selectedReference);
    set("comparison", "Blend − " + selectedReference + " · " + b + " reviews");
    set("delta", signed(row.mean));
    set("pairs", n ? `About ${precise(n, 2)} ${gain ? "more" : "fewer"} correctly ranked pairs per 1,000.`
      : "No change in correctly ranked pairs.");
    set("blend-score", sample[metric].toFixed(5));
    set("reference-label", selectedReference);
    set("reference-score", score(s, p === "full" ? 62 : b, p, metric).toFixed(5));
    set("band", band(row));
    const interpretation = row.low > 0 ? "The interval favours the blend."
      : row.high < 0 ? "The interval favours the comparison rule."
      : "The interval includes zero. The direction of the difference is uncertain.";
    set("interpretation", interpretation + " This describes one simulated comparison.");
    set("chart-note", metric === "truth"
      ? "The evaluator sees all simulated event times. The model sees only reviewed follow-up. All rules share the first 13 records."
      : "Only pairs with an observed event before the other record ends count here. Short follow-up changes which pairs qualify.");
    $("reference-help").innerHTML = "<strong>Blend</strong> uses earlier reviews to learn how much to trust individual event forecasts. " + explain[p];
    $("curve-table").innerHTML =
      `<caption>${cases.get(s)} · Mean concordance using ${metric === "truth" ? "complete times" : "observed pairs"}</caption>` +
      `<thead><tr><th scope="col">Reviews</th><th scope="col">Shared</th>${policies.map(k => `<th scope="col">${names[k]}</th>`).join("")}</tr></thead>` +
      `<tbody>${budgets.map(n => {
        const common = !active.includes(n);
        const cell = k => `<td>${score(s, n, k, metric).toFixed(5)}</td>`;
        return `<tr class="${b===n ? "selected" : ""}"><th scope="row">${n}</th>` +
          (common ? cell("prefix") + '<td>—</td>'.repeat(5) : '<td>—</td>' + policies.map(cell).join("")) + "</tr>";
      }).join("")}</tbody>`;
  }

  function renderMatrix({s, b, p, metric, row}) {
    const metricLabel = metric === "truth" ? "complete times" : "observed pairs";
    set("matrix-info", `Change in correctly ranked pairs per 1,000 for the blend versus ${names[p]} at ${b} reviews, using ${metricLabel}. Choose a cell to explore it. Columns add measurement noise, a rare subgroup, both or neither.`);
    document.querySelectorAll("[data-scenario]").forEach(button => {
      const key = button.dataset.scenario;
      button.setAttribute("aria-pressed", String(key === s));
      if (key === "all") return;
      const amount = paired(key, b, p, metric).mean * 1000;
      const magnitude = Math.abs(amount);
      const value = signed(amount, magnitude < 1 ? 2 : 1);
      button.textContent = value;
      button.className = (amount > 0 ? "gain" : "loss") + (magnitude >= 5 ? " high" : magnitude >= 1 ? " mid" : "");
      button.setAttribute("aria-label", cases.get(key) + ", " + value + " per thousand");
    });
    const sample = curve(s, b, "blend");
    set("slice-title", cases.get(s));
    set("slice-result", `Blend minus ${names[p]} at ${b} reviews is ${signed(row.mean)}. The pointwise 95% interval runs from ${band(row)}.`);
    set("slice-events", `The blend observed ${sample.events.toFixed(2)} events per training pool on average. It selected ${sample.overlap_pooled.toFixed(2)} of the same ${b-13} additional records as pooling.`);
    if (s === "all" || s.endsWith("-1")) {
      const r = group(s, b, "blend");
      const subset = s === "all" ? "Across the six settings with the group, " : "In this setting, ";
      set("slice-group", r.available ? subset + `the blend missed the rare group in ${fmt(r.missed)} of ${fmt(r.available)} pools containing a member (${(r.miss_rate*100).toFixed(1)}%).`
        : "No pool contained the rare group, so the miss rate is undefined.");
    } else {
      set("slice-group", "This condition has no artificial subgroup. Select Group or Both to examine missed reviews.");
    }
    set("slice-fits", `In the selected view, ${fmt(sample.constant_fits)} of ${fmt(sample.fits)} blend fits gave constant predictions. The individual forecast received an average weight of ${(sample.mean_alpha*100).toFixed(1)}%.`);
  }

  function renderChanges({s,b}) {
    const r = changes(s,b);
    set("change-scope", cases.get(s) + " · " + b + " reviews");
    set("changes-counts", `Of ${fmt(r.comparisons)} comparisons, the blend ranked events better in ${fmt(r.wins)}, worse in ${fmt(r.losses)} and tied in ${fmt(r.ties)}.`);
    set("changes-overlap", `The two rules picked identical sets in ${fmt(r.comparisons-r.different_sets)} comparisons. Across all comparisons, they differed by ${r.mean_replaced.toFixed(2)} records on average.`);
    const part = v => (1000*v).toFixed(3);
    const loss = part(r.negative_part), gain = part(r.positive_part);
    const w = v => v / maxPart * 236;
    $("changes-bars").innerHTML = `
      <title id="contribution-title">Losses ${loss} and gains ${gain} per thousand</title>
      <g font-size="19" font-weight="600">
        <text x="4" y="24" fill="${rust}">Losses −${loss}</text>
        <text x="496" text-anchor="end" y="24" fill="${teal}">Gains +${gain}</text>
      </g>
      <rect x="4" y="43" width="492" height="28" rx="5" fill="#e2e9e6"/>
      <rect x="${250-w(r.negative_part)}" y="43" width="${w(r.negative_part)}" height="28" rx="3" fill="${rust}"/>
      <rect x="250" y="43" width="${w(r.positive_part)}" height="28" rx="3" fill="${teal}"/>
      <path d="M250 34 V81" stroke="#14363a" stroke-width="2"/>
      <text x="250" y="103" text-anchor="middle" font-size="17" fill="${gray}">0</text>`;
    set("change-net", signed(r.mean*1000,3));
    set("change-abs", part(r.mean_abs));
  }

  function renderDecision() {
    const targets = ["random", "full"].map(k => data.contrasts.find(r => r.contrast === k));
    const passed = targets.every(r => r.verdict === "above");
    set("verdict", passed ? "Both simulation targets were met." : "The evidence is insufficient to claim these savings.");
    const labels = {above: "Cleared", below: "Below target", unclear: "Unresolved"};
    const primary = data.contrasts.find(r => r.contrast === "pooled");
    set("primary-result", `The main test of the new method compared it with pooling. The gain was ${signed(primary.mean)} (simultaneous 95% interval ${band(primary)}). Even the upper limit fell short of the ${signed(primary.threshold,3)} target.`);
    $("gates").innerHTML = targets.map(r => `
      <div>
        <div class="gate-label">Blend vs ${names[r.contrast]} <span>${labels[r.verdict]}</span></div>
        <p>Difference <strong>${signed(r.mean)}</strong> &nbsp; · &nbsp; Target ${signed(r.threshold, 3)}</p>
        <p>Simultaneous 95% interval ${band(r)}</p>
      </div>`).join("");
  }

  function draw() {
    const state = comparison();
    drawCurve(state);
    drawBand(state);
  }

  function refresh() {
    const state = comparison();
    meter(state.b);
    renderResult(state);
    renderMatrix(state);
    renderChanges(state);
    draw();
  }

  setupMatrix();
  renderDecision();
  $("curves").addEventListener("change", refresh);
  document.querySelectorAll("[data-scenario]").forEach(button => {
    button.addEventListener("click", () => {
      $("scenario").value = button.dataset.scenario;
      refresh();
    });
  });
  $("reset").addEventListener("click", () => {
    $("scenario").value = "all";
    $("reference").value = "pooled";
    document.querySelector('input[name="budget"][value="38"]').checked = true;
    document.querySelector('input[name="metric"][value="truth"]').checked = true;
    refresh();
  });
  $("explorer").hidden = false;
  $("review-meter").hidden = false;
  refresh();
  $("missing").hidden = true;
  if ("ResizeObserver" in window) {
    const observer = new ResizeObserver(draw);
    observer.observe($("curve"));
    observer.observe($("interval"));
  } else {
    window.addEventListener("resize", draw);
  }
})();
