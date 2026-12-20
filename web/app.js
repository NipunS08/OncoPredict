(() => {
  "use strict";
  const get = id => document.getElementById(id);
  const make = (tag, text, cls) => {
    const node = document.createElement(tag);
    if (text != null) node.textContent = text;
    if (cls) node.className = cls;
    return node;
  };
  function metricRow(label, value, cls) {
    const dt = make("dt");
    dt.append(make("i", null, cls), label);
    return [dt, make("dd", value)];
  }
  function table(id, headers, values) {
    const tab = get(id);
    const head = make("thead");
    const body = make("tbody");
    for (const [row, cells] of [headers, ...values].entries()) {
      const tr = make("tr");
      cells.forEach((value, col) => {
        const cell = make(row && col ? "td" : "th", value);
        if (!row || !col) cell.scope = row ? "row" : "col";
        tr.append(cell);
      });
      (row ? body : head).append(tr);
    }
    tab.replaceChildren(tab.caption, head, body);
  }
  function radioGroup(name, callback) {
    for (const control of document.querySelectorAll('input[name="' + name + '"]')) {
      if (control.checked) callback(control.value);
      control.addEventListener("change", () => callback(control.value));
    }
  }

  // All graphics are drawn locally. Tables supply exact values and text alternatives.
  function canvas(container, label) {
    const width = container.clientWidth;
    const height = container.clientHeight;
    const svg = document.createElementNS("http://www.w3.org/2000/svg", "svg");
    svg.setAttribute("viewBox", [0, 0, width, height].join(" "));
    svg.setAttribute("role", "img");
    svg.setAttribute("aria-label", label);
    container.replaceChildren(svg);
    const add = (tag, attributes, text) => {
      const mark = document.createElementNS(svg.namespaceURI, tag);
      for (const [key, value] of Object.entries(attributes)) mark.setAttribute(key, value);
      if (text != null) mark.textContent = text;
      svg.append(mark);
    };
    const line = (x1, y1, x2, y2, cls = "rule") => add("line", {x1, y1, x2, y2, class: cls});
    const title = (x, y, text, anchor = "middle", cls = "") =>
      add("text", {x, y, "text-anchor": anchor, class: cls}, text);
    return {width, height, add, line, title};
  }
  function responsive(element, draw) {
    draw();
    if (window.ResizeObserver) new ResizeObserver(draw).observe(element);
    else window.addEventListener("resize", draw);
  }

  // Fixed source metadata from Section 5 of PROJECT_PLAN.md. A later event
  // counts as event-free at the chosen horizon, early censoring leaves it unknown.
  const horizons = {3: [12, 45, 5], 5: [16, 31, 15], all: [21, 0, 41]};
  radioGroup("window", key => {
    const labels = key === "all"
      ? ["Recorded oral cancer", "", "Censored at last contact"]
      : ["Cancer by " + key + " years", "Event-free at " + key + " years", "Unknown at " + key + " years"];
    const list = make("dl", null, "scores");
    const bars = horizons[key].map((count, i) => {
      if (count) list.append(...metricRow(labels[i], count, "swatch swatch-" + i));
      const part = make("span");
      part.style.width = 100 * count / 62 + "%";
      return part;
    });
    get("bar").replaceChildren(...bars);
    get("window-text").replaceChildren(list);
  });

  // The fictional exercise has no input from the historical data. Profile
  // coordinates alone determine the entire geometric acquisition sequence.
  const profiles = [
    [0.12, 0.19], [0.78, 0.79], [0.31, 0.15], [0.13, 0.76],
    [0.46, 0.58], [0.85, 0.17], [0.25, 0.91], [0.90, 0.62],
    [0.17, 0.38], [0.62, 0.88], [0.64, 0.24], [0.29, 0.68]
  ];
  const letter = i => String.fromCharCode(65 + i);
  const distances = profiles.map(([x, y]) => profiles.map(([u, v]) => Math.hypot(x - u, y - v)));
  const positive = distances.flat().filter(d => d > 0).sort((a, b) => a - b);
  const sigma = (positive[positive.length / 2 - 1] + positive[positive.length / 2]) / 2;
  const similarity = distances.map(row => row.map(d => Math.exp(-0.5 * (d / sigma) ** 2)));
  function coverage(selected) {
    const best = similarity.map(row => Math.max(...selected.map(i => row[i])));
    return best.reduce((a, b) => a + b, 0) / best.length;
  }
  const policies = {coverage: [0, 1], random: [0, 1, 2, 8, 9, 3, 5, 11, 6, 4, 10, 7]};
  while (policies.coverage.length < profiles.length) {
    const chosen = policies.coverage;
    const options = profiles.map((_, i) => i).filter(i => !chosen.includes(i));
    options.sort((a, b) => coverage([...chosen, b]) - coverage([...chosen, a]) || a - b);
    chosen.push(options[0]);
  }
  // Fictional follow-up, for display after review only.
  const outcomes = [
    [3.8, false], [2.6, true], [0.7, false], [4.5, false],
    [1.9, true], [3.2, false], [2.4, false], [6.1, false],
    [4.2, true], [3.5, false], [1.3, true], [5.2, false]
  ];
  let policy, paid;
  const scatter = get("scatter");
  function drawLab() {
    const chosen = policies[policy].slice(0, paid);
    const next = policies[policy][paid];
    const {width, height, line, title, add} = canvas(scatter,
      "Fictional expression profiles. Reviewed " + chosen.map(letter).join(", ") +
      (next == null ? ". All complete." : ". Next " + letter(next) + "."));
    const x = value => 28 + value * (width - 44);
    const y = value => height - 44 - value * (height - 76);
    for (const tick of [0, 0.25, 0.5, 0.75, 1]) {
      line(x(tick), y(0), x(tick), y(1));
      line(x(0), y(tick), x(1), y(tick));
      if (tick % 0.5 === 0) {
        title(x(tick), y(0) + 20, tick);
        title(x(0) - 7, y(tick) + 4, tick, "end");
      }
    }
    title(0, 14, "Inflammation score", "start");
    title((x(0) + x(1)) / 2, height - 3, "Cell division score");
    profiles.forEach(([a, b], i) => {
      const reviewed = chosen.includes(i);
      const cx = x(a), cy = y(b), r = width < 340 ? 10 : 12;
      if (i === next) add("circle", {cx, cy, r: r + 4, fill: "none", stroke: "#a14e0a", "stroke-width": 2});
      add("circle", {cx, cy, r, fill: reviewed ? "#006b60" : "#fff", stroke: reviewed ? "#006b60" : "#5a6879"});
      title(cx, cy + 4, letter(i), "middle", reviewed ? "paid-text" : "unseen-text");
    });
  }
  function updateLab() {
    const chosen = policies[policy].slice(0, paid);
    const next = policies[policy][paid];
    const value = coverage(chosen);
    const last = chosen[chosen.length - 1];
    const outcome = i => (outcomes[i][1] ? "Event" : "Censored") + " at " + outcomes[i][0].toFixed(1) + " years";
    const number = make("p", paid + " ", "number");
    number.append(make("span", "of 12 reviewed", "unit"));
    const gain = next == null ? "All profiles covered." :
      "Next is " + letter(next) + ". Coverage would rise by " + (coverage([...chosen, next]) - value).toFixed(3) + ".";
    get("lab-info").replaceChildren(number, make("p", "Pool coverage " + value.toFixed(3) + " / 1"),
      make("p", gain), make("p", "Last reviewed " + letter(last) + " · " + outcome(last), "fine"));
    get("next").disabled = next == null;
    get("undo").disabled = get("reset").disabled = paid === 2;
    table("toy-table", ["Profile", "Division", "Inflammation", "Follow-up"],
      profiles.map(([a, b], i) => [letter(i) + (next === i ? " · Next" : ""), a.toFixed(2), b.toFixed(2),
        chosen.includes(i) ? outcome(i) : "Hidden"]));
    drawLab();
  }
  radioGroup("policy", key => { policy = key; paid = 2; updateLab(); });
  get("next").addEventListener("click", () => { paid = Math.min(12, paid + 1); updateLab(); });
  get("undo").addEventListener("click", () => { paid = Math.max(2, paid - 1); updateLab(); });
  get("reset").addEventListener("click", () => { paid = 2; updateLab(); });
  responsive(scatter, drawLab);

  // Keep the measured section hidden when the local release is absent or malformed.
  const result = window.ONCO_RESULTS;
  const checkpoints = [5, 10, 20, 40, 60, 80, 100];
  const series = (values, max = 1) => Array.isArray(values) && values.length === checkpoints.length &&
    checkpoints.every((_, i) => Number.isFinite(values[i]) && values[i] >= 0 && values[i] <= max);
  const signed = n => (Math.abs(n) < 0.0005 ? "0.000" : (n > 0 ? "+" : "−") + Math.abs(n).toFixed(3));
  if (!result || result.n !== 62 || result.events !== 21 || !result.curves ||
      !series(result.curves.coverage) || !series(result.curves.random) ||
      !Number.isFinite(result.delta) || Math.abs(result.delta) > 1 ||
      !Array.isArray(result.budgets) || result.budgets.length !== checkpoints.length ||
      !Array.isArray(result.reviews) || result.reviews.length !== checkpoints.length ||
      !checkpoints.every((p, i) => result.budgets[i] === p && /^\d{1,2}([–-]\d{1,2})?$/.test(result.reviews[i]))) return;

  const {budgets, reviews, curves, delta, interval, bootstrapCount, eventsByPolicy, failuresByPolicy} = result;
  const names = {coverage: "Coverage", random: "Random", order: "Order utility"};
  const keys = Object.keys(names).filter(key => series(curves[key]));
  const palette = {coverage: "#006b60", random: "#5a6879", order: "#684ba5"};
  const styles = {coverage: "none", random: "7 5", order: "1 5"};
  const hasCounts = keys.every(k => series(eventsByPolicy?.[k], 21) && series(failuresByPolicy?.[k]));
  const chart = get("chart");
  const active = () => keys.filter(k => k === "coverage" || get("show-" + k).checked);
  let selected = 4;
  get("order-label").hidden = !keys.includes("order");
  get("empty").hidden = true;
  get("measured").hidden = false;
  get("delta").textContent = signed(delta);
  const boundsOK = Array.isArray(interval) && interval.length === 2 &&
    interval.every(n => Number.isFinite(n) && Math.abs(n) <= 1) && interval[0] <= interval[1] &&
    Number.isInteger(bootstrapCount) && bootstrapCount > 0;
  const uncertainty = boundsOK
    ? "Exploratory 95% interval from " + bootstrapCount.toLocaleString("en") + " paired patient bootstrap replays, " +
      signed(interval[0]) + " to " + signed(interval[1]) + ". " +
      (interval[0] <= 0 && interval[1] >= 0 ? "The interval includes zero." : "The estimate needs independent validation.")
    : "A paired bootstrap interval is unavailable. The difference is descriptive.";
  get("interval").textContent = "Average concordance difference across 40–80% reviewed. " + uncertainty;
  const headers = ["Budget", "Reviews", ...keys.map(k => names[k])];
  if (hasCounts) for (const key of keys) headers.push(names[key] + " events", names[key] + " failures");
  table("curve-table", headers, budgets.map((p, i) => {
    const row = [p + "%", reviews[i], ...keys.map(k => curves[k][i].toFixed(3))];
    if (hasCounts) for (const key of keys) row.push(eventsByPolicy[key][i].toFixed(2),
      (100 * failuresByPolicy[key][i]).toFixed(1) + "%");
    return row;
  }));

  function drawCurve() {
    const shown = active();
    const label = shown.map(key => names[key] + " " + curves[key][selected].toFixed(3)).join(", ");
    const {width, height, add, line, title} = canvas(chart,
      "Held-out concordance at " + budgets[selected] + "% reviewed. " + label + ". All budgets in the table.");
    // Keep the vertical scale unchanged when a comparison is toggled.
    const values = [0.5, ...keys.flatMap(k => curves[k])];
    const low = Math.max(0, Math.floor(20 * Math.min(...values)) - 1);
    const high = Math.min(20, Math.ceil(20 * Math.max(...values)) + 1);
    const x = p => 39 + (width - 59) * p / 100;
    const y = score => 32 + (height - 79) * (high - score * 20) / (high - low);
    const base = y(low / 20), top = y(high / 20);
    add("rect", {x: x(40), width: x(80) - x(40), y: top, height: base - top, fill: "#edf5ee"});
    title(0, 14, "Held-out concordance", "start");
    for (let t = low; t <= high; t++) {
      if (t !== 10 && (t - 10) % Math.ceil((high - low) / 8)) continue;
      line(x(0), y(t/20), x(100), y(t/20), t === 10 ? "ref" : "rule");
      title(x(0) - 7, y(t/20) + 4, (t / 20).toFixed(2), "end");
    }
    for (const p of budgets) {
      if ((p === 5 && width < 540) || (p === 10 && width < 325)) continue;
      title(x(p), base + 19, p + "%");
    }
    title((x(0) + x(100)) / 2, height - 3, "Training pool reviewed");
    line(x(budgets[selected]), top, x(budgets[selected]), base, "ref");
    for (const key of shown.slice().reverse()) {
      const points = budgets.map((p, i) => [x(p), y(curves[key][i])]);
      const color = palette[key];
      add("polyline", {points: points.map(pair => pair.join(",")).join(" "), class: "path", stroke: color,
        "stroke-width": key === "coverage" ? 2.8 : 2.2, "stroke-dasharray": styles[key]});
      points.forEach(([cx, cy], i) => {
        const r = i === selected ? 5.5 : 3.2;
        const attrs = {fill: color, stroke: "#fff", "stroke-width": 1};
        if (key === "random") add("rect", {...attrs, x: cx - r, y: cy - r, width: 2*r, height: 2*r});
        else if (key === "order") add("rect", {...attrs, x: cx - r, y: cy - r, width: 2*r, height: 2*r,
          transform: "rotate(45 " + cx + " " + cy + ")"});
        else add("circle", {...attrs, cx, cy, r});
      });
    }
  }
  function showBudget(i) {
    selected = i;
    controls[i].checked = true;
    get("reviews").textContent = reviews[i];
    get("scores").replaceChildren(...active().flatMap(k =>
      metricRow(names[k], curves[k][i].toFixed(3), "key " + (k === "coverage" ? "cover" : k))));
    let note = i < 3 ? "The policies use the same initial reviews." :
      i === 6 ? "Every policy has the complete training pool." :
      "Coverage minus random at this budget is " + signed(curves.coverage[i] - curves.random[i]) + ".";
    if (hasCounts) note += " Coverage averaged " + eventsByPolicy.coverage[i].toFixed(1) +
      " events. " + (100 * failuresByPolicy.coverage[i]).toFixed(1) + "% of fits failed.";
    get("comparison").textContent = note;
    drawCurve();
  }
  const controls = budgets.map((p, i) => {
    const input = make("input");
    input.type = "radio";
    input.name = "budget";
    input.value = String(p);
    input.addEventListener("change", () => showBudget(i));
    const label = make("label");
    label.append(input, make("span", p + "%"));
    get("budgets").append(label);
    return input;
  });
  chart.addEventListener("click", event => {
    const box = chart.getBoundingClientRect();
    const p = 100 * (event.clientX - box.left - 39) / (box.width - 59);
    const distances = budgets.map(b => Math.abs(b - p));
    showBudget(distances.indexOf(Math.min(...distances)));
  });
  for (const key of ["random", "order"]) {
    get("show-" + key).addEventListener("change", () => showBudget(selected));
  }
  showBudget(selected);
  responsive(chart, drawCurve);
})();
