// Only numeric cohort summaries from the local review export enter this panel.
(() => {
  "use strict";
  const byId = id => document.getElementById(id);
  const data = window.ONCO_REVIEW;
  const names = {
    random: "Random", coverage: "Coverage",
    diversity: "Farthest-first", order: "Order + coverage"
  };
  const policies = Object.keys(names);
  const valid = study => study && Number.isFinite(study.full) && study.full >= 0 &&
    study.full <= 1 && policies.every(p => {
      const r = study.methods?.[p];
      return r && [r.c, r.low, r.high].every(Number.isFinite) &&
        r.c >= 0 && r.c <= 1 && r.low >= -0.08 && r.low <= r.high && r.high <= 0.06 &&
        r.c - study.full >= -0.08 && r.c - study.full <= 0.06 &&
        r.draws === (p === "order" ? 250 : 1000);
    });
  if (data?.version !== 1 || !valid(data.original) || !valid(data.common)) return;
  const main = window.ONCO_RESULTS;
  if (!main || main.n !== 62 || main.events !== 21 || main.budgets?.[4] !== 60 ||
      !["random", "coverage", "order"].every(p =>
        Math.abs(main.curves?.[p]?.[4] - data.original.methods[p].c) < 1e-12 &&
        Math.abs(main.curves?.[p]?.[6] - data.original.full) < 1e-12)) return;

  const element = (tag, text, cls) => {
    const el = document.createElement(tag);
    if (text != null) el.textContent = text;
    if (cls) el.className = cls;
    return el;
  };
  const x = v => (v + 0.08) / 0.14 * 100;
  const number = v => (v > 0 ? "+" : v < 0 ? "−" : "") + Math.abs(v).toFixed(4);
  const field = name => document.querySelector('input[name="' + name + '"]:checked').value;
  function draw() {
    const study = data[field("gene-list")];
    const tolerance = Number(field("loss"));
    const chart = byId("evidence-chart");
    const tab = byId("review-table");
    const head = element("thead");
    const body = element("tbody");
    const columns = element("tr");
    for (const name of ["Method", "C at 60%", "Change", "Lower 95%", "Upper 95%", "Draws"]) {
      const th = element("th", name);
      th.scope = "col";
      columns.append(th);
    }
    head.append(columns);
    byId("full-score").textContent = study.full.toFixed(4);
    chart.replaceChildren();
    chart.style.setProperty("--limit", x(-tolerance) + "%");
    chart.style.setProperty("--zero", x(0) + "%");
    for (const p of policies) {
      const r = study.methods[p];
      const delta = r.c - study.full;
      const row = element("div", null, "review-row");
      row.dataset.policy = p;
      const track = element("div", null, "track");
      track.setAttribute("aria-hidden", "true");
      const line = element("span", null, "whisker");
      line.style.left = x(r.low) + "%";
      line.style.width = x(r.high) - x(r.low) + "%";
      const dot = element("i");
      dot.style.left = x(delta) + "%";
      track.append(line, dot);
      const label = element("div", null, "estimate");
      label.append(element("b", number(delta)), element("span", number(r.low) + " to " + number(r.high)));
      row.append(element("span", names[p], "method"), track, label);
      chart.append(row);
      const tr = element("tr");
      const th = element("th", names[p]);
      th.scope = "row";
      tr.append(th);
      for (const value of [r.c.toFixed(4), number(delta), number(r.low), number(r.high), r.draws.toLocaleString("en")]) {
        tr.append(element("td", value));
      }
      body.append(tr);
    }
    const axis = element("div", null, "review-row");
    const ticks = element("div", null, "review-ticks");
    ticks.setAttribute("aria-hidden", "true");
    for (const v of [-0.08, -0.04, 0, 0.04, 0.06]) {
      const label = element("span", v ? (v > 0 ? "+" : "−") + Math.abs(v).toFixed(2) : "0");
      label.style.left = x(v) + "%";
      ticks.append(label);
    }
    axis.append(ticks);
    chart.append(axis);
    tab.replaceChildren(tab.caption, head, body);
    const clear = policies.filter(p => study.methods[p].low > -tolerance);
    byId("loss-note").textContent = clear.length
      ? clear.map(p => names[p]).join(", ") + " cleared the illustrative limit of " +
        tolerance.toFixed(3) + ". Independent testing is still needed."
      : "All four intervals allow a loss greater than " + tolerance.toFixed(3) +
        ". The data leave too much uncertainty to conclude that 60% review is enough.";
  }
  byId("evidence").querySelectorAll('input[type="radio"]').forEach(el => el.addEventListener("change", draw));
  draw();
  byId("review-unavailable").hidden = true;
  byId("review-panel").hidden = false;
})();
