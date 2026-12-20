// Use the same isolated, offline browser harness as the historical study.
import {mkdir, writeFile} from "node:fs/promises";

async function inspectLab(exhaustive) {
  const one = selector => document.querySelector(selector);
  const all = selector => [...document.querySelectorAll(selector)];
  const check = (ok, msg) => { if (!ok) throw Error(innerWidth + "px " + msg); };
  const data = window.ONCO_LAB;
  check(data && !one("#explorer").hidden && one("#missing").hidden, "aggregate lab missing");
  const change = (selector, value) => {
    const el = one(selector);
    if (el.value !== value) {
      el.value = value;
      el.dispatchEvent(new Event("change", {bubbles: true}));
    }
    check(el.value === value, "missing choice " + value);
  };
  const radio = (name, value) => {
    const toggle = one('input[name="' + name + '"][value="' + value + '"]');
    if (!toggle.checked) toggle.click();
  };
  const numbers = selector => (one(selector).textContent.replaceAll("−", "-")
    .match(/[+-]?\d+\.\d+/g) || []).map(Number);
  function numeric(selector, expected) {
    const values = numbers(selector);
    check(values.length === expected.length && values.every((v,i) => Math.abs(v-expected[i]) < 0.000051),
      selector + " differs from data " + values + " expected " + expected);
  }
  function layout() {
    check(document.documentElement.scrollWidth <= innerWidth+1, "horizontal overflow");
    check(one("#curve").clientWidth > 140 && one("#curve").clientHeight > 110, "empty chart");
    check(!/NaN|undefined|Infinity/.test(one("#explorer").innerText), "broken label");
    check(!/NaN|undefined|Infinity/.test(one("#curve").outerHTML), "broken geometry");
  }
  const frame = () => new Promise(resolve => requestAnimationFrame(() => requestAnimationFrame(resolve)));
  await frame();
  layout();
  const decision = one("#decision").innerText;
  const primary = data.contrasts.find(r=>r.contrast==="pooled");
  check(primary.high<primary.threshold && one("#primary-result").textContent.includes(primary.high.toFixed(5)),
        "unverified fixed comparison");
  const rows = exhaustive ? data.paired : data.paired.filter((r,i) => i%53===0 || i===389);
  check(data.paired.length===390 && all("#scenario option").length===13, "incomplete comparisons");
  for (const r of rows) {
    const scenario = r.condition === "all" ? "all" : [r.condition,r.noise,r.rare].join("-");
    change("#scenario",scenario);
    change("#reference",r.reference);
    radio("budget",r.budget);
    radio("metric",r.metric);
    const score = policy => data.curves.find(c => c.condition===r.condition && c.noise===r.noise &&
      c.rare===r.rare && c.budget===(policy==="full"?62:r.budget) && c.policy===policy)[r.metric];
    numeric("#delta", [r.mean]);
    numeric("#blend-score", [score("blend")]);
    numeric("#reference-score", [score(r.reference)]);
    numeric("#band",[r.low,r.high]);
    const part = data.changes.find(c=>c.budget===r.budget && c.condition===r.condition &&
      c.noise===r.noise && c.rare===r.rare);
    for (const [id,k] of [["#change-net","mean"],["#change-abs","mean_abs"]])
      check(Math.abs(numbers(id)[0]-part[k]*1000)<=0.000501,"decomposition readout " + id);
    check(one("#decision").textContent.trim().length>0,"decision unavailable");
    if (!exhaustive) { await frame(); layout(); }
  }
  for (const cell of all("button[data-scenario]")) {
    cell.click();
    check(one("#scenario").value===cell.dataset.scenario,"matrix selection");
  }
  for (const details of all("details")) details.open=true;
  await frame();
  layout();
  check(decision===one("#decision").innerText,"descriptive controls changed planned decision");
  one("#reset").click();
  check(one("#scenario").value==="all" && one("#reference").value==="pooled" &&
        one('input[name="budget"]:checked').value==="38" &&
        one('input[name="metric"]:checked').value==="truth","reset failed");
  return rows.length;
}

export async function runLab({send,evaluate,navigate}) {
  const single = process.argv.includes("--portable");
  const page = new URL(single ? "../reports/OncoPredict.html" : "../web/lab.html", import.meta.url).href;
  for (const width of [320,390,768,1024,1440]) {
    await send("Emulation.setDeviceMetricsOverride",{width,height:960,deviceScaleFactor:1,mobile:false});
    await navigate("?lab=" + width, page);
    if (process.argv.includes("--screenshots") && [390,1440].includes(width)) {
      await evaluate("new Promise(r=>requestAnimationFrame(()=>requestAnimationFrame(()=>r(1))))");
      const height = await evaluate("document.documentElement.scrollHeight");
      const {data} = await send("Page.captureScreenshot",{format:"png",captureBeyondViewport:true,
        clip:{x:0,y:0,width,height,scale:width>1000?0.74:1}});
      await mkdir(new URL("../.cache/",import.meta.url),{recursive:true});
      await writeFile(new URL("../.cache/lab-"+width+".png",import.meta.url),Buffer.from(data,"base64"));
    }
    const count = await evaluate("(" + inspectLab.toString() + ")(" + (width===1440) + ")");
    console.log(width + "px verified " + count + " numerical comparisons");
  }
  await evaluate("document.querySelector('input[name=budget]:checked').focus()");
  for (const type of ["keyDown","keyUp"])
    await send("Input.dispatchKeyEvent",{type,key:"ArrowRight",code:"ArrowRight",windowsVirtualKeyCode:39});
  if (!await evaluate("document.querySelector('input[name=budget]:checked').value==='50'"))
    throw Error("Budget keyboard navigation");
  if (single) {
    if (await evaluate("document.querySelectorAll('script[src], link[rel=stylesheet],a:not([href^=\"#\"])').length"))
      throw Error("Portable file has external dependencies");
  } else {
    await send("Network.setBlockedURLs",{urls:["http://*","https://*","*lab-data.js"]});
    await navigate("?missing=simulation",page);
    if (!await evaluate("document.querySelector('#explorer').hidden && !document.querySelector('#missing').hidden"))
      throw Error("Explorer showed results with no data");
  }
  console.log(single ? "Keyboard and standalone checks passed" : "Keyboard and missing-data checks passed");
}
