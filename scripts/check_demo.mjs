// Exercise the local preview in a disposable headless Chromium on a private pipe.
// Run with Node 20+ and Chrome or CHROMIUM_BIN=/path/to/chromium. No packages needed.
import {spawn} from "node:child_process";
import {once} from "node:events";
import {existsSync} from "node:fs";
import {mkdir, mkdtemp, rm, writeFile} from "node:fs/promises";
import {tmpdir} from "node:os";
import {join} from "node:path";
import {setTimeout as delay} from "node:timers/promises";

const chrome = [process.env.CHROMIUM_BIN, "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
  "/usr/bin/chromium", "/usr/bin/google-chrome"].find(p => p && existsSync(p));
if (!chrome) throw Error("Set CHROMIUM_BIN to a local Chromium executable.");
const directory = await mkdtemp(join(tmpdir(), "oncopredict-preview-"));
const page = new URL("../web/index.html", import.meta.url).href;
const browser = spawn(chrome, [
  "--headless", "--remote-debugging-pipe", "--no-first-run", "--no-default-browser-check",
  "--disable-background-networking", "--disable-sync", "--disable-component-update",
  "--disable-extensions", "--no-pings", "--disable-breakpad", "--disable-crash-reporter",
  "--host-resolver-rules=MAP * ~NOTFOUND", "--user-data-dir=" + join(directory, "profile"),
  "about:blank"
], {stdio:["ignore","ignore","pipe","pipe","pipe"],
    env:{...process.env, HOME:directory, TMPDIR:directory}});
const closed = once(browser, "close");
const waiting = new Map(), faults = [];
let serial = 0, buffer = "", log = "";
browser.stderr.on("data", bytes => {log = (log + bytes).slice(-1000);});
browser.stdio[3].on("error", err => faults.push(err.message));
browser.stdio[4].setEncoding("utf8");
browser.stdio[4].on("data", bytes => {
  buffer += bytes;
  while (buffer.includes("\0")) {
    const end = buffer.indexOf("\0");
    const message = JSON.parse(buffer.slice(0,end));
    buffer = buffer.slice(end+1);
    if (message.method === "Runtime.exceptionThrown") faults.push(message.params.exceptionDetails.text);
    if (message.method === "Network.requestWillBeSent" && /^https?:/.test(message.params.request.url))
      faults.push("Demo attempted a network request");
    const item = waiting.get(message.id);
    if (item) {
      clearTimeout(item.timer);
      waiting.delete(message.id);
      if (message.error) item.reject(Error(message.error.message));
      else item.resolve(message.result);
    }
  }
});
browser.on("close", (code, signal) => {
  for (const item of waiting.values()) {
    clearTimeout(item.timer);
    item.reject(Error("Browser quit (" + (signal || code) + "). " + log));
  }
  waiting.clear();
});
function request(method, params = {}, sessionId) {
  return new Promise((resolve, reject) => {
    const id = ++serial;
    const timer = setTimeout(() => reject(Error(method + " timed out")), 12000);
    waiting.set(id, {resolve, reject, timer});
    browser.stdio[3].write(JSON.stringify({method, params, sessionId, id}) + "\0");
  });
}

// Runs only inside the test browser against this project's static page.
async function inspect() {
  const one = selector => document.querySelector(selector);
  const all = selector => [...document.querySelectorAll(selector)];
  function check(ok, message) { if (!ok) throw Error(innerWidth + "px: " + message); }
  function fits() {
    check(document.documentElement.scrollWidth <= innerWidth + 1, "page overflows horizontally");
  }
  fits();
  const data = window.ONCO_RESULTS;
  check(data && !one("#measured").hidden && one("#empty").hidden, "missing historical results");
  check(all("#curve-table tbody tr").length === 7, "missing curve rows");
  const radios = all("#budgets input");
  check(radios.length === 7, "budget selector count");
  for (const [i, radio] of radios.entries()) {
    radio.click();
    check(one("#reviews").textContent === data.reviews[i], "review count at " + radio.value);
    check(one("#scores dd").textContent === data.curves.coverage[i].toFixed(3), "coverage readout");
    check(one("#chart svg").getAttribute("aria-label").includes(radio.value + "%"), "chart label");
  }
  for (const toggle of ["#show-random", "#show-order"]) {
    const paths = () => all("#chart polyline").length;
    const start = paths();
    one(toggle).click();
    check(paths() !== start, "series toggle " + toggle);
    one(toggle).click();
    check(paths() === start, "series reset " + toggle);
  }
  for (const [period, expected] of [["3","12,45,5"],["5","16,31,15"],["all","21,41"]]) {
    one('input[name="window"][value="' + period + '"]').click();
    check(all("#window-text dd").map(e => e.textContent).join(",") === expected, "horizon " + period);
  }
  check(one("#evidence"), "missing 60% study");
  {
    check(!one("#review-panel").hidden && one("#review-unavailable").hidden, "missing comparison panel");
    check(one('input[name="gene-list"]:checked')?.value === "original", "default gene list");
    check(one('input[name="loss"]:checked')?.value === "0.020", "default tolerance");
    for (const [list, full] of [["original","0.7011"],["common","0.7078"]]) {
      one('input[name="gene-list"][value="' + list + '"]').click();
      check(one("#full-score").textContent.includes(full), "full score on " + list);
      check(all("#evidence-chart [data-policy]").length === 4, "evidence policy rows");
      check(all("#review-table tbody tr").length === 4, "evidence table rows");
      const study = window.ONCO_REVIEW[list];
      const number = value => Number(value.replace("−", "-").replaceAll(",", ""));
      const keys = ["random", "coverage", "diversity", "order"];
      for (const [i, tr] of all("#review-table tbody tr").entries()) {
        const key = keys[i];
        const r = study.methods[key];
        const expected = [r.c, r.c - study.full, r.low, r.high, r.draws];
        const readout = [...tr.querySelectorAll("td")].map(td => number(td.textContent));
        check(readout.length === expected.length && expected.every((v, j) =>
          Number(v.toFixed(4)) === readout[j]), "numerical table " + list + " " + key);
        const row = one('#evidence-chart [data-policy="' + key + '"]');
        check(row.querySelector(".method").textContent === tr.querySelector("th").textContent,
          "comparison method label " + key);
        const point = parseFloat(row.querySelector("i").style.left);
        const span = row.querySelector(".whisker").style;
        const coords = [point, parseFloat(span.left), parseFloat(span.left) + parseFloat(span.width)];
        check(coords.every((x, j) => Math.abs(x * 0.0014 - 0.08 - expected[j + 1]) < 1e-6),
          "comparison graph " + list + " " + key);
      }
      const measured = one("#review-table").textContent;
      for (const loss of ["0.010", "0.020", "0.030"]) {
        one('input[name="loss"][value="' + loss + '"]').click();
        check(one("#loss-note").textContent.includes(loss), "loss threshold " + loss);
        check(one("#review-table").textContent === measured, "tolerance changed measured results");
        fits();
      }
    }
  }
  for (const mode of ["random","coverage"]) {
    one('input[name="policy"][value="' + mode + '"]').click();
    const hidden = () => all("#toy-table tbody tr td:last-child").filter(e => e.textContent === "Hidden").length;
    check(hidden() === 10 && one("#undo").disabled, "lab starting state");
    one("#next").click();
    check(hidden() === 9, "lab reveals one");
    one("#undo").click();
    check(hidden() === 10, "lab undo");
    for (let i = 0; i < 10; i++) one("#next").click();
    check(!hidden() && one("#next").disabled, "lab terminal state");
    one("#reset").click();
    check(hidden() === 10 && !one("#next").disabled, "lab reset");
  }
  for (const detail of all("details")) detail.open = true;
  await new Promise(resolve => requestAnimationFrame(() => requestAnimationFrame(resolve)));
  fits();
  for (const id of ["#chart","#scatter"]) {
    const svg = one(id + " svg");
    check(svg && svg.clientWidth > 150 && svg.clientHeight > 100, "collapsed chart " + id);
    check(Math.abs(svg.clientWidth - svg.viewBox.baseVal.width) < 2, "chart resize " + id);
  }
  return innerWidth;
}

try {
  const {targetId} = await request("Target.createTarget", {url:"about:blank"});
  const {sessionId} = await request("Target.attachToTarget", {targetId, flatten:true});
  const send = (method, params) => request(method, params, sessionId);
  await send("Network.enable");
  await send("Network.setBlockedURLs", {urls:["http://*", "https://*"]});
  await send("Runtime.enable");
  async function evaluate(expression) {
    const result = await send("Runtime.evaluate", {expression, awaitPromise:true, returnByValue:true});
    if (result.exceptionDetails)
      throw Error(result.exceptionDetails.exception?.description || result.exceptionDetails.text);
    return result.result.value;
  }
  async function navigate(suffix, base = page) {
    await send("Page.navigate", {url:base + suffix});
    let loaded = false;
    for (let i=0; i<150 && !loaded; i++) {
      await delay(30);
      loaded = await evaluate('location.search === "' + suffix + '" && document.readyState === "complete"');
    }
    if (!loaded) throw Error("Demo could not load");
  }
  if (process.argv.includes("--lab")) {
    const {runLab} = await import("./check_lab.mjs");
    await runLab({send, evaluate, navigate});
    if (faults.length) throw Error(faults.join(" / "));
  } else await checkStudy();
  async function checkStudy() {
  for (const width of [320,390,768,1024,1440]) {
    await send("Emulation.setDeviceMetricsOverride", {width,height:900,deviceScaleFactor:1,mobile:false});
    await navigate("?screen=" + width);
    if (process.argv.includes("--screenshots") && [390,1440].includes(width)) {
      const region = await evaluate(`(() => {
        const rect = document.getElementById('evidence')?.getBoundingClientRect();
        return rect && {x:0,y:Math.floor(rect.top + scrollY - 10),width:innerWidth,
          height:Math.ceil(rect.height + 20),scale:1};
      })()`);
      if (region) {
        const {data} = await send("Page.captureScreenshot", {format:"png",captureBeyondViewport:true,clip:region});
        const name = width === 390 ? "mobile" : "desktop";
        await mkdir(new URL("../.cache/", import.meta.url), {recursive:true});
        await writeFile(new URL("../.cache/evidence-" + name + ".png", import.meta.url), Buffer.from(data,"base64"));
      }
    }
    if (await evaluate("(" + inspect.toString() + ")()") !== width) throw Error("Incorrect viewport");
    if (faults.length) throw Error(faults.join(" / "));
    console.log(width + "px passed");
  }
  {
    await evaluate("document.querySelector('input[name=loss]:checked').focus()");
    for (const type of ["keyDown", "keyUp"])
      await send("Input.dispatchKeyEvent", {type, key:"ArrowLeft", code:"ArrowLeft", windowsVirtualKeyCode:37});
    if (!await evaluate("document.querySelector('#loss-note').textContent.includes('0.020')"))
      throw Error("Keyboard navigation failed");
    await send("Network.setBlockedURLs", {urls:["http://*", "https://*", "*review-data.js"]});
    await navigate("?missing=review");
    if (!await evaluate("document.querySelector('#review-panel').hidden && !document.querySelector('#review-unavailable').hidden && !document.querySelector('#measured').hidden && !document.querySelector('#next').disabled"))
      throw Error("Expected historical chart and lab to remain usable without optional review data");
    await send("Network.setBlockedURLs", {urls:["http://*", "https://*", "*results.js"]});
    await navigate("?missing=original");
    if (!await evaluate("document.querySelector('#review-panel').hidden && !document.querySelector('#empty').hidden && document.querySelector('#measured').hidden && !document.querySelector('#next').disabled"))
      throw Error("Failed to withhold unpaired results when the main export is absent");
    if (faults.length) throw Error(faults.join(" / "));
    console.log("Keyboard and both missing-data checks passed");
  }
  }
} finally {
  if (browser.exitCode === null && browser.signalCode === null) {
    await request("Browser.close").catch(() => {});
    const timer = setTimeout(() => browser.kill("SIGKILL"), 3000);
    await closed;
    clearTimeout(timer);
  }
  await rm(directory, {recursive:true, force:true, maxRetries:3});
}
