// Runs label-audit (Python) in a background thread with Pyodide, so the page
// stays responsive while a large file is checked. Files never leave the browser.
importScripts("https://cdn.jsdelivr.net/pyodide/v0.27.2/full/pyodide.js");

const ready = (async () => {
  const py = await loadPyodide();
  const [zip, table, model] = await Promise.all([
    fetch("label_audit.zip").then((r) => {
      if (!r.ok) throw new Error(`label_audit.zip: HTTP ${r.status}`);
      return r.arrayBuffer();
    }),
    fetch("breakpoints_eucast.csv").then((r) => r.text()),
    fetch("public_model.json").then((r) => (r.ok ? r.text() : "")),
  ]);
  py.unpackArchive(zip, "zip", { extractDir: "/app" });
  py.FS.writeFile("/app/breakpoints_eucast.csv", table);
  if (model) py.FS.writeFile("/app/public_model.json", model);
  py.runPython("import sys\nsys.path.insert(0, '/app')\nimport bridge");
  return py;
})();

ready.then(
  () => postMessage({ id: 0, ready: true }),
  (err) => postMessage({ id: 0, error: `The checker could not load: ${err.message || err}` }),
);

function lastLine(err) {
  // A Python error arrives with its whole traceback; the last line says what went wrong.
  const text = String(err && err.message ? err.message : err).trim();
  const lines = text.split("\n").filter((l) => l.trim());
  const last = lines[lines.length - 1] || text;
  // "label_audit.records.RecordFileError: /work/x.csv:3: ..." reads as "x.csv:3: ..."
  return last.replace(/^[\w.]+(Error|Exception): /, "").replace(/\/work\//g, "");
}

self.onmessage = async (event) => {
  const { id, type } = event.data;
  try {
    const py = await ready;
    const bridge = py.pyimport("bridge");
    if (type === "analyse") {
      const { name, bytes, blankStandard, genotypes, userTable, names } = event.data;
      py.runPython(
        "import os, shutil\nshutil.rmtree('/work', ignore_errors=True)\nos.makedirs('/work/out')",
      );
      const safe = name.replace(/[^A-Za-z0-9._-]/g, "_") || "upload.csv";
      const input = `/work/${safe}`;
      py.FS.writeFile(input, new Uint8Array(bytes));
      let geno = null;
      if (genotypes) {
        geno = "/work/genotypes_input.txt";
        py.FS.writeFile(geno, new Uint8Array(genotypes));
      }
      let table = null;
      if (userTable) {
        table = "/work/user_breakpoints.csv";
        py.FS.writeFile(table, new Uint8Array(userTable));
      }
      const json = bridge.analyse(input, "/app/breakpoints_eucast.csv", "/work/out", blankStandard,
        "/app/public_model.json", geno, table, names || "{}");
      postMessage({ id, json });
    } else if (type === "explain") {
      postMessage({ id, json: bridge.explain(event.data.recordId) });
    } else if (type === "harmonize") {
      postMessage({ id, json: bridge.harmonize(event.data.version, event.data.others) });
    } else if (type === "stress") {
      postMessage({ id, json: bridge.stress_test(event.data.rate, event.data.seed) });
    } else if (type === "file") {
      const data = py.FS.readFile(`/work/out/${event.data.name}`);
      postMessage({ id, data }, [data.buffer]);
    }
  } catch (err) {
    postMessage({ id, error: lastLine(err) });
  }
};
