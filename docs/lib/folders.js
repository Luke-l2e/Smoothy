// Reading project folders in the browser, shared by the result pages under docs/.
//
// A folder comes in one of three ways, each wrapped into the same small interface
// { name, dir(name), file(name), dirs(), files() } so that a page opens only the files it needs:
//   * the browser's folder dialog or a drop in Chromium: a FileSystemDirectoryHandle,
//   * a drop in other browsers: a FileSystemDirectoryEntry,
//   * the file field with webkitdirectory: a flat list of all files with their relative paths.
// dir and file give null for a missing entry; dirs gives the subfolders, files the names of the files.
const Folders = (() => {
  const byName = (a, b) => a.name < b.name ? -1 : a.name > b.name ? 1 : 0;

  function handleDir(h) {
    const list = async kind => { const out = []; for await (const c of h.values()) if (c.kind === kind) out.push(c); return out; };
    return {
      name: h.name,
      async dir(n) { try { return handleDir(await h.getDirectoryHandle(n)); } catch { return null; } },
      async file(n) { try { return await (await h.getFileHandle(n)).getFile(); } catch { return null; } },
      async dirs() { return (await list("directory")).map(handleDir); },
      async files() { return (await list("file")).map(c => c.name); },
    };
  }

  function entryDir(e) {
    const get = (fn, n) => new Promise(res => fn.call(e, n, {}, res, () => res(null)));
    const entries = async () => {
      const reader = e.createReader(), out = [];
      for (;;) { // readEntries returns the entries in batches until an empty one
        const batch = await new Promise((res, rej) => reader.readEntries(res, rej));
        if (!batch.length) return out;
        out.push(...batch);
      }
    };
    return {
      name: e.name,
      async dir(n) { const d = await get(e.getDirectory, n); return d ? entryDir(d) : null; },
      async file(n) { const f = await get(e.getFile, n); return f ? new Promise(res => f.file(res, () => res(null))) : null; },
      async dirs() { return (await entries()).filter(x => x.isDirectory).map(entryDir); },
      async files() { return (await entries()).filter(x => x.isFile).map(x => x.name); },
    };
  }

  function listDir(items) { // items: [{ path: "a/b/c.csv", file }]
    const node = name => ({ name, sub: new Map(), files: new Map() }), root = node("");
    for (const { path, file } of items) {
      const parts = path.split("/"); let d = root;
      for (const p of parts.slice(0, -1)) { if (!d.sub.has(p)) d.sub.set(p, node(p)); d = d.sub.get(p); }
      d.files.set(parts[parts.length - 1], file);
    }
    const wrap = d => ({
      name: d.name,
      async dir(n) { const s = d.sub.get(n); return s ? wrap(s) : null; },
      async file(n) { return d.files.get(n) || null; },
      async dirs() { return [...d.sub.values()].map(wrap); },
      async files() { return [...d.files.keys()]; },
    });
    // the paths start with the chosen folder
    return root.sub.size === 1 && !root.files.size ? wrap([...root.sub.values()][0]) : wrap(root);
  }

  // The projects in a chosen folder: the folder itself, its subfolders (data/projects) or the folders in
  // data/projects below it (data). isProject(dir) decides what counts as a project for the page.
  async function findProjects(root, isProject) {
    if (await isProject(root)) return [root];
    const found = async dir => { const out = []; for (const d of await dir.dirs()) if (await isProject(d)) out.push(d); return out; };
    let out = await found(root);
    if (!out.length) { const p = await root.dir("projects"); if (p) out = await found(p); }
    return out.sort(byName);
  }

  // Wires the "choose folder" button, the hidden <input type="file" webkitdirectory> it falls back to, and
  // dropping folders anywhere on the page. onRoots gets a promise of the chosen folders.
  function wire({ button, input, onRoots, pickerId }) {
    button.addEventListener("click", async () => {
      if (!window.showDirectoryPicker) { input.click(); return; }
      let h;
      try { h = await window.showDirectoryPicker({ id: pickerId, mode: "read" }); }
      catch (err) { if (err.name !== "AbortError") onRoots(Promise.reject(err)); return; }
      onRoots(Promise.resolve([handleDir(h)]));
    });
    input.addEventListener("change", () => {
      const files = [...input.files];
      input.value = "";
      if (files.length) onRoots(Promise.resolve([listDir(files.map(f => ({ path: f.webkitRelativePath || f.name, file: f })))]));
    });
    // The handles must be asked for while the drop event runs, before anything is awaited.
    const hasFiles = e => [...e.dataTransfer.types].includes("Files");
    document.addEventListener("dragover", e => { if (hasFiles(e)) { e.preventDefault(); document.body.classList.add("dropping"); } });
    document.addEventListener("dragleave", e => { if (!e.relatedTarget) document.body.classList.remove("dropping"); });
    document.addEventListener("drop", e => {
      if (!hasFiles(e)) return;
      e.preventDefault();
      document.body.classList.remove("dropping");
      const roots = [...e.dataTransfer.items].filter(i => i.kind === "file").map(i => {
        if (i.getAsFileSystemHandle) return i.getAsFileSystemHandle().then(h => h && h.kind === "directory" ? handleDir(h) : null, () => null);
        const entry = i.webkitGetAsEntry && i.webkitGetAsEntry();
        return Promise.resolve(entry && entry.isDirectory ? entryDir(entry) : null);
      });
      onRoots(Promise.all(roots));
    });
  }

  // Semicolon-separated tables as the pipeline writes them: rows of fields, or one object per row keyed by the header.
  const rows = text => text.split(/\r?\n/).filter(l => l.length).map(l => l.split(";"));
  const dicts = text => { const [head, ...rest] = rows(text); return rest.map(r => Object.fromEntries(head.map((k, i) => [k, r[i]]))); };

  // Calls onLine for each non-empty line of a file without holding its whole text, for files of hundreds of MB
  // (the FT tree of a viral DB). onProgress(bytes read, size) follows each chunk. Every 50 ms it gives the
  // browser a turn, so that the page stays usable and can show the progress.
  async function eachLine(file, onLine, onProgress) {
    const reader = file.stream().getReader(), dec = new TextDecoder();
    let rest = "", read = 0, pause = performance.now() + 50;
    for (;;) {
      const { value, done } = await reader.read();
      const text = rest + (done ? dec.decode() : dec.decode(value, { stream: true }));
      const lines = text.split(/\r?\n/);
      rest = done ? "" : lines.pop();
      for (const l of lines) if (l) onLine(l);
      if (done) return;
      read += value.length;
      if (onProgress) onProgress(read, file.size);
      if (performance.now() > pause) { await new Promise(r => setTimeout(r)); pause = performance.now() + 50; }
    }
  }

  return { handleDir, entryDir, listDir, findProjects, wire, rows, dicts, eachLine, byName };
})();
