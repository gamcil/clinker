import { inspectInputFiles, isSupportedInputFile, isGenBankFile } from "./input-files.mjs";
import { inputTreeClusters } from "./viewer/tree.mjs";
import { parseTwoColumnCsv } from "./delimited.mjs";
import { Workflow } from "./workflow.mjs";

export function mountRunInputs(container, { onChange, onInputsChanged, onError, onOpenProject }) {
  const document = container.ownerDocument;
  const filesInput = container.querySelector("#files");
  const fileDropZone = container.querySelector("#file-drop-zone");
  const fileDropAction = fileDropZone.querySelector(".file-drop-action");
  const fileInputStatus = container.querySelector("#file-input-status");
  const fileInputStatusSummary = container.querySelector("#file-input-status-summary");
  const fileInputStatusList = container.querySelector("#file-input-status-list");
  const clearInputFilesButton = container.querySelector("#clear-input-files");
  const identityInput = container.querySelector("#identity");
  const prefilterInput = container.querySelector("#prefilter");
  const prefilterOptions = container.querySelector("#prefilter-options");
  const clusterSimilarInput = container.querySelector("#cluster-similar");
  const clusterIdentityInput = container.querySelector("#cluster-identity");
  const noAlignInput = container.querySelector("#no-align");
  const fileOrderInput = container.querySelector("#file-order");
  const kmerSizeInput = container.querySelector("#kmer-size");
  const minSharedKmersInput = container.querySelector("#min-shared-kmers");
  const separateRecordsInput = container.querySelector("#separate-records");
  const keepOriginInput = container.querySelector("#keep-origin");
  let trimControls = new WeakMap();
  const geneFunctionsInput = container.querySelector("#gene-functions");
  const colourMapInput = container.querySelector("#colour-map");
  const geneFunctionsSummary = container.querySelector("#gene-functions-summary");
  const colourMapSummary = container.querySelector("#colour-map-summary");
  let disabled = false;
  let inputsReady = false;
  let trimLoads = 0;
  let inputInspection = null;
  let inputInspectionPromise = Promise.resolve({ ready: false, rows: [] });
  const inputMetadata = new WeakMap();
  const selectedInputFiles = new Map();

  function syncPrefilterControls() {
    prefilterInput.disabled = noAlignInput.disabled || noAlignInput.checked;
    clusterSimilarInput.disabled = noAlignInput.disabled || noAlignInput.checked;
    clusterIdentityInput.disabled = clusterSimilarInput.disabled || !clusterSimilarInput.checked;
    fileOrderInput.disabled = noAlignInput.disabled || noAlignInput.checked;
    const prefilterDisabled = prefilterInput.disabled || !prefilterInput.checked;
    kmerSizeInput.disabled = prefilterDisabled;
    minSharedKmersInput.disabled = prefilterDisabled;
    prefilterOptions.hidden = prefilterDisabled;
  }

  async function readGroupDefinitions(workflow) {
    const functionFile = geneFunctionsInput.files[0];
    const colourFile = colourMapInput.files[0];
    if (!functionFile) {
      if (colourFile) throw new Error("Select a gene functions CSV before adding a colour map.");
      return [];
    }
    const functions = parseTwoColumnCsv(await workflow.readFile(functionFile, true), "Gene functions CSV");
    const colours = new Map(colourFile
      ? parseTwoColumnCsv(await workflow.readFile(colourFile, true), "Function colours CSV")
      : []);
    const grouped = new Map();
    for (const [gene, label] of functions) {
      if (!grouped.has(label)) grouped.set(label, []);
      grouped.get(label).push(gene);
    }
    return [...grouped].map(([label, genes]) => ({
      label,
      genes,
      colour: colours.get(label) || null,
    }));
  }

  function syncFilePicker() {
    const count = filesInput.files.length;
    fileDropZone.classList.toggle("has-files", count > 0);
    fileDropAction.textContent = count ? "Add files" : "Choose files";
  }

  function setSelectedInputFiles(files, { replace = false } = {}) {
    if (replace) selectedInputFiles.clear();
    for (const file of files) selectedInputFiles.set(file.name.toLocaleLowerCase(), file);
    const transfer = new DataTransfer();
    for (const file of selectedInputFiles.values()) transfer.items.add(file);
    filesInput.files = transfer.files;
  }

  function renderInputValidation(validation) {
    fileInputStatusList.replaceChildren();
    fileInputStatus.hidden = validation.rows.length === 0;
    if (validation.rows.length === 0) return;
    const errorCount = validation.rows.filter(row => !row.ready).length;
    const fileCount = filesInput.files.length;
    const countLabel = `${fileCount} input ${fileCount === 1 ? "file" : "files"}`;
    fileInputStatusSummary.textContent = errorCount === 0
      ? `${countLabel} ready`
      : `${errorCount} ${errorCount === 1 ? "problem" : "problems"} · ${countLabel}`;
    const orderedRows = [
      ...validation.rows.filter(row => !row.ready),
      ...validation.rows.filter(row => row.ready),
    ];
    const recordsByName = new Map((validation.filesWithRecords || []).map(entry => [entry.file.name, entry]));
    for (const [index, row] of orderedRows.entries()) {
      const item = document.createElement("li");
      item.dataset.state = row.ready ? "ready" : "error";
      const name = document.createElement("span");
      name.className = "file-input-name text-truncate";
      name.textContent = row.name;
      name.title = row.name;
      const state = document.createElement("span");
      state.className = "file-input-state";
      state.textContent = row.detail;
      const remove = document.createElement("button");
      remove.type = "button";
      remove.className = "app-button remove-input-file quiet-action compact-control";
      remove.textContent = "Remove";
      remove.setAttribute("aria-label", `Remove ${row.name}`);
      remove.disabled = disabled;
      remove.addEventListener("click", () => {
        for (const name of row.files || [row.name]) {
          const key = name.toLocaleLowerCase();
          trimControls.delete(selectedInputFiles.get(key));
          selectedInputFiles.delete(key);
        }
        setSelectedInputFiles([], { replace: false });
        handleFileSelection();
      });
      const description = document.createElement("span");
      description.className = "file-input-description app-note text-truncate";
      description.textContent = row.description || "";
      const label = document.createElement("div");
      label.className = "file-input-label";
      label.append(name, description);
      const actions = document.createElement("div");
      actions.className = "file-input-actions";
      const entry = recordsByName.get(row.name);
      if (row.ready && entry?.records.length) {
        let trim = trimControls.get(entry.file);
        if (!trim || trim.records !== entry.records) {
          trim = createTrimControls(entry.file, entry.records);
          trimControls.set(entry.file, trim);
        }
        trim.fields.id = `input-ranges-${index}`;
        trim.button.setAttribute("aria-controls", trim.fields.id);
        trim.button.disabled = trim.fields.disabled = disabled;
        actions.append(trim.button);
        item.append(trim.fields);
      } else if (row.ready && entry && isGenBankFile(entry.file)) {
        const button = document.createElement("button");
        button.type = "button";
        button.className = "app-button file-trim-toggle quiet-action compact-control";
        button.textContent = "Trim…";
        button.setAttribute("aria-label", `Trim ${entry.file.name}`);
        button.disabled = disabled;
        button.addEventListener("click", async () => {
          button.disabled = true;
          trimLoads += 1;
          onChange();
          const inspection = new Workflow();
          try {
            const result = await inspectInputFiles([entry.file], { readText: file => inspection.readFile(file, true), cache: inputMetadata });
            const records = result.filesWithRecords[0]?.records || [];
            if (!result.ready || !records.length) throw new Error(result.rows[0]?.reason || `Could not find records in ${entry.file.name}.`);
            if (!item.isConnected || selectedInputFiles.get(entry.file.name.toLocaleLowerCase()) !== entry.file) return;
            const trim = createTrimControls(entry.file, records);
            trimControls.set(entry.file, trim);
            trim.fields.id = `input-ranges-${index}`;
            trim.button.setAttribute("aria-controls", trim.fields.id);
            trim.button.disabled = trim.fields.disabled = disabled;
            button.replaceWith(trim.button);
            item.append(trim.fields);
            trim.button.click();
          } catch (error) { onError(error.message || String(error)); button.disabled = disabled; }
          finally { inspection.dispose(); trimLoads -= 1; onChange(); }
        });
        actions.append(button);
      }
      actions.append(remove);
      item.prepend(label, state, actions);
      if (row.reason) {
        const reason = document.createElement("span");
        reason.className = "file-input-reason";
        reason.textContent = row.reason;
        item.append(reason);
      }
      fileInputStatusList.append(item);
    }
  }

  function recordCoordinate(kind, value, minimum, maximum, description) {
    const wrapper = document.createElement("label");
    wrapper.className = "record-coordinate";
    const input = document.createElement("input");
    input.className = "app-field compact-control";
    input.type = "number";
    input.min = String(minimum);
    input.max = String(maximum);
    input.step = "1";
    input.defaultValue = String(value);
    input.dataset.rangeCoordinate = kind;
    input.setAttribute("aria-label", `${description}: ${kind === "start" ? "Start" : "End"} (bp)`);
    wrapper.append(input);
    return wrapper;
  }

  function createTrimControls(file, records) {
    const button = document.createElement("button");
    button.type = "button";
    button.className = "app-button file-trim-toggle quiet-action compact-control";
    button.textContent = "Trim…";
    button.setAttribute("aria-expanded", "false");
    const fields = document.createElement("fieldset");
    fields.className = "file-trim-fields";
    fields.hidden = true;
    fields.setAttribute("aria-label", `Trim ranges for ${file.name}`);
    for (const record of records) {
      const start = record.start ?? 1, end = record.end ?? record.length;
      const row = document.createElement("div");
      row.className = "file-trim-range";
      Object.assign(row.dataset, {
        recordRange: "", file: file.name, record: record.name,
        availableStart: String(start), availableEnd: String(end),
      });
      const name = document.createElement("span");
      name.className = "text-truncate";
      name.textContent = record.name;
      name.title = `${record.name} (${start.toLocaleString()}–${end.toLocaleString()} bp)`;
      const coordinates = document.createElement("div");
      coordinates.className = "file-trim-coordinates";
      const separator = document.createElement("span");
      separator.textContent = "–";
      separator.setAttribute("aria-hidden", "true");
      const unit = document.createElement("span");
      unit.className = "app-note";
      unit.textContent = "bp";
      const reset = document.createElement("button");
      reset.type = "button";
      reset.className = "app-button quiet-action compact-control";
      reset.textContent = "Reset";
      reset.setAttribute("aria-label", `Reset range for ${file.name}: ${record.name}`);
      reset.addEventListener("click", () => {
        for (const input of row.querySelectorAll("input")) input.value = input.defaultValue;
        sync();
        row.querySelector("input").focus();
      });
      coordinates.append(
        recordCoordinate("start", start, start, end, `${file.name}: ${record.name}`), separator,
        recordCoordinate("end", end, start, end, `${file.name}: ${record.name}`), unit, reset,
      );
      row.append(name, coordinates);
      fields.append(row);
    }
    function sync() {
      let changed = false;
      for (const row of fields.querySelectorAll("[data-record-range]")) {
        const trimmed = [...row.querySelectorAll("input")].some(input => input.value !== input.defaultValue);
        row.querySelector("button").disabled = !trimmed;
        changed ||= trimmed;
      }
      button.classList.toggle("is-trimmed", changed);
      button.title = changed ? "Edit trimmed sequence ranges" : "Trim sequence ranges";
      button.setAttribute("aria-label", `${changed ? "Edit trimmed ranges for" : "Trim"} ${file.name}`);
    }
    button.addEventListener("click", () => {
      fields.hidden = !fields.hidden;
      button.setAttribute("aria-expanded", String(!fields.hidden));
    });
    fields.addEventListener("input", sync);
    sync();
    return { records, button, fields };
  }

  function collectRecordRanges() {
    const selections = new Map();
    for (const row of fileInputStatusList.querySelectorAll("[data-record-range]")) {
      const availableStart = Number(row.dataset.availableStart);
      const availableEnd = Number(row.dataset.availableEnd);
      const start = Number(row.querySelector('[data-range-coordinate="start"]').value);
      const end = Number(row.querySelector('[data-range-coordinate="end"]').value);
      const description = `${row.dataset.file}: ${row.dataset.record}`;
      if (!Number.isSafeInteger(start) || !Number.isSafeInteger(end)
          || start < availableStart || end < start || end > availableEnd) {
        throw new Error(`${description} requires whole-number coordinates between ${availableStart.toLocaleString()} and ${availableEnd.toLocaleString()}.`);
      }
      const selection = { record: row.dataset.record, start: start - 1, end };
      if (!selections.has(selection.record)) selections.set(selection.record, []);
      selections.get(selection.record).push({
        range: selection,
        isFullRecord: selection.start === availableStart - 1 && selection.end === availableEnd,
      });
    }
    const ranges = [];
    for (const [record, instances] of selections) {
      if (instances.every(instance => instance.isFullRecord)) continue;
      if (instances.length > 1 && instances.some(instance => instance.isFullRecord)) {
        throw new Error(`Record ${record} occurs in multiple files; adjust every instance to the same range.`);
      }
      const [first, ...rest] = instances;
      if (rest.some(instance => instance.range.start !== first.range.start
          || instance.range.end !== first.range.end)) {
        throw new Error(`Record ${record} occurs in multiple files with different ranges.`);
      }
      ranges.push(first.range);
    }
    return ranges;
  }

  function syncAnnotationFiles() {
    const functionFile = geneFunctionsInput.files[0];
    const colourFile = colourMapInput.files[0];
    geneFunctionsSummary.textContent = functionFile?.name || "None selected";
    colourMapInput.disabled = geneFunctionsInput.disabled || !functionFile;
    colourMapSummary.textContent = colourFile?.name || (functionFile ? "None selected" : "Add functions first");
  }

  function handleFileSelection() {
    syncFilePicker();
    inputInspection?.dispose();
    const inspection = new Workflow();
    inputInspection = inspection;
    const files = [...filesInput.files];
    inputsReady = false;
    onChange();
    fileInputStatusList.replaceChildren();
    fileInputStatus.hidden = files.length === 0;
    if (files.length > 0) fileInputStatusSummary.textContent = "Checking selected inputs…";
    fileInputStatus.setAttribute("aria-busy", "true");
    inputInspectionPromise = inspectInputFiles(files, {
      readText: file => inspection.readFile(file, true),
      cache: inputMetadata,
      lazyGenbank: true,
    }).then(validation => {
      if (inspection.signal.aborted) return validation;
      inputsReady = validation.ready;
      renderInputValidation(validation);
      onChange();
      return validation;
    }).catch(error => {
      const validation = {
        ready: false,
        rows: [{
          name: "Selected inputs",
          detail: "Not ready",
          reason: error.message || String(error),
          ready: false,
        }],
      };
      if (!inspection.signal.aborted) {
        inputsReady = false;
        onChange();
        renderInputValidation(validation);
      }
      return validation;
    }).finally(() => {
      if (inputInspection === inspection) {
        inputInspection = null;
        fileInputStatus.removeAttribute("aria-busy");
      }
      inspection.dispose();
    });
    onInputsChanged();
  }

  prefilterInput.addEventListener("change", syncPrefilterControls);
  clusterSimilarInput.addEventListener("change", syncPrefilterControls);
  noAlignInput.addEventListener("change", syncPrefilterControls);
  separateRecordsInput.addEventListener("change", onInputsChanged);
  function selectFiles(files) {
    const projects = files.filter(file => file.name.toLowerCase().endsWith(".clinker"));
    if (projects.length) {
      setSelectedInputFiles([]);
      if (projects.length !== 1 || files.length !== 1) {
        onError("Choose one project or a set of input files.");
      } else {
        onOpenProject(projects[0]);
      }
      return;
    }
    setSelectedInputFiles(files);
    handleFileSelection();
  }
  filesInput.addEventListener("change", () => selectFiles([...filesInput.files]));
  clearInputFilesButton.addEventListener("click", clear);
  let fileDragDepth = 0;
  fileDropZone.addEventListener("dragenter", event => {
    if (filesInput.disabled || ![...event.dataTransfer.types].includes("Files")) return;
    event.preventDefault();
    fileDragDepth += 1;
    fileDropZone.classList.add("is-dragging");
  });
  fileDropZone.addEventListener("dragover", event => {
    if (filesInput.disabled || ![...event.dataTransfer.types].includes("Files")) return;
    event.preventDefault();
    event.dataTransfer.dropEffect = "copy";
  });
  fileDropZone.addEventListener("dragleave", () => {
    fileDragDepth = Math.max(0, fileDragDepth - 1);
    if (fileDragDepth === 0) fileDropZone.classList.remove("is-dragging");
  });
  fileDropZone.addEventListener("drop", event => {
    event.preventDefault();
    fileDragDepth = 0;
    fileDropZone.classList.remove("is-dragging");
    if (filesInput.disabled) return;
    const files = [...event.dataTransfer.files];
    const unsupported = files.filter(file => !isSupportedInputFile(file) && !file.name.toLowerCase().endsWith(".clinker"));
    if (files.length === 0) return;
    if (unsupported.length > 0) {
      onError(
        `Unsupported file${unsupported.length === 1 ? "" : "s"}: ${unsupported.map(file => file.name).join(", ")}. Choose GenBank, GFF3/GFF, or FASTA files.`,
      );
      return;
    }
    selectFiles(files);
  });
  geneFunctionsInput.addEventListener("change", syncAnnotationFiles);
  colourMapInput.addEventListener("change", syncAnnotationFiles);
  syncPrefilterControls();
  syncAnnotationFiles();

  function clear() {
    trimControls = new WeakMap();
    setSelectedInputFiles([], { replace: true });
    handleFileSelection();
  }

  function setFiles(files) {
    if (disabled) return { ok: false, error: "The file input is currently unavailable." };
    if (!Array.isArray(files) || files.length === 0 || files.some(file => !(file instanceof File))) {
      return { ok: false, error: "Send one or more browser File objects." };
    }
    const unsupported = files.filter(file => !isSupportedInputFile(file));
    if (unsupported.length) {
      return {
        ok: false,
        error: `Unsupported file${unsupported.length === 1 ? "" : "s"}: ${unsupported.map(file => file.name).join(", ")}. Choose GenBank, GFF3/GFF, or FASTA files.`,
      };
    }
    trimControls = new WeakMap();
    setSelectedInputFiles(files, { replace: true });
    handleFileSelection();
    return { ok: true };
  }

  function setDisabled(value) {
    disabled = value;
    for (const control of [filesInput, identityInput, noAlignInput, separateRecordsInput,
      keepOriginInput, geneFunctionsInput, clearInputFilesButton,
      container.querySelector("#run-tree-fields")]) control.disabled = disabled;
    fileInputStatusList.querySelectorAll(".file-input-actions button, fieldset").forEach(control => { control.disabled = disabled; });
    syncPrefilterControls();
    syncAnnotationFiles();
  }

  async function inspect() {
    let pending, validation;
    do {
      pending = inputInspectionPromise;
      validation = await pending;
    } while (pending !== inputInspectionPromise);
    return validation;
  }

  async function readOptions(workflow) {
    const identityCutoff = Number(identityInput.value) / 100;
    if (!identityInput.value.trim() || !Number.isFinite(identityCutoff) || identityCutoff < 0 || identityCutoff > 1) {
      throw new Error("Minimum protein identity must be a percentage between 0 and 100.");
    }
    const enabled = prefilterInput.checked && !noAlignInput.checked;
    const clusterSimilar = clusterSimilarInput.checked && !noAlignInput.checked;
    const clusterIdentity = Number(clusterIdentityInput.value);
    if (clusterSimilar && (!Number.isInteger(clusterIdentity) || clusterIdentity < 1 || clusterIdentity > 100)) {
      throw new Error("Clustering identity must be a whole percentage between 1 and 100.");
    }
    const kmerSize = Number(kmerSizeInput.value);
    const minSharedKmers = Number(minSharedKmersInput.value);
    if (enabled && (!Number.isInteger(kmerSize) || kmerSize < 1 || kmerSize > 8)) {
      throw new Error("k-mer size must be a whole number between 1 and 8.");
    }
    if (enabled && (!Number.isInteger(minSharedKmers) || minSharedKmers < 1)) {
      throw new Error("Minimum shared k-mers must be a positive whole number.");
    }
    const ranges = collectRecordRanges();
    if (ranges.length) {
      const validation = await inspectInputFiles([...filesInput.files], {
        readText: file => workflow.readFile(file, true), cache: inputMetadata,
      });
      if (!validation.ready) throw new Error("Could not inspect input files for trimmed ranges.");
      for (const range of ranges) {
        const occurrences = validation.filesWithRecords.flatMap(entry => entry.records).filter(record => record.name === range.record).length;
        const edited = [...fileInputStatusList.querySelectorAll('[data-record-range]')].filter(row => row.dataset.record === range.record).length;
        if (occurrences > edited) throw new Error(`Record ${range.record} occurs in multiple files; adjust every instance to the same range.`);
      }
    }
    const settings = {
      enabled, noAlign: noAlignInput.checked, clusterSimilar, clusterIdentity: clusterSimilar ? clusterIdentity : 95, kmerSize, minSharedKmers, identityCutoff,
      genbank: { ranges, asSeparateClusters: separateRecordsInput.checked, setOrigin: !keepOriginInput.checked },
    };
    const useFileOrder = settings.noAlign || fileOrderInput.checked;
    const groupDefinitions = await readGroupDefinitions(workflow);
    return { settings, useFileOrder, groupDefinitions };
  }

  return {
    get ready() { return inputsReady && trimLoads === 0; },
    get files() { return [...filesInput.files]; },
    setDisabled,
    inspect,
    readOptions,
    async treeInputs() {
      const validation = await inspectInputFiles([...filesInput.files], { cache: inputMetadata });
      return { ready: validation.ready, clusters: inputTreeClusters(validation.filesWithRecords || [], separateRecordsInput.checked) };
    },
    clear,
    setFiles,
    focus() { filesInput.focus(); },
  };
}
