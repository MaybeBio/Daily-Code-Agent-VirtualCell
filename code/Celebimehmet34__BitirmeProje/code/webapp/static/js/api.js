// Thin wrappers around the backend REST API.

async function request(method, url, body) {
  const opts = { method, headers: {} };
  if (body !== undefined) {
    opts.headers["Content-Type"] = "application/json";
    opts.body = JSON.stringify(body);
  }
  const res = await fetch(url, opts);
  let data = null;
  try { data = await res.json(); } catch { /* empty body */ }
  if (!res.ok) {
    const detail = data && data.detail ? (typeof data.detail === "string" ? data.detail : JSON.stringify(data.detail)) : res.statusText;
    throw new Error(detail);
  }
  return data;
}

export const api = {
  system: () => request("GET", "/api/system"),
  datasets: () => request("GET", "/api/datasets"),
  dataset: (id) => request("GET", `/api/datasets/${id}`),
  deleteDataset: (id) => request("DELETE", `/api/datasets/${id}`),
  addBuiltin: (key) => request("POST", `/api/datasets/builtin/${key}`),
  prepare: (id, config) => request("POST", `/api/datasets/${id}/prepare`, config),
  runModel: (id, key) => request("POST", `/api/datasets/${id}/models/${key}/run`),
  deleteRep: (id, name) => request("DELETE", `/api/datasets/${id}/representations?name=${encodeURIComponent(name)}`),
  analysis: (id, kind, params) => request("POST", `/api/datasets/${id}/analyses/${kind}`, params),
  results: (id, analysis) => request("GET", `/api/datasets/${id}/results${analysis ? `?analysis=${analysis}` : ""}`),
  result: (id, rid) => request("GET", `/api/datasets/${id}/results/${rid}`),
  deleteResult: (id, rid) => request("DELETE", `/api/datasets/${id}/results/${rid}`),
  job: (jid, from = 0) => request("GET", `/api/jobs/${jid}?log_from=${from}`),
  jobs: (dsId) => request("GET", `/api/jobs${dsId ? `?dataset_id=${dsId}` : ""}`),
  cancelJob: (jid) => request("POST", `/api/jobs/${jid}/cancel`),
  sigMeta: (dsId) => request("GET", `/api/significance/meta${dsId ? `?dataset_id=${encodeURIComponent(dsId)}` : ""}`),
  sigFriedman: (q) => request("GET", `/api/significance/friedman?${new URLSearchParams(q).toString()}`),
  sigMcNemar: (q) => request("GET", `/api/significance/mcnemar?${new URLSearchParams(q).toString()}`),
  fusionSuggestions: (dsId) => request("GET", `/api/datasets/${encodeURIComponent(dsId)}/fusion-suggestions`),
  harmonyBuiltins: () => request("GET", "/api/harmony/builtin"),
  harmonyBuiltin: (key) => request("GET", `/api/harmony/builtin/${encodeURIComponent(key)}`),
  ftSummary: () => request("GET", "/api/finetuning/summary"),
  ftDataset: (key) => request("GET", `/api/finetuning/${encodeURIComponent(key)}`),

  // Multipart upload with progress callback (fetch has no upload progress).
  upload(url, formData, onProgress) {
    return new Promise((resolve, reject) => {
      const xhr = new XMLHttpRequest();
      xhr.open("POST", url);
      xhr.upload.onprogress = (e) => { if (e.lengthComputable && onProgress) onProgress(e.loaded / e.total); };
      xhr.onload = () => {
        let data = null;
        try { data = JSON.parse(xhr.responseText); } catch { /* ignore */ }
        if (xhr.status >= 200 && xhr.status < 300) resolve(data);
        else reject(new Error((data && data.detail) || xhr.statusText || "Yükleme başarısız"));
      };
      xhr.onerror = () => reject(new Error("Ağ hatası"));
      xhr.send(formData);
    });
  },
};

// Poll a job until it finishes; onUpdate receives the job object with all logs so far.
export function watchJob(jobId, onUpdate) {
  let logs = [];
  let stopped = false;
  const promise = new Promise((resolve, reject) => {
    const tick = async () => {
      if (stopped) return;
      try {
        const j = await api.job(jobId, logs.length);
        logs = logs.concat(j.logs);
        j.logs = logs;
        onUpdate && onUpdate(j);
        if (["done", "error", "cancelled"].includes(j.status)) {
          if (j.status === "done") resolve(j); else reject(Object.assign(new Error(j.error || "İş iptal edildi"), { job: j }));
          return;
        }
      } catch (e) {
        // transient network errors: keep polling
      }
      setTimeout(tick, 900);
    };
    tick();
  });
  promise.stop = () => { stopped = true; };
  return promise;
}
