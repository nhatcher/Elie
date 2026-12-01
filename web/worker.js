// LiE Notebooks worker: runs the WebAssembly LiE/Rhai engine off the main
// thread, so long computations never freeze the page and can be stopped by
// terminating the worker.
import init, { Session, functions, examples, version } from './pkg/elie_wasm.js';

let session = null;

async function start() {
  try {
    await init();
    session = new Session();
    postMessage({
      type: 'ready',
      functions: JSON.parse(functions()),
      examples: JSON.parse(examples()),
      version: version(),
    });
  } catch (e) {
    postMessage({ type: 'fatal', error: String(e && e.message ? e.message : e) });
  }
}

onmessage = (ev) => {
  const msg = ev.data;
  if (!session) return;
  if (msg.type === 'eval') {
    const t0 = performance.now();
    let result;
    try {
      result = JSON.parse(session.eval(msg.code));
    } catch (e) {
      result = { ok: false, output: [], error: 'Internal error: ' + String(e && e.message ? e.message : e) };
    }
    result.ms = performance.now() - t0;
    postMessage({ type: 'result', id: msg.id, result });
  } else if (msg.type === 'rep_generator') {
    // One matrix of a displayed representation, fetched on demand.
    let data = null, error = null;
    try {
      data = JSON.parse(session.rep_generator(msg.rep, msg.name));
    } catch (e) {
      error = String(e && e.message ? e.message : e);
    }
    postMessage({ type: 'rep_generator', id: msg.id, data, error });
  } else if (msg.type === 'set_default') {
    let error = null;
    try {
      session.set_default_group(msg.group);
    } catch (e) {
      error = String(e && e.message ? e.message : e);
    }
    postMessage({ type: 'default', id: msg.id, group: session.default_group() ?? null, error });
  }
};

start();
