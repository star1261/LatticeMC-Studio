'use strict';
// The home screen can select a saved snapshot, never start a job. All state
// comes from this poll. No URL, browser cache, or previously viewed case can
// authorize a resume. The backend still validates every checkpoint on submit.
(() => {
  const validId = id => typeof id === 'string' && /^\d{8}-\d{6}-[a-f0-9]{8}$/.test(id);
  const history = state => Array.isArray(state?.history) ? state.history : [];
  const busy = state => Boolean(state.running || state.experiment || state.linac ||
    state.influence || state.picker?.state === 'open');

  // Compare the full request, including point order, beam, seed and scoring.
  // Python and JS need not emit object properties in the same order.
  function equal(a, b) {
    if (a === b) return true;
    if (!a || !b || typeof a !== 'object' || typeof b !== 'object' ||
        Array.isArray(a) !== Array.isArray(b)) return false;
    const keys = Object.keys(a);
    return keys.length === Object.keys(b).length &&
      keys.every(k => Object.hasOwn(b,k) && equal(a[k],b[k]));
  }

  function sameRequest(a,b) {
    return Boolean(a && b && typeof a === 'object' && typeof b === 'object' &&
      !Array.isArray(a) && !Array.isArray(b) && equal(a,b));
  }

  function compatible(state, cfg) {
    if (!Array.isArray(cfg?.points) || !cfg.points.length ||
        !Number.isSafeInteger(cfg.packets) || cfg.packets <= 0) return false;
    if (cfg.phantom !== 'case')
      return (cfg.phantom === 'water' || cfg.phantom === 'layers') && !cfg.case_id && !cfg.plan;
    const ct = Array.isArray(state.cases) && state.cases.find(c => c?.id === cfg.case_id);
    if (!ct || ct.read_only) return false;
    if (!cfg.plan)
      return !cfg.plan_sha256 && equal(ct.points,cfg.points) && equal(ct.point_targets ?? null,cfg.point_targets ?? null);
    const p = cfg.plan;
    return Boolean(cfg.scoring && cfg.plan_sha256 && ct.digest && p.case_id === ct.id &&
      p.case_sha256 === ct.digest && Array.isArray(p.spheres) && p.spheres.length === cfg.points.length &&
      p.spheres.every((ball,i) => ball && ball.target === cfg.point_targets?.[i] && equal(ball.center_mm,cfg.points[i])));
  }

  function resumableRecord(state, job) {
    return validId(job?.id) && ['paused','cancelled','error'].includes(job.state) &&
      job.resumable === true && !job.experiment && !!state.version && job.version === state.version &&
      (job.config?.long_run === true || !!job.config?.scoring || job.config?.packets > 8000);
  }

  function paused(state, job) {
    return job?.state === 'paused' && resumableRecord(state,job);
  }

  // Resolve the original selection against the latest poll at confirmation.
  // History can recover failed/cancelled work; startup only suggests a pause.
  function resumeCandidate(state, job) {
    if (!state || busy(state) || state.environment?.state !== 'ready' ||
        !resumableRecord(state,job)) return null;
    const current = history(state).find(entry => entry?.id === job.id);
    return resumableRecord(state,current) && current.state === job.state &&
      sameRequest(current.config,job.config) && compatible(state,current.config) ? current : null;
  }

  function completed(job) {
    return job.state === 'complete' && job.config?.phantom === 'case' &&
      job.report === 'results/' + job.id + '/report.html';
  }

  // Also used for explicit task links on back/forward navigation. Never look
  // up a neighbouring case or a different task when the link cannot resolve.
  function initial(state, hash = '') {
    const fallback = {kind:'default',config:state.defaults,job:null};
    const selected = (kind,job) => ({kind,job,config:job.config});
    const running = state.running;
    if (running?.state === 'running' && running.config) return selected('running',running);
    const jobs = history(state);
    if (hash && hash !== '#') {
      const evaluation = /^#evaluate\/([^/]+)(?:\/\d{1,5}-\d{1,5}-\d{1,5})?$/.exec(hash);
      const ref = evaluation?.[1] ?? /^#view=([^&]+)$/.exec(hash)?.[1];
      const job = validId(ref) && jobs.find(j => j?.id === ref &&
        (!evaluation || (completed(j) && j.config?.scoring)));
      return job && compatible(state,job.config) ? selected('view',job) : fallback;
    }
    if (busy(state)) return fallback;
    const resume = jobs.find(j => paused(state,j) && compatible(state,j.config));
    if (resume) return selected('paused',resume);
    const recent = jobs.find(j => validId(j?.id) && completed(j) && !j.experiment && compatible(state,j.config));
    return recent ? selected('recent',recent) : fallback;
  }

  const compact = n => n >= 1e8 ? Number((n/1e8).toFixed(3))+' 亿' :
    n >= 1e4 ? Number((n/1e4).toFixed(2))+' 万' : String(n);
  // One formatter for the live banner, footer and restored checkpoints.
  // Rounding must never turn a partial segment into a displayed 100%.
  function progressText(percent) {
    if(!Number.isFinite(percent)||percent<0||percent>100)return '—';
    if(percent>0&&percent<.01)return '<0.01%';
    if(percent<100&&percent>=99.995)return '>99.99%';
    return Number(percent.toFixed(2))+'%';
  }
  function savedProgress(job) {
    const cfg = job.config, live = job.live;
    // Same packet size as settings.photons_per_packet. Never read job.progress
    // here: paused tasks can have a zero phase marker and millions of photons.
    const count = cfg.points.length;
    const perPacket = 24 * count * Math.ceil(400/count);
    const total = cfg.packets * perPacket;
    const photons = live?.photons ?? (live?.packets * perPacket);
    if (!Number.isSafeInteger(total) || !Number.isSafeInteger(photons) || photons < 0 ||
        photons > total || (live?.packets != null && photons !== live.packets * perPacket)) return null;
    const percent = 100 * photons/total;
    const pct = progressText(percent);
    const prefix = cfg.engine === 'pair' ? '每端' : '';
    const limit = cfg.adaptive ? '上限 ' : '';
    const label = pct+' · '+prefix+'已完成 '+compact(photons)+' / '+limit+compact(total)+'光子';
    const detail = prefix+'已完成 '+photons.toLocaleString('zh-CN')+' / '+limit+total.toLocaleString('zh-CN')+' 个入射光子';
    return {percent,photons,total,label,detail};
  }

  // Pure projection for each refresh and again on click. Matching by case id
  // alone would let edits to today's plan silently continue yesterday's run.
  // A history/deep-link selection owns one checkpoint, even if another run
  // has exactly the same parameters. Never fall back to another run on expiry.
  function summary(state, draft, preferredPausedId = null, expectedState = null) {
    const out = {paused:null,result:null,progress:null,canResume:false};
    if (!state || !compatible(state,draft)) return out;
    for (const job of history(state)) {
      if (!validId(job?.id) || job.experiment || !job.config) continue;
      const resume = !out.paused && (!expectedState || expectedState===job.state) &&
        (preferredPausedId === null ? paused(state,job) :
        job.id === preferredPausedId && resumableRecord(state,job));
      const result = !out.result && completed(job);
      if (!(resume || result) || job.config.case_id !== draft.case_id ||
          job.config.plan_sha256 !== draft.plan_sha256 || !sameRequest(job.config,draft)) continue;
      if (resume) {
        out.paused = job;
        out.progress = savedProgress(job);
        out.canResume = !busy(state) && state.environment?.state === 'ready';
      }
      if (result) out.result = job;
      if (out.paused && out.result) break;
    }
    return out;
  }

  const api = Object.freeze({initial,summary,sameRequest,resumeCandidate,progressText});
  if (typeof module === 'object' && module.exports) module.exports = api;
  else window.LatticeSession = api;
})();
