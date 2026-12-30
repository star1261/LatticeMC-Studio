// Shared by the two new-task forms. Saved jobs and batch specifications are
// replayed by id and never go through this policy.
(() => {
  'use strict';
  function fixedStudy(caps, cfg) {
    const size=caps?.segment_packets??100;
    return cfg?.phantom==='case' && cfg.engine==='gpu' && cfg.adaptive===false &&
      !!cfg.scoring && (cfg.scoring.segment_packets??size)===size;
  }
  function residentStudy(caps,cfg){
    if(fixedStudy(caps,cfg))return true;
    const s=cfg?.scoring, size=caps?.segment_packets??100;
    return cfg?.phantom==='case' && cfg.engine==='gpu' && cfg.adaptive===true &&
      s?.precision==='regional-v1' && size===100 && (s.segment_packets??size)===size &&
      ['standard','full'].includes(s.storage??'standard');
  }
  function supports(caps, mode) {
    return Array.isArray(caps?.fixed_gpu) && caps.fixed_gpu.includes(mode) &&
      !!caps.labels && Object.hasOwn(caps.labels,mode);
  }
  function autoFlight(caps, cfg) {
    if (residentStudy(caps,cfg)) {
      if (supports(caps,'grouped')) return 'grouped';
      if (supports(caps,'hybrid')) return 'hybrid';
    }
    return 'standard';
  }
  function resolve(caps,cfg,original=null) {
    if (cfg.phantom!=='case'||cfg.engine!=='gpu') return 'standard';
    if (original==='standard') return original;
    if (original==='woodcock'&&caps?.labels && Object.hasOwn(caps.labels,original)) return original;
    if (original && residentStudy(caps,cfg) && supports(caps,original)) return original;
    return autoFlight(caps,cfg);
  }
  window.LatticeCompute=Object.freeze({fixedStudy,residentStudy,autoFlight,resolve});
})();
