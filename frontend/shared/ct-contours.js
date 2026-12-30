'use strict';

// Read-only reconstruction of a coronal/sagittal outline in the viewer's physical
// coordinates. No resampled ROI is allocated or passed back to the study.
function reconstructedROI(roi, mask, normal, k, spacing) {
  const u = 1-normal, sx = spacing[u], sz = spacing[2];
  const column = k-roi.start[normal];
  if (column<0 || column>=roi.size[normal]) return null;
  const stride = [1,roi.size[0],roi.size[0]*roi.size[1]];

  function intersections(z) {
    const xs = [];
    if (roi.polygons) {
      // A half-open scan line counts a vertex once. Parity handles nested XOR
      // loops as well as the non-overlapping polygons checked at import.
      for (const ring of roi.polygons[z] || []) {
        let a = ring[ring.length-1];
        for (const b of ring) {
          if ((a[normal]>k) !== (b[normal]>k)) {
            const t = (k-a[normal])/(b[normal]-a[normal]);
            xs.push((a[u]+t*(b[u]-a[u])+.5)*sx);
          }
          a = b;
        }
      }
      xs.sort((a,b)=>a-b);
      // Coincident crossings at a tangent do not enclose a region.
      const unique = [];
      for (const x of xs) {
        if (unique.length && x-unique[unique.length-1]<1e-7) unique.pop();
        else unique.push(x);
      }
      return unique;
    }
    // Imported cases can have just a stored mask. Locate transitions half way
    // between voxel centres, including both edges of the cropped array.
    let offset = (z-roi.start[2])*stride[2] + column*stride[normal], inside = 0;
    for (let i=0; i<=roi.size[u]; i++,offset+=stride[u]) {
      const current = i<roi.size[u] ? mask[offset] : 0;
      if (current!==inside) xs.push((roi.start[u]+i)*sx);
      inside = current;
    }
    return xs;
  }

  // Pair the ends of each interval where two neighbouring rows differ. A pair
  // on one row is a cap or a gap. A pair on opposite rows is a through edge.
  // Ends precede starts at ties so corner-only contact never joins two islands.
  const nodes = [];
  let lower = [];
  const end = roi.start[2]+roi.size[2];
  for (let z=roi.start[2]; z<=end; z++) {
    const upper = z===end ? [] : intersections(z).map((x,i)=>({
      x, z, right:i%2, lo:null, hi:null, drawn:false
    }));
    const edges = lower.concat(upper).sort((a,b)=>a.x-b.x || b.right-a.right);
    for (let i=0; i<edges.length; i+=2) {
      const a = edges[i], b = edges[i+1];
      a[a.z===z?'lo':'hi'] = b;
      b[b.z===z?'lo':'hi'] = a;
    }
    for (const node of upper) nodes.push(node);
    lower = upper;
  }
  if (!nodes.length) return null;

  // Monotone cubic Hermite tangents in mm per slice. These pass through every
  // measured crossing and cannot overshoot either end of an oblique segment.
  function tangent(p) {
    const before = p.x-p.lo.x, after = p.hi.x-p.x;
    if (before*after<=0 || p.lo.z===p.hi.z) return 0;
    // Keep a taper's inward slope at its tip, but never extend it outwards.
    if (p.lo.z===p.z) return after;
    if (p.hi.z===p.z) return before;
    return 2*before*after/(before+after);
  }
  const path = new Path2D();
  for (const start of nodes) {
    if (start.drawn) continue;
    let p = start, side = 'hi';
    path.moveTo(p.x,(p.z+.5)*sz);
    do {
      const q = p[side], y = (p.z+.5)*sz;
      const direction = side==='hi' ? 1 : -1;
      if (p.z===q.z) {
        // Round an end within half the slice interval; never fill a missing row.
        const width = q.x-p.x, mid = (p.x+q.x)/2, bend = width*.24;
        const a = tangent(p), b = tangent(q);
        const rate = Math.max(Math.abs(a),Math.abs(b));
        const depth = direction*(rate ? Math.min(.5,.35*Math.abs(width)/rate) : .5);
        const reach = .60*depth, peak = y+depth*sz;
        path.bezierCurveTo(p.x+reach*a,y+reach*sz, p.x+bend,peak, mid,peak);
        path.bezierCurveTo(q.x-bend,peak, q.x+reach*b,y+reach*sz, q.x,y);
        side = side==='hi' ? 'lo' : 'hi';
      } else {
        const step = direction/3;
        path.bezierCurveTo(p.x+step*tangent(p),y+step*sz,
                           q.x-step*tangent(q),y+2*step*sz, q.x,(q.z+.5)*sz);
      }
      p.drawn = true;
      p = q;
    } while (p!==start);
    path.closePath();
  }
  return path;
}
