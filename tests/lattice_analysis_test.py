"""Small synthetic archives. No patient data, transport, GPU or original CT needed."""
from __future__ import annotations

import csv
import hashlib
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
import zipfile

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import lattice_analysis as la
import lattice_analysis_archive as aa
import lattice_analysis_stats as stats
import paired
import settings as st
import study_job as sj
import study_measure

PORTIONS = np.array([10, 8, 7, 5, 4, 3, 1, 2, 6, 8, 12], dtype="f8")
GRID = dict(shape=[11, 1, 1], spacing_mm=[1., 1., 1.],
            bounds_rel_mm=[[-.5, 10.5], [-.5, .5], [-.5, .5]], geometry_sha256="a"*64)


def write_fixture(job, arm="gpu", *, storage="full", missing=False, packets=200, single=False,
                  source_offset=0, seed=1, curve=PORTIONS, partial=False):
    """Write a deterministic tiny task with two blocks per seed and an off-centre minimum."""
    job = Path(job)
    (job/arm).mkdir(parents=True)
    points = [[0., 0., 0.], [10., 0., 0.]]
    cfg = dict(points=points, packets=packets, engine=arm, seed=seed, adaptive=False,
               scoring=dict(storage=storage, grid=dict(spacing_mm="native")))
    state = "partial" if partial else "full"
    locations = [dict(index=0, role="target_union", state=state, label="private-CT", coverage=.6 if partial else 1.,
                      volume={arm: dict(dvh=np.linspace(20., 0., 101).tolist())})]
    for i, (a,b,c) in enumerate(((1,None,0.), (2,None,10.), (1,2,5.)), 1):
        locations.append(dict(index=i, role="site", a=a, b=b, center=[c,0.,0.], owner=0,
                              kind="core" if b is None else "midpoint", state="full", rmax_mm=2.,
                              grams=1., mutual=b is not None,
                              stats={arm: dict(mean=float(curve[int(c)]), rse=.1)}))
    if single:
        points.pop()
        del locations[2:]
    saved = np.arange(11, dtype="<i4")
    if storage == "compact":
        saved = saved[:0]
    if storage == "standard":
        if missing:
            saved = np.delete(saved, 3)
        saved.tofile(job/sj.INDEX)
    n = packets//paired.SIZE
    photons = packets*st.photons_per_packet(points)
    scale = study_measure.factor(cfg)
    rows = np.tile(curve, (n,1))/scale
    # Anti-correlated half-segments prove the reanalysis clusters both blocks.
    rows[0,6] *= .1
    rows[1,6] *= 1.9
    energy = np.zeros(11)
    for row in rows:
        energy += row
    (energy*(scale/n)).astype("<f4").tofile(job/(arm+".f32"))
    np.ones(11, dtype="<f8").tofile(job/sj.MASS)
    means = [0., curve[0], curve[-1], curve[5]][:len(locations)]
    np.tile(np.array(means)/scale,(n,1)).tofile(job/arm/sj.SIGNALS)
    if len(saved):
        rows[:,saved].tofile(job/arm/sj.BLOCKS)
    entries = []
    with zipfile.ZipFile(job/arm/sj.PROOF, "x") as z:
        for i, count in enumerate(st.segment_plan(cfg)):
            value = paired.INITIAL
            hashes = ["packet,source_hash"]
            for j in range(1,count+1):
                h = 1000*i + j + source_offset
                value = ((value^h)*paired.PRIME)&paired.MASK
                hashes.append(f"{j},{h}")
            buf = io.BytesIO()
            with zipfile.ZipFile(buf, "w") as proof:
                proof.writestr("packet-hashes.csv", "\n".join(hashes)+"\n")
            z.writestr(f"{i:06d}.zip", buf.getvalue())
            entries.append(dict(proof_sha256=hashlib.sha256(buf.getvalue()).hexdigest(),
                                source=str(value), photons=count*st.photons_per_packet(points),
                                incident_kev=count*30, seed=st.segment_config(cfg,i)["seed"],
                                inside=[10.]*(count//50), outside=[0.]*(count//50)))
    counts = dict(blocks=n, photons=photons, packets=packets)
    m = dict(schema=sj.SCHEMA, version=st.VERSION, config=cfg, locations=locations, grid=GRID,
             block_packets=50, order="xyz-z-fastest-little-endian", units="µGy / 10⁶ incident photons",
             storage=storage, cost=dict(stored_cells=len(saved)), status=dict(**counts, segments=len(entries)))
    st.write(job/"request.json", cfg)
    version = dict(version=st.VERSION, case_digest="b"*64, geometry_sha256=GRID["geometry_sha256"],
                   input_digest=st.sha(job/"request.json"))
    st.write(job/"version.json", version)
    dose = st.sha(job/(arm+".f32"))
    ledger = dict(dose=dose, entries=entries, schema=sj.SCHEMA,
                  signature=aa._signature(m, version["case_digest"]),
                  files={p.name: st.sha(p) for p in (job/arm).iterdir()})
    st.write(job/arm/sj.LEDGER, ledger)
    m["devices"] = {arm: dict(**counts, dose_sha256=dose, ledger_sha256=st.sha(job/arm/sj.LEDGER))}
    st.write(job/"measurement.json", m)
    files = {p.relative_to(job).as_posix(): st.sha(p) for p in job.rglob("*") if p.is_file()}
    st.write(job/"checksums.json", dict(schema=1, id=job.name, files=files))
    return job


class ArchiveTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def fixture(self, name="sample", **opts):
        return write_fixture(self.root/name, **opts)

    def test_matched_seed_clusters_plateau_and_reference(self):
        job, cpu = self.fixture(), self.fixture("cpu",arm="cpu")
        result = la.analyze(job, reference=cpu, draws=100)
        p = result["pairs"][0]
        self.assertEqual(p["direction"],"X")
        self.assertEqual(p["difference"],dict(pct=0.,interval_pct=[0.,0.]))
        a = p["arms"]["gpu"]
        self.assertEqual((a["valley_mm"],a["valley_offset_mm"],a["pvdr"]),(6.,1.,11.))
        self.assertEqual(a["mid"],3.)
        self.assertEqual(a["intervals"]["valley_repeat"],1.)
        np.testing.assert_allclose(a["intervals"]["pvdr"],[11.,11.])
        self.assertEqual(result["volumes"]["gpu"][0]["vdr"],9.)
        self.assertEqual(result["cores"][0]["hottest"],2)
        self.assertEqual(result["cores"][0]["coolest"],1)
        self.assertEqual(result["sources"]["cpu"]["segments"],2)
        self.assertEqual(result["sources"]["cpu"]["blocks"],4)
        plateau = la.analyze(self.fixture("flat",curve=np.ones(11)), draws=100)["pairs"][0]["arms"]["gpu"]
        self.assertIsNone(plateau["dip_width_mm"])
        self.assertEqual(plateau["valley_mm"],5.)
        self.assertEqual(plateau["intervals"]["valley_repeat"],1.)

    def test_partial_missing_or_single_segments_are_explicit(self):
        for i, (why,opts) in enumerate([
            ("no_blocks",dict(storage="compact")),("missing_voxels",dict(storage="standard",missing=True)),
            ("too_few_seeds",dict(packets=100))
        ]):
            with self.subTest(why):
                result=la.analyze(self.fixture(str(i),partial=True,**opts),draws=100)
                a = result["pairs"][0]["arms"]["gpu"]
                self.assertIsNone(a["intervals"])
                self.assertEqual(a["uncertainty"],why)
                self.assertEqual(a["pvdr"],11.)
                self.assertIsNone(result["volumes"]["gpu"][0]["vdr"])
                self.assertIsNone(result["directions"][0]["arms"]["gpu"]["median_interval"])

    def test_unequal_final_segment_uses_the_photon_denominator(self):
        # Two segments with two and three blocks at energy means 1 and 9.
        # When drawn once each the correct result is 29/5, not (1+9)/2.
        weights = stats.Draws(2, 100, 23, parts=(2, 3))
        values = np.vstack(list(weights.means(np.array([[2.], [27.]]))))
        np.testing.assert_allclose(np.unique(values), [1., 29./5, 9.])
        job, cpu = self.fixture(packets=250), self.fixture("cpu",arm="cpu",packets=250)
        result = la.analyze(job, reference=cpu, draws=100)
        self.assertTrue(result["resampling"]["varying_counts"])
        self.assertEqual(result["sources"]["gpu"]["packets_by_segment"],[100,150])
        self.assertEqual(result["pairs"][0]["difference"]["interval_pct"],[0.,0.])
        self.assertEqual(result["pairs"][0]["arms"]["gpu"]["intervals"]["pvdr"],[11.,11.])

    def test_zero_valley(self):
        c=PORTIONS.copy()
        c[6]=0.
        result=la.analyze(self.fixture(curve=c),draws=100)
        a=result["pairs"][0]["arms"]["gpu"]
        self.assertIsNone(a["pvdr"])
        self.assertEqual(a["status"],"zero_valley")
        self.assertIsNone(result["directions"][0]["arms"]["gpu"]["pvdr"])
        self.assertEqual(result["resampling"]["draws"],0)
        self.assertNotIn(b"Infinity",la.html(result).split(b'id="payload"')[1].split(b'</script>')[0])

    def test_reference_refuses_seed_or_source_mismatch(self):
        job=self.fixture()
        for i,opts in enumerate([dict(seed=7),dict(source_offset=1)]):
            with self.assertRaisesRegex(ValueError,"逐段种子"):
                la.analyze(job,reference=self.fixture(str(i),arm="cpu",**opts),draws=0)

    def test_no_neighbor_still_lists_core_and_dvh(self):
        result=la.analyze(self.fixture(single=True))
        self.assertEqual(result["pairs"],[])
        self.assertEqual(result["directions"],[])
        self.assertEqual(result["resampling"]["draws"],0)
        self.assertEqual(result["cores"][0]["full"],1)
        self.assertEqual(result["volumes"]["gpu"][0]["vdr"],9.)
        self.assertNotIn("gpu/"+sj.BLOCKS,result["sources"]["gpu"]["consumed_sha256"])

    def test_memory_budget_keeps_the_fine_grid_and_marks_only_the_interval(self):
        with patch.object(aa,"SEED_MATRIX_BYTES",1):
            result=la.analyze(self.fixture(),draws=100)
        row=result["pairs"][0]["arms"]["gpu"]
        self.assertEqual(row["uncertainty"],"memory_limit")
        self.assertEqual(row["pvdr"],11.)
        self.assertEqual(result["resampling"]["draws"],0)

    def test_stream_boundaries_and_sparse_fallback_agree(self):
        job = self.fixture(packets=250)
        arc = aa.Archive(job)
        with patch.object(aa, "STREAM_VALUES", 3):
            arc.enable_resampling()
        cells, selected = arc.compact
        arc.compact = None
        arc.raw = sj.array(job/"gpu"/sj.BLOCKS, (arc.blocks, arc.saved))
        np.testing.assert_array_equal(arc._line_totals(cells, cells), selected)
        np.testing.assert_allclose(selected[:, 6]*arc.scale, [2.,3.], rtol=1e-14, atol=1e-14)
        del arc

    def test_adaptive_scope_suppresses_resampling(self):
        arc = aa.Archive(self.fixture())
        # Exercise the post-read policy independently of scoring.plan.
        arc.cfg["adaptive"] = True
        result = stats.evaluate([arc], repeats=100)
        self.assertEqual(result["resampling"]["draws"],0)
        self.assertEqual(result["pairs"][0]["arms"]["gpu"]["uncertainty"], "adaptive")
        self.assertNotIn("gpu/"+sj.BLOCKS, result["sources"]["gpu"]["consumed_sha256"])

    def test_profile_outside_grid_does_not_read_blocks(self):
        arc = aa.Archive(self.fixture())
        arc.paths[0].info["state"] = "outside"
        arc.paths[0].stencil = None
        result = stats.evaluate([arc])
        row = result["pairs"][0]["arms"]["gpu"]
        self.assertEqual(row["status"], "outside")
        self.assertIsNone(row["pvdr"])
        self.assertNotIn("gpu/"+sj.BLOCKS, result["sources"]["gpu"]["consumed_sha256"])

    def test_hash_check_and_explicit_final_only(self):
        job=self.fixture()
        p=job/"gpu"/sj.BLOCKS
        data=bytearray(p.read_bytes())
        data[-1] ^= 1
        p.write_bytes(data)
        with self.assertRaisesRegex(ValueError,"完成时"):
            la.analyze(job,draws=100)
        info=la.analyze(job,draws=0)
        self.assertNotIn("gpu/"+sj.BLOCKS,info["sources"]["gpu"]["consumed_sha256"])
        self.assertEqual(info["pairs"][0]["arms"]["gpu"]["uncertainty"],"not_requested")
        (job/"gpu.f32").write_bytes(b"corrupted")
        with self.assertRaisesRegex(ValueError,"完成时"):
            la.analyze(job,draws=0)

    def test_report_is_self_contained_and_no_overwrite(self):
        archive=self.fixture(storage="standard")
        before={p:st.sha(p) for p in archive.rglob("*") if p.is_file()}
        data=la.analyze(archive,draws=120)
        out=self.root/"out"
        file=la.export(data,out)
        html=file.read_text(encoding="utf-8")
        self.assertNotIn("private-CT",html)
        self.assertNotIn("@@",html)
        self.assertNotIn("fetch(",html)
        self.assertNotIn("connect-src",html)
        online = la.web_shell().decode("utf-8")
        self.assertNotIn("@@",online)
        self.assertIn("connect-src 'self'",online)
        self.assertIn('fetch("../../api/lattice"',online)
        self.assertIn("displayLattice(",html)
        self.assertNotIn("<script src",html)
        self.assertNotIn("</script>",la._script({"x":"</script>"}))
        self.assertEqual(st.read(out/"lattice.json"),data)
        with (out/"pairs.csv").open(encoding="utf-8-sig") as f:
            row=list(csv.DictReader(f))[0]
        self.assertEqual((row["pvdr"],row["valley_mm"]),("11.0","6.0"))
        with self.assertRaisesRegex(ValueError,"新目录"):
            la.export(data,out)
        with self.assertRaisesRegex(ValueError,"归档之外"):
            la._new_output(archive/"analysis",[archive])
        self.assertEqual({p:st.sha(p) for p in archive.rglob("*") if p.is_file()},before)


class SamplingTest(unittest.TestCase):
    def test_oblique_targets_and_no_cross_target_pairs(self):
        points=[[0,0,0],[10,11,0],[1,0,0],[1,0,9]]
        owners=[1,1,2,2]
        locations=[dict(role="site",kind="core",owner=owners[i],a=i+1,center=p,rmax_mm=2.)
                   for i,p in enumerate(points)]
        for i,(a,b) in enumerate([(1,2),(3,4)],1):
            locations.append(dict(role="site",kind="midpoint",owner=i,a=a,b=b,index=3+i,
                                  center=((np.array(points[a-1])+points[b-1])*.5).tolist(),
                                  rmax_mm=2.,state="full",mutual=True))
        grid=dict(GRID,shape=[12]*3,bounds_rel_mm=[[-.5,11.5]]*3)
        record=dict(config=dict(points=points,point_targets=owners),grid=grid,locations=locations)
        lines=aa.lines(record)
        self.assertEqual([(p.info["owner"],p.info["direction"])for p in lines],[(1,"oblique"),(2,"Z")])
        locations[-1]["a"]=1
        with self.assertRaisesRegex(ValueError,"跨靶区"):
            aa.lines(record)

    def test_reselection_handles_varying_minima_and_invalid_denominators(self):
        axes=aa.study_regions.cell_axes(GRID)[1]
        _,path=aa.study_profiles.path(GRID,axes,[0,0,0],[10,0,0],2.,2.)
        n=len(path[3])
        profiles=np.full((2,n),5.)
        profiles[0,8]=0.
        profiles[1,12]=0.
        draws=stats.Draws(2,500,37)
        q,samples=stats.reselect(profiles,path,8,draws)
        self.assertIsNone(q["pvdr"])
        self.assertTrue(0 < q["valley_repeat"] < 1)
        self.assertEqual(sum(q["valley_histogram"]),500)
        self.assertTrue(np.isnan(samples).any())
        self.assertEqual(q,stats.reselect(profiles,path,8,draws)[0])

    def test_directional_ratios_require_same_radius_and_coverage(self):
        pairs=[dict(owner=0,direction=d,mid_radius_mm=2.) for d in ("X","Y")]
        groups=[dict(owner=0,direction=d,count=2,arms=dict(gpu=dict(mid_sphere=dict(count=2,median=v))))
                for d,v in zip(("X","Y"),(2.,1.))]
        ratio=stats._directional_ratios(groups,["gpu"],pairs)
        self.assertEqual(ratio[0]["arms"]["gpu"],2.)
        pairs[0]["mid_radius_mm"]=5.
        self.assertEqual(stats._directional_ratios(groups,["gpu"],pairs),[])
        pairs[0]["mid_radius_mm"]=2.
        groups[0]["arms"]["gpu"]["mid_sphere"]["count"]=1
        self.assertEqual(stats._directional_ratios(groups,["gpu"],pairs),[])


if __name__ == "__main__":
    unittest.main()

