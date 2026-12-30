"""CPU-only failure cases for the optional queue study, no WSL or clinical data."""
import csv
import json
from pathlib import Path
import struct
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parent))
import queue_profile as qp
import queue_results as qr


class Trace(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder=Path(tmp.name)
        self.prepare()

    def prepare(self,sampled=False):
        body=["PhotonStepILb1","PhotonStepILb0","BoundaryAction","index_actions",
              *(["sample_queue_lengths"] if sampled else []),
              *("lattice_queue_process_"+token for token,_ in qp.REACTIONS),
              "AlongStepNeutral","tally_independent"]
        symbols=["open_batch","verify_primaries",*body,"decide","close_batch"]
        self.step_len=len(body)+1
        self.write("cuda-symbols.tsv","id\tkernel",enumerate(symbols),"\t")
        self.write("series.csv","iterations,scored",[(2,2)])
        self.write("resident.csv","graph_iterations,score_launches,graph_nodes",
                   [(2,2,self.step_len)])
        # The outer graph and nested WHILE use distinct streams.
        self.events=[]
        for i in [0,1,*list(range(2,len(symbols)-1))*2,len(symbols)-1]:
            t=len(self.events)*1000+1
            stream=16 if i in (0,1,len(symbols)-1) else 17
            self.events.append([t,t+500,i,64,128,0,1,stream,4,i+1])
        self.note=(28,len(self.events),len(symbols),0,0)
        self.flush()
        if sampled:
            tags=[tag for _,tag in qp.REACTIONS]
            self.write("dispatch.csv","action,capacity,peak,nonempty,submitted,processed",
                       [(tag,65536,1,1,1,1) for tag in tags])
            self.write("dispatch-lengths.csv","step,"+",".join(tags),
                       [(1,*([0]*8)),(2,*([1]*8))])

    def write(self,name,header,records,sep=","):
        with (self.folder/name).open("w",newline="",encoding="utf8") as f:
            f.write(header+"\n")
            csv.writer(f,delimiter=sep).writerows(records)

    def flush(self):
        self.write("cuda-trace.csv","api,kernels,symbols,lost,errors",[self.note])
        self.write("cuda-events.csv","start_ns,end_ns,kernel,blocks,threads,device,context,stream,graph,node",
                   self.events)

    def test_per_step_cost_and_launch_geometry(self):
        result=qp.profile(self.folder)
        self.assertEqual(result["iterations"],2)
        self.assertAlmostEqual(result["step_kernel_ms"],self.step_len/1000)
        pe=result["categories"]["reaction/photoel-livermore"]
        self.assertEqual(pe["grid"],(64,128))
        self.assertEqual(pe["calls"],2)
        self.assertAlmostEqual(sum(r["pct"] for r in result["categories"].values()),100)

    def test_dropped_activity_rejected(self):
        self.note=(*self.note[:3],1,0)
        self.flush()
        with self.assertRaisesRegex(ValueError,"Incomplete capture"):qp.profile(self.folder)

    def test_per_step_empty_cost_excludes_probe(self):
        self.prepare(True)
        result=qp.profile(self.folder)
        self.assertEqual(result["empty_calls"],8)
        self.assertAlmostEqual(result["empty_ms"],.004)
        self.assertAlmostEqual(result["probe_ms"],.001)
        self.assertAlmostEqual(result["step_kernel_ms"],(self.step_len-1)/1000)

    def test_wrong_queue_length_rejected(self):
        self.prepare(True)
        path=self.folder/"dispatch-lengths.csv"
        path.write_text(path.read_text().replace("1,0,0","1,1,0"))
        with self.assertRaisesRegex(ValueError,"per-step counts"):qp.profile(self.folder)

    def test_missing_iteration_node_rejected_even_with_updated_totals(self):
        self.events.pop(3)
        self.note=(28,len(self.events),*self.note[2:])
        self.flush()
        with self.assertRaisesRegex(ValueError,"Incomplete iteration"):qp.profile(self.folder)

    def test_mixed_stream_body_rejected(self):
        self.events[3][7]=16
        self.flush()
        with self.assertRaisesRegex(ValueError,"stream"):qp.profile(self.folder)

    def test_unknown_reaction_rejected(self):
        with self.assertRaisesRegex(ValueError,"Unknown reaction"):
            qp.category("lattice_queue_process_other")

    def test_nonmatching_outputs_rejected(self):
        left=self.folder/"control"
        right=self.folder/"candidate"
        for path in (left,right):
            path.mkdir()
            (path/"packet-hashes.csv").write_bytes(path.name.encode())
        with self.assertRaisesRegex(ValueError,"packet-hashes"):qr.compare(left,right,False)

    def test_nonfinite_missing_or_changed_scores_rejected(self):
        left=self.folder/"control"
        right=self.folder/"candidate"
        for path in (left,right):
            path.mkdir()
            for name in qr.EXACT:
                (path/name).write_bytes(b"")
            (path/"dose-grid.json").write_text(json.dumps(dict(shape=[1,1,1])))
            (path/"series.csv").write_text("event\n0\n")
            (path/"batches.csv").write_text("inside_MeV\n1\n")
            (path/"urban-actions.csv").write_text("id\n1\n")
            (path/"scored-blocks.f64").write_bytes(struct.pack("<dd",1.,0.))
        self.assertEqual(qr.compare(left,right,False),0.)
        for numbers in ((1.,),(float("nan"),0.),(2.,0.),(1.,.01)):
            (right/"scored-blocks.f64").write_bytes(struct.pack("<"+"d"*len(numbers),*numbers))
            with self.assertRaises((ValueError,AssertionError)):
                qr.compare(left,right,False)


if __name__=="__main__":
    unittest.main()
