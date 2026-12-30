"""Only synthetic fixed CT fields. A trial has two independent 50-packet scores."""
import argparse
from pathlib import Path
import subprocess
import sys
from typing import NamedTuple

from queue_bench import make,run


class Trial(NamedTuple):
    slots:int=65536
    width:int=1
    history:bool=False
    charge:int=4

    def flags(self,kind):
        flags={"LAB_SLOTS":str(self.slots),"LAB_CHARGE_PATH":str(self.charge)}
        if kind=="profile": flags["LAB_CT_TAIL"]="1"
        if self.width>1: flags["LAB_CT_POOL"]="1"
        if self.history: flags["LAB_CT_HISTORY"]="1"
        return flags


MODES={
    "baseline":Trial(),
    "small":Trial(32768),
    "wide":Trial(98304),
    "large":Trial(131072),
    "pool":Trial(65536,2),
    "pool_small":Trial(32768,2),
    "pool_wide":Trial(98304,2),
    "pool_large":Trial(131072,2),
    "history":Trial(65536,1,True),
    "pool_history":Trial(65536,2,True),
    "history_large":Trial(131072,1,True),
    "continuous":Trial(131072,2,True),
    "continuous_wide":Trial(98304,2,True),
    "continuous_small":Trial(32768,2,True),
    "positron":Trial(131072,2,True,6),
    "joined":Trial(131072,2,True,2),
}


def schedule():
    yield "profile",171003529,("baseline","large","history","pool_history","history_large","continuous")
    yield "audit",171003529,("baseline","history","pool_history","continuous_small",
                            "continuous_wide","continuous","positron","joined")
    for i,order in enumerate(("baseline large history_large continuous positron joined",
                              "joined positron continuous history_large large baseline",
                              "continuous joined baseline large positron history_large",
                              "history_large positron large baseline joined continuous")):
        yield "time",215004207+7919*i,tuple(order.split())


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("make","profile","audit","time","suite"))
    parser.add_argument("root",type=Path)
    parser.add_argument("--mode",choices=MODES,default="baseline")
    parser.add_argument("--seed",type=int,default=171003529)
    args=parser.parse_args()
    root=args.root.resolve()
    if args.action=="make":
        make(root)
    elif args.action=="suite":
        if not (root/"results").is_dir() or any((root/"results").iterdir()):
            parser.error("Use a fresh synthetic CT directory created with make")
        for kind,seed,modes in schedule():
            for mode in modes:
                subprocess.run([sys.executable,"-B","-S","-u",__file__,kind,str(root),
                                "--mode",mode,"--seed",str(seed)],check=True)
    else:
        run(root,args.action,args.mode,args.seed,pool_trial=MODES[args.mode])
