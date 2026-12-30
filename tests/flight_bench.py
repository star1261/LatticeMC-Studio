"""One fixed-size synthetic CT submission per process, in an isolated directory."""
import argparse
from pathlib import Path
import subprocess
import sys
from typing import NamedTuple

from queue_bench import make, run


class Trial(NamedTuple):
    cache:int=0
    policy:str=""
    woodcock:bool=False


MODES={
    "baseline":Trial(),
    "verify":Trial(2),
    "reuse":Trial(1),
    "packed":Trial(1,"packed"),
    "packed_check":Trial(2,"packed_check"),
    "woodcock":Trial(woodcock=True),
    "major":Trial(0,"major",True),
    "major_check":Trial(0,"major_check",True),
    "hybrid":Trial(0,"hybrid",True),
    "hybrid_check":Trial(0,"hybrid_check",True),
    "walk":Trial(0,"walk"),
    "walk_check":Trial(0,"walk_check"),
}


def schedule():
    # Each of the four standard arms appears once in every position.
    # Additional seeds compare walk and baseline in paired reverse orders.
    yield "audit",171003529,("walk_check","walk","baseline","reuse","packed_check",
                             "packed","woodcock","major_check","major")
    orders=("baseline reuse walk packed","reuse packed baseline walk",
            "packed walk reuse baseline","walk baseline packed reuse",
            "walk baseline","baseline walk","baseline walk","walk baseline")
    for i,order in enumerate(orders):
        yield "time",237405101+16691*i,tuple(order.split())
    for i in range(4):
        modes=("woodcock","major")
        yield "time",237905103+7919*i,modes if i in (0,3) else modes[::-1]


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("make","audit","time","suite"))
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
        run(root,args.action,args.mode,args.seed,flight_trial=MODES[args.mode])
