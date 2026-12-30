"""Exercise the local read-only comparison without exporting any CT images."""
from pathlib import Path
import os
import sys
import tempfile
import time

import ct_view_browser as web

PROBE=r"""
(async()=>{
 const $=id=>document.getElementById(id), assert=(x,msg)=>{if(!x)throw Error(msg)};
 async function rendered(tag){
   for(let n=0;n<150;n++){
     if($('notice').textContent)throw Error($('notice').textContent);
     if(document.body.dataset.shown===tag)return;
     await new Promise(ok=>setTimeout(ok,30));
   }
   throw Error('timeout '+tag);
 }
 await rendered('xy0');
 const a=$('valueA').textContent,b=$('valueB').textContent;
 assert([a,b].every(v=>v&&Number.isFinite(+v)),'no paired readout');
 const ratio=$('ratioA').textContent;
 assert($('layers').rows.length===5 && $('bands').rows.length===2,'missing metrics');
 assert($('rois').rows.length>0 && $('pvdr').rows.length===3,'missing region summary');
 const px=()=>['old','new'].map(id=>$(id).toDataURL());
 const orig=px();
 $('scale').value='linear';$('scale').dispatchEvent(new Event('input'));
 $('cut').value=15;$('cut').dispatchEvent(new Event('input'));
 assert(px().every((v,i)=>v!==orig[i]),'window change');
 assert($('valueA').textContent===a&&$('valueB').textContent===b&&ratio===$('ratioA').textContent,'display changed measurements');
 $('iso').click();$('roi').click();$('probe').click();
 for(const axis of ['xz','yz','xy']){
   document.querySelector('[data-axis="'+axis+'"]').click();await rendered(axis+'0');
   for(const off of [-2,-1,1,2]){
     $('offset').value=off;$('offset').dispatchEvent(new Event('input'));await rendered(axis+off);
   }
 }
 $('reset').click();await rendered('xy0');
 assert(px().every((v,i)=>v===orig[i]),'reset did not restore native readout');
 assert(document.documentElement.scrollWidth<=innerWidth+2,'page overflow');
 assert($('notice').textContent==='' && $('valueA').textContent===a,'readout');
 return {views:15,old:a,trial:b,ratio:[ratio,$('ratioB').textContent],screen:[innerWidth,innerHeight],
         canvas:[$('old').width,$('old').height]};
})()
"""

def main(path):
    with tempfile.TemporaryDirectory(prefix="beam-pair-",ignore_cleanup_errors=True) as temp:
        with web.browser(os.environ["LATTICE_TEST_BROWSER"],Path(temp),1680,1080) as send:
            send("Page.navigate",url=path.resolve().as_uri())
            deadline=time.monotonic()+20
            while time.monotonic()<deadline:
                if web.evaluate(send,"location.protocol==='file:' && document.readyState==='complete'"):break
                time.sleep(.1)
            print("PASS",web.evaluate(send,PROBE))


if __name__=="__main__":main(Path(sys.argv[1]))
