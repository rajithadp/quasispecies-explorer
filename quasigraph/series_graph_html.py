"""A self-contained HTML page (no outside libraries) that shows a SeriesGraph: one bubble per variable position, one
circle per allele sized by its frequency on the chosen day, a day slider, the chosen sample's path, and a click panel
with the allele's frequency over all days. Unknown cells (listed only at too low depth) are drawn as dashed empty circles."""
from __future__ import annotations

import html
import json

from .series_graph import SeriesGraph

_OXIDATIVE = {("G", "T"), ("C", "A")}


def series_data(sg: SeriesGraph) -> dict:
    vg = sg.graph
    bubbles = []
    for ci, col in enumerate(vg.columns):
        n0 = vg.nodes[col[0]]
        if n0.kind != "allele":
            continue
        pos = n0.start
        alleles = []
        for nid in col:
            n = vg.nodes[nid]
            alleles.append({"id": nid, "base": n.seq, "ref": bool(n.matches_reference), "freqs": sg.freqs[nid],
                            "note": n.annotation, "ox": (not n.matches_reference) and (vg.reference[pos - 1], n.seq) in _OXIDATIVE})
        chosen = {}
        for s in sg.samples:
            walk = vg.paths[sg.path_name(s)]
            chosen[s] = col.index(walk[ci])
        bubbles.append({"pos": pos, "group": sg.groups.get(pos, ""), "alleles": alleles, "chosen": [chosen[s] for s in sg.samples]})
    return {"region": vg.region, "samples": sg.samples,
            "days": [int(d) for d in sg.info["day"]], "dates": [str(d.date()) for d in sg.info["date"]],
            "unknown": {s: sg.unknown[s] for s in sg.samples}, "bubbles": bubbles}


def series_to_html(sg: SeriesGraph, title: str = "Series graph") -> str:
    data = json.dumps(series_data(sg)).replace("</", "<\\/")
    return _PAGE.replace("__TITLE__", html.escape(title)).replace("__DATA__", data)


_PAGE = r"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>__TITLE__</title>
<style>
:root{--bg:#fff;--fg:#1d2330;--mut:#667085;--line:#d0d5dd;--ref:#98a2b3;--alt:#3b6ea5;--g1:#d9480f;--g2:#2b8a3e;--g3:#7048e8;--g4:#c2255c;--sel:#fab005;--panel:#f6f7f9}
@media (prefers-color-scheme:dark){:root:not([data-theme=light]){--bg:#15181e;--fg:#e6e8ec;--mut:#98a2b3;--line:#39404d;--ref:#6b7585;--alt:#74a7e0;--g1:#ff922b;--g2:#69db7c;--g3:#b197fc;--g4:#f783ac;--sel:#fcc419;--panel:#1d2129}}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--fg);font:14px/1.45 system-ui,sans-serif}
main{max-width:1200px;margin:0 auto;padding:16px}
h1{font-size:18px;margin:0 0 4px}p.s{margin:0 0 12px;color:var(--mut)}
.ctl{display:flex;flex-wrap:wrap;gap:12px 20px;align-items:center;margin-bottom:10px}
.ctl input[type=range]{width:260px}button{font:inherit;padding:4px 12px;border:1px solid var(--line);background:var(--panel);color:var(--fg);border-radius:6px;cursor:pointer}
#wrap{overflow-x:auto;border:1px solid var(--line);border-radius:8px;background:var(--panel)}
svg text{fill:var(--fg);font-size:10px}svg .mut{fill:var(--mut)}
.leg{display:flex;flex-wrap:wrap;gap:6px 16px;margin:10px 0;color:var(--mut);font-size:12px}.leg i{display:inline-block;width:11px;height:11px;border-radius:50%;margin-right:5px;vertical-align:-1px}
#panel{margin-top:10px;padding:12px;border:1px solid var(--line);border-radius:8px;background:var(--panel);min-height:92px}
#panel h2{font-size:14px;margin:0 0 4px}#panel .row{display:flex;flex-wrap:wrap;gap:16px;align-items:flex-start}
table{border-collapse:collapse;font-size:12px}td,th{padding:2px 8px;text-align:right;border-bottom:1px solid var(--line)}th:first-child,td:first-child{text-align:left}
</style></head><body><main>
<h1>__TITLE__</h1>
<p class="s" id="sub"></p>
<div class="ctl">
 <label>Day <input type="range" id="day" min="0" value="0"> <b id="dlab"></b></label>
 <button id="play">Play</button>
 <label><input type="checkbox" id="flt" checked> only positions whose frequency changes by at least 10 points</label>
</div>
<div id="wrap"><svg id="svg" role="img" aria-label="variation graph"></svg></div>
<div class="leg" id="leg"></div>
<div id="panel">Click an allele to see its frequency on every day.</div>
</main>
<script>
const D=__DATA__;
const NS="http://www.w3.org/2000/svg",$=id=>document.getElementById(id);
const GC={G1:'var(--g1)',G2:'var(--g2)',G3:'var(--g3)',G4:'var(--g4)'};
const colour=(b,a)=>a.ref?'var(--ref)':(b.group?(GC[b.group]||'var(--g3)'):'var(--alt)');
function rng(b){let lo=1,hi=0;for(const a of b.alleles){if(a.ref)continue;for(const f of a.freqs){if(f==null)continue;lo=Math.min(lo,f);hi=Math.max(hi,f)}}
 return hi>=lo?hi-lo:0}
let day=0,sel=null,timer=null;
function el(n,at,p){const e=document.createElementNS(NS,n);for(const k in at)e.setAttribute(k,at[k]);if(p)p.appendChild(e);return e}
function draw(){
 const show=D.bubbles.filter(b=>!$('flt').checked||rng(b)>=0.1);
 const step=34,x0=30,rowH=40,top=26,maxRows=Math.max(...show.map(b=>b.alleles.length),2);
 const W=x0*2+step*Math.max(show.length,1),H=top+rowH*maxRows+54;
 const svg=$('svg');svg.setAttribute('width',W);svg.setAttribute('height',H);svg.innerHTML='';
 const X=i=>x0+i*step,Y=k=>top+k*rowH+10;
 const sample=D.samples[day];
 show.forEach((b,i)=>{
  if(i<show.length-1){const n=show[i+1];for(let k=0;k<b.alleles.length;k++)for(let j=0;j<n.alleles.length;j++)
    el('line',{x1:X(i),y1:Y(k),x2:X(i+1),y2:Y(j),stroke:'var(--line)','stroke-width':1},svg)}});
 const pts=show.map((b,i)=>X(i)+','+Y(b.chosen[day])).join(' ');
 el('polyline',{points:pts,fill:'none',stroke:'var(--sel)','stroke-width':2.2,opacity:.75},svg);
 show.forEach((b,i)=>{
  const t=el('text',{x:X(i),y:top+rowH*maxRows+18,'text-anchor':'end',transform:`rotate(-55 ${X(i)} ${top+rowH*maxRows+18})`,class:b.group?'':'mut'},svg);t.textContent=b.pos;
  b.alleles.forEach((a,k)=>{
   const f=a.freqs[day],c=colour(b,a);let g;
   const title=`${b.pos} ${b.alleles[0].base}>${a.base}`+(a.note?` ${a.note}`:'')+(b.group&&!a.ref?` (${b.group})`:'')+` — day ${D.days[day]}: `+(f==null?'unknown (too few reads)':(100*f).toFixed(1)+'%');
   if(f==null){g=el('circle',{cx:X(i),cy:Y(k),r:6,fill:'none',stroke:c,'stroke-dasharray':'2 2','stroke-width':1.4},svg)}
   else{g=el('circle',{cx:X(i),cy:Y(k),r:2+9*Math.sqrt(f),fill:c,opacity:a.ref?.55:.9,stroke:a.ox?'var(--g4)':'none','stroke-width':a.ox?2:0},svg)}
   el('title',{},g).textContent=title;g.style.cursor='pointer';g.addEventListener('click',()=>{sel=[b.pos,k];panel()});
   if(sel&&sel[0]===b.pos&&sel[1]===k)el('circle',{cx:X(i),cy:Y(k),r:13,fill:'none',stroke:'var(--fg)','stroke-width':1.2},svg)})});
 el('text',{x:4,y:Y(0)+3,class:'mut','font-size':9},svg).textContent='';
 $('dlab').textContent=`${D.days[day]} (${D.dates[day]})`;
 $('sub').textContent=`${D.samples.length} samples, ${show.length} of ${D.bubbles.length} variable positions shown. Top row: reference allele. Circle area = allele frequency on the chosen day. Yellow line: the major allele of this day's sample.`+(D.unknown[sample].length?` Unknown in this sample (too few reads): ${D.unknown[sample].join(', ')}.`:'');
}
function panel(){
 const p=$('panel');p.innerHTML='';if(!sel)return;const b=D.bubbles.find(x=>x.pos===sel[0]),a=b.alleles[sel[1]];
 const h=document.createElement('h2');h.textContent=(a.ref?`${b.pos} ${a.base}`:`${b.pos} ${b.alleles[0].base}>${a.base}`)+(a.ref?' (reference allele)':'')+(a.note?'  '+a.note:'')+(b.group&&!a.ref?'  group '+b.group:'')+(a.ox?'  G>T/C>A: artifact-prone class':'');p.appendChild(h);
 const row=document.createElement('div');row.className='row';p.appendChild(row);
 const W=260,Hh=90,sv=document.createElementNS(NS,'svg');sv.setAttribute('width',W);sv.setAttribute('height',Hh);row.appendChild(sv);
 el('line',{x1:20,y1:Hh-18,x2:W-6,y2:Hh-18,stroke:'var(--line)'},sv);
 const n=D.days.length,xx=i=>20+i*((W-30)/Math.max(n-1,1)),yy=f=>Hh-18-f*(Hh-30);let seg=[];
 const flush=()=>{if(seg.length>1)el('polyline',{points:seg.join(' '),fill:'none',stroke:'var(--alt)','stroke-width':1.6},sv);seg=[]};
 a.freqs.forEach((f,i)=>{if(f==null){flush();el('text',{x:xx(i),y:Hh-4,'text-anchor':'middle',class:'mut'},sv).textContent='x';return}
  seg.push(xx(i)+','+yy(f));el('circle',{cx:xx(i),cy:yy(f),r:i===day?4:2.6,fill:'var(--alt)'},sv)});flush();
 el('text',{x:2,y:yy(1)+3,class:'mut'},sv).textContent='1';el('text',{x:2,y:yy(0)+3,class:'mut'},sv).textContent='0';
 const t=document.createElement('table');t.innerHTML='<tr><th>day</th>'+D.days.map(d=>'<th>'+d+'</th>').join('')+'</tr>';
 const r=t.insertRow();r.insertCell().textContent='freq %';a.freqs.forEach(f=>{r.insertCell().textContent=f==null?'?':(100*f).toFixed(1)});row.appendChild(t);
 const note=document.createElement('p');note.className='s';note.textContent='? = listed at too few reads on that day (unknown, not 0%). On the curve, an x under a day marks it.';p.appendChild(note);
}
const s=$('day');s.max=D.days.length-1;s.addEventListener('input',()=>{day=+s.value;draw()});
$('flt').addEventListener('change',draw);
$('play').addEventListener('click',()=>{if(timer){clearInterval(timer);timer=null;$('play').textContent='Play';return}
 $('play').textContent='Pause';timer=setInterval(()=>{day=(day+1)%D.days.length;s.value=day;draw()},900)});
const used=[...new Set(D.bubbles.map(b=>b.group).filter(Boolean))];
$('leg').innerHTML='<span><i style="background:var(--ref)"></i>reference allele</span><span><i style="background:var(--alt)"></i>alternative allele</span>'+used.map(g=>`<span><i style="background:${GC[g]||'var(--g3)'}"></i>group ${g}: alleles that move together</span>`).join('')+'<span><i style="border:1.5px dashed var(--mut)"></i>unknown (too few reads)</span><span><i style="border:2px solid var(--g4)"></i>G>T/C>A (artifact-prone)</span>';
draw();
</script></body></html>
"""
