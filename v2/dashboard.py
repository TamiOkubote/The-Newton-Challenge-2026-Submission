"""Build an offline dashboard from the result CSVs and JSON."""
import argparse,csv,json
from pathlib import Path
def build(folder):
    root=Path(folder)
    s=json.loads((root/'summary.json').read_text())
    def read(name):
        with (root/name).open(newline='') as f:return list(csv.DictReader(f))
    rankings=read('ranking.csv') if (root/'ranking.csv').exists() else []
    cases=read('scenarios.csv') if (root/'scenarios.csv').exists() else []
    data=json.dumps(dict(s=s,r=rankings,c=cases)).replace('<','\\u003c')
    page='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>UniForce V2 results</title>
<style>
*{box-sizing:border-box}body{font:15px system-ui;color:#193746;background:#f3f6f5;margin:0;padding:32px}main{max-width:1200px;margin:auto}h1{font-size:40px;margin:0 0 8px}h2{font-size:21px;margin-top:28px}p{line-height:1.5}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(160px,1fr));gap:12px}.metric,section{background:white;padding:20px;border:1px solid #d2dfdc;border-radius:10px}.metric strong{font-size:32px;display:block;color:#137e77}label{display:inline-block;margin-right:8px}select{padding:9px;border:1px solid #c2d0cd;background:white;border-radius:5px;max-width:100%}table{border-collapse:collapse;width:100%;font-size:13px}th,td{padding:9px;text-align:left;border-bottom:1px solid #dce7e4}th{background:#173344;color:white;position:sticky;top:0}section{overflow:auto;max-height:440px}.pass{color:#137e77;font-weight:bold}.fail{color:#ab5945;font-weight:bold}.muted{color:#516978}button{background:#137e77;color:white;padding:9px 15px;border:0;border-radius:5px}
</style><main><h1>UniForce V2</h1><p class="muted">Synthetic / phantom research · No physical or human validation</p>
<div class="grid" id="metrics"></div><h2>Ranked contact pairs</h2><label>Filter <select id="filter"><option value="all">All pairs</option><option value="True">Pass all cases</option><option value="False">Other pairs</option></select></label>
<section><table><thead><tr><th>Pair</th><th>Passes</th><th>All cases</th><th>Minimum load factor</th><th>Peak support (N)</th><th>Nominal preload (N)</th></tr></thead><tbody id="rank"></tbody></table></section>
<h2>Inspect load cases</h2><label>Contact pair <select id="pair"></select></label><label>Outcome <select id="status"><option value="all">All</option><option>feasible</option><option>infeasible</option><option>unresolved</option><option>solver_error</option></select></label>
<p><button id="download">Download filtered CSV</button> <span id="count"></span></p>
<section><table><thead><tr><th>Friction</th><th>Pose index</th><th>Acceleration (m/s²)</th><th>Outcome</th><th>Peak support (N)</th><th>Load factor</th></tr></thead><tbody id="cases"></tbody></table></section>
<p class="muted">Each tested direction allows independently optimised reactions. Passing all sampled cases does not prove continuous-orientation or passive-frame stability. The detailed CSV stores the actual external wrench for each pose.</p></main>
<script>const D=DATA;let filtered=[];const el=id=>document.getElementById(id);
function td(tr,v){const t=document.createElement('td');t.textContent=v;tr.append(t);return t}
function fmt(x){return x===''?'—':Number(x).toFixed(3)}
for(const [key,label] of [['eligible_pairs','Eligible contact pairs'],['nominal_feasible','Nominal feasible'],['robust_pairs','Pass all joint scenarios'],['case_count','Load cases evaluated']]){let m=document.createElement('div');m.className='metric';let strong=document.createElement('strong');strong.textContent=D.s[key];m.append(strong,document.createTextNode(label));el('metrics').append(m)}
for(const r of D.r){let o=document.createElement('option');o.value=r.pair;o.textContent=r.pair;el('pair').append(o)}
function draw(){el('rank').replaceChildren();for(const r of D.r.filter(r=>el('filter').value==='all'||r.robust===el('filter').value)){let tr=document.createElement('tr');td(tr,r.pair);td(tr,r.passes+'/'+r.scenarios);td(tr,r.robust==='True'?'Pass':'Fail / unresolved').className=r.robust==='True'?'pass':'fail';td(tr,fmt(r.min_load_factor));td(tr,fmt(r.worst_peak_N));td(tr,fmt(r.nominal_N));el('rank').append(tr)}
filtered=D.c.filter(r=>r.pair===el('pair').value&&(el('status').value==='all'||r.status===el('status').value));el('cases').replaceChildren();el('count').textContent=filtered.length+' cases';for(const r of filtered){let tr=document.createElement('tr');for(const key of ['mu','pose','acceleration_m_s2','status','support_peak_N','load_factor'])td(tr,key==='support_peak_N'||key==='load_factor'?fmt(r[key]):r[key]);el('cases').append(tr)}}
for(const id of ['filter','pair','status'])el(id).onchange=draw;el('download').onclick=()=>{let keys=Object.keys(filtered[0]||{});let lines=[keys.join(','),...filtered.map(r=>keys.map(k=>'"'+String(r[k]??'').replaceAll('"','""')+'"').join(','))];let u=URL.createObjectURL(new Blob([lines.join('\\n')],{type:'text/csv'}));let a=document.createElement('a');a.href=u;a.download='uniforce_cases.csv';a.click();URL.revokeObjectURL(u)};draw()</script></html>'''
    (root/'dashboard.html').write_text(page.replace('DATA',data,1))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('folder',default='results',nargs='?');build(p.parse_args().folder)
