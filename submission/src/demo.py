"""Make a self-contained offline viewer from the Fortran output (no web server)."""
import argparse
import base64
import json
from pathlib import Path

import numpy as np

from render import read_run, GROUPS


def write_demo(results, output):
    rows, ids, clouds, _ = read_run(results)
    if len(rows) != len(ids):
        raise ValueError("Re-run with save_all=.true. for playback")
    n = int(rows["n"][0])
    bins = 3*n
    data = {"n": n, "count": clouds.shape[2], "frames": []}
    for row, frame in zip(rows, clouds):
        groups = []
        for name, pts in zip(GROUPS, frame):
            col, line = np.minimum((bins*pts).astype(int), bins-1).T
            cells = np.bincount(line*bins+col, minlength=bins*bins)
            groups.append(dict(cv=float(row[name+"_cv"]), peak=int(row[name+"_max"]),
                               empty=np.flatnonzero(cells == 0).tolist()))
        data["frames"].append(dict(t=float(row["time"]), groups=groups))
    # Only the display coordinates are packed. Counts above use the float64 data.
    # Two unsigned 12-bit coordinates per marker make 3 bytes / 4 base64 chars.
    before, after = PAGE.split("@POINTS@")
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("wb") as out:
        out.write(before.encode("utf-8"))
        for frame in clouds:
            xy = np.rint(frame.reshape(-1, 2)*4095).astype(np.uint16)
            x, y = xy.T
            packed = np.stack((x >> 4, ((x & 15) << 4) | (y >> 8), y & 255), axis=1)
            out.write(base64.b64encode(packed.astype(np.uint8)))
        out.write(after.replace("@DATA@", json.dumps(data, separators=(",", ":"))).encode("utf-8"))


PAGE = """<!doctype html>
<html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Curl-Flow · 双组粒子轨迹</title>
<style>
*{box-sizing:border-box}
body{margin:0;background:#f3f6f8;color:#142e42;font:15px 'Segoe UI','Microsoft YaHei',sans-serif;
 font-variant-numeric:tabular-nums}
main{width:min(1160px,max(760px,calc(200vh - 530px)),96%);margin:0 auto;padding:16px 0}
header,section,.bar,.nav,footer,.stats{display:flex;align-items:center;justify-content:space-between;gap:12px}
h1{font-size:23px;margin:0}h2{font-size:17px;margin:0;color:var(--ink)}
header p,footer{color:#4c6272;margin:0;font-size:13px}
section{margin:14px 0}article{flex:1;min-width:0;background:#fff;padding:12px;border:1px solid #d6e1e9;border-radius:10px}
canvas{display:block;width:100%;height:auto;aspect-ratio:1;outline:1px solid #dae3eb;margin:10px 0}
.stats{font-size:13px;color:#4c6272;gap:4px}.stats b{color:#142e42;font-size:16px}
button,select{cursor:pointer;color:#254458;font:inherit;border:1px solid #b6c9d5;border-radius:6px;
 padding:6px 12px;background:white;white-space:nowrap}
button:hover,button[aria-pressed=true]{background:#dfedf5}
#play{color:white;background:#143b54;min-width:92px;border-color:#143b54}
input{accent-color:#164865}#scrub{flex:1;min-width:45px;cursor:pointer}
output{min-width:90px;text-align:center;font-weight:600}.nav{margin:10px 0 14px;font-size:13px}
#jumps{display:flex;gap:6px}label{cursor:pointer}footer{line-height:1.65;flex-wrap:wrap;gap:4px}
@media(max-width:760px){
 header,.nav,.bar,.stats{flex-wrap:wrap}header{gap:5px}
 h1{font-size:19px}h2{font-size:14px}article{padding:6px}section{gap:6px}
 .stats,.stats b{font-size:12px}button,select{padding:6px 7px}#play{min-width:62px}
 .bar{font-size:13px;gap:4px}.nav{gap:8px}#jumps{gap:4px}footer{font-size:12px}}
</style>
<main>
<header><h1>Curl-Flow · 双组粒子轨迹</h1><p id="info"></p></header>
<section>
<article style="--ink:#007d9d"><h2>双线性速度插值</h2>
<canvas width="1080" height="1080" aria-label="双线性组粒子位置"></canvas><div class="stats"></div></article>
<article style="--ink:#ca2671"><h2>Curl-Flow · 二次 B 样条</h2>
<canvas width="1080" height="1080" aria-label="流函数组粒子位置"></canvas><div class="stats"></div></article>
</section>
<div class="bar">
<button id="play">播放</button>
<input type="range" min="1" id="scrub" aria-label="帧号">
<output id="number"></output>
<select id="fps" aria-label="播放速度"><option value="6">6 帧/秒</option><option value="12" selected>12 帧/秒</option>
<option value="24">24 帧/秒</option></select>
</div>
<div class="nav"><div id="jumps"></div><span id="time"></span>
<label><input type="checkbox" id="show"> 标记空子格</label></div>
<footer><span id="note"></span><span>空格键播放或暂停 · 左右键逐帧查看</span></footer>
</main>
<script id="coords" type="application/octet-stream">@POINTS@</script>
<script>
"use strict";
const data=@DATA@;
const el=id=>document.getElementById(id);
const points=el("coords").textContent, frames=data.frames, bins=3*data.n, end=frames.length;
const canvases=document.querySelectorAll("canvas"), stats=document.querySelectorAll(".stats");
const scrub=el("scrub"),play=el("play");
let frame=end, timer=null;
el("info").textContent=data.n+" × "+data.n+" MAC 网格  ·  每组 "+data.count.toLocaleString()+" 个粒子";
el("note").textContent="在 "+bins+" × "+bins+" 个子格内统计粒子数。CV 为标准差与均值的比值，越小表示分布越均匀。";
scrub.max=end;
function draw(i){
  frame=Math.max(1,Math.min(end,i));
  const row=frames[frame-1], start=(frame-1)*8*data.count;
  const raw=atob(points.slice(start,start+8*data.count));
  scrub.value=frame;
  el("number").textContent=frame+" / "+end;
  el("time").textContent="模拟时间  "+row.t.toFixed(4);
  document.querySelectorAll("#jumps button").forEach(b=>b.setAttribute("aria-pressed", +b.value===frame));
  canvases.forEach((c,g)=>{
    const ctx=c.getContext("2d"), side=c.width, cell=side/bins, r=side/540;
    const group=row.groups[g];
    ctx.clearRect(0,0,side,side);
    ctx.fillStyle=g===0?"#019ec4":"#ea3486";
    const offset=3*g*data.count;
    for(let q=offset; q<offset+3*data.count; q+=3){
      const a=raw.charCodeAt(q), b=raw.charCodeAt(q+1), d=raw.charCodeAt(q+2);
      const x=((a<<4)+(b>>4))/4095, y=(((b&15)<<8)+d)/4095;
      ctx.fillRect(Math.round(side*x-r),Math.round(side*(1-y)-r),2*r,2*r);
    }
    if(el("show").checked){
      ctx.fillStyle="rgba(255,173,0,.55)";
      for(const k of group.empty) ctx.fillRect((k%bins)*cell,side-(1+Math.floor(k/bins))*cell,cell,cell);
    }
    stats[g].innerHTML="<span>空子格 <b>"+group.empty.length+"</b></span><span>单格最多 <b>"+group.peak+
        "</b></span><span>CV <b>"+group.cv.toFixed(3)+"</b></span>";
  });
}
function pause(){
  clearInterval(timer);timer=null;
  play.textContent=frame===end?"从头播放":"播放";
}
function seek(i){draw(i);pause()}
function start(){
  if(frame===end) draw(1);
  play.textContent="暂停";
  timer=setInterval(()=>{draw(frame+1);if(frame===end)pause()},1000/Number(el("fps").value));
}
play.onclick=()=>timer===null?start():pause();
scrub.oninput=()=>seek(+scrub.value);
el("show").onchange=()=>draw(frame);
el("fps").onchange=()=>{if(timer!==null){pause();start()}};
for(const i of new Set([1,50,100,end].filter(k=>k<=end))){
  const b=document.createElement("button"); b.value=i;b.textContent="第 "+i+" 帧";
  b.onclick=()=>seek(i);el("jumps").appendChild(b);
}
document.addEventListener("keydown",e=>{
  if(e.target.tagName==="SELECT")return;
  if(e.key==="ArrowLeft"||e.key==="ArrowRight"){e.preventDefault(); seek(frame+(e.key==="ArrowLeft"?-1:1))}
  if(e.code==="Space"&&!["INPUT","BUTTON"].includes(e.target.tagName)){e.preventDefault();play.click()}
});
seek(end);
</script></html>"""

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    write_demo(args.results, args.output)
