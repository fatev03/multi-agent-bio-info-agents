#!/usr/bin/env python3
"""Agent Dex: a monster-collecting themed live viewer for the agent pipeline.

Each pipeline role is an original pixel-art creature with a three-stage evolution line. When a role
takes its turn, its creature is thrown out of a capture ball; as the role writes its expected job
files it evolves, and it reaches its final form only when the stage is cleared. A mock TEST_PASS
review caps a creature one stage short, because mock reviews cannot authorise science.

Read-only: state comes from scripts/agent_arcade.py (run files + agent_events.jsonl).

    python3 scripts/agent_monsters.py serve            # http://127.0.0.1:8766, polls every 3 s
    python3 scripts/agent_monsters.py build            # static snapshot -> runs/agent_monsters.html

The creatures, names and ball are original designs in the style of monster-collecting games; they are
not affiliated with or derived from any commercial franchise.
"""
from __future__ import annotations

import argparse
import json
import sys
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from agent_arcade import full_state  # noqa: E402  (read-only state builder shared with the Arcade)


def render(state: dict | None) -> str:
    snap = "null" if state is None else json.dumps(state).replace("</", "<\\/")
    return HTML.replace("/*__SNAPSHOT__*/null", snap)


def serve(runs_dir: Path, host: str, port: int) -> None:
    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *a):
            pass

        def _send(self, body: bytes, ctype: str):
            self.send_response(200)
            self.send_header("Content-Type", ctype)
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(body)

        def do_GET(self):
            if self.path.startswith("/api/state"):
                self._send(json.dumps(full_state(runs_dir)).encode(), "application/json")
            elif self.path in ("/", "/index.html"):
                self._send(render(None).encode(), "text/html; charset=utf-8")
            else:
                self.send_error(404)

    srv = ThreadingHTTPServer((host, port), Handler)
    print(f"Agent Dex live at http://{host}:{port}  (Ctrl+C to stop)")
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("serve")
    s.add_argument("--runs", type=Path, default=ROOT / "runs")
    s.add_argument("--host", default="127.0.0.1")
    s.add_argument("--port", type=int, default=8766)
    b = sub.add_parser("build")
    b.add_argument("--runs", type=Path, default=ROOT / "runs")
    b.add_argument("--out", type=Path, default=ROOT / "runs" / "agent_monsters.html")
    args = ap.parse_args()
    if args.cmd == "serve":
        serve(args.runs, args.host, args.port)
    else:
        args.out.write_text(render(full_state(args.runs)), encoding="utf-8")
        print(f"wrote {args.out}")
    return 0


HTML = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Agent Dex · Monster Lab</title>
<link rel="preconnect" href="https://fonts.googleapis.com">
<link href="https://fonts.googleapis.com/css2?family=Press+Start+2P&family=VT323&display=swap" rel="stylesheet">
<style>
:root{--ink:#1f2433;--paper:#f8f4e3;--line:#283040;--red:#e3350d;--teal:#2fc2b5;--bg:#1b2238;--gold:#f6c945;--muted:#5d6275}
*{box-sizing:border-box}
body{margin:0;background:var(--bg) radial-gradient(circle at 15% -10%,#33437a 0,transparent 55%);color:var(--ink);
  font:20px/1.15 "VT323",ui-monospace,monospace;min-height:100vh}
.px{font-family:"Press Start 2P",ui-monospace,monospace}
button{font:inherit;color:inherit}
header{display:flex;flex-wrap:wrap;gap:12px;align-items:center;justify-content:space-between;padding:14px 18px 10px;color:#fff}
header h1{font:15px/1.5 "Press Start 2P",monospace;margin:0;letter-spacing:1px;display:flex;align-items:center;gap:12px}
header h1 img{width:36px;height:36px;image-rendering:pixelated}
header h1 small{display:block;font:18px "VT323";color:#b9c3e6;letter-spacing:0}
.hright{display:flex;gap:12px;align-items:center;flex-wrap:wrap}
.btn{font:9px "Press Start 2P",monospace;background:var(--gold);border:3px solid #000;box-shadow:3px 3px 0 #000a;padding:8px 10px;cursor:pointer}
.btn:disabled{opacity:.5;cursor:default}
.btn:focus-visible,.slot:focus-visible,.mem:focus-visible{outline:3px solid #fff;outline-offset:2px}
.live{font:9px "Press Start 2P";color:#9fe6a0;display:flex;align-items:center;gap:8px}
.live i{width:10px;height:10px;background:#4cd964;display:inline-block;animation:blink 1.4s steps(2) infinite}
.live.off{color:#ffb4a8}.live.off i{background:#ff6b5b;animation:none}
.live.snap{color:#c9d2f0}.live.snap i{background:#c9d2f0;animation:none}
@keyframes blink{50%{opacity:0}}
#slots{display:flex;gap:8px;flex-wrap:wrap;padding:0 18px 14px}
.slot{background:var(--paper);border:3px solid var(--line);box-shadow:3px 3px 0 #0008;padding:6px 10px;cursor:pointer;
  font-size:18px;min-width:160px;text-align:left}
.slot b{font:8px/1.5 "Press Start 2P";display:block;margin-bottom:2px}
.slot[aria-pressed=true]{background:var(--gold)}
.tag{display:inline-block;font:7px "Press Start 2P";padding:2px 4px;border:2px solid var(--line);background:#fff;margin-left:4px;vertical-align:2px}
.tag.t-mock{background:#ffd7a8}.tag.t-live{background:#c7f0c2}
main{display:grid;grid-template-columns:minmax(0,1.5fr) minmax(0,1fr);gap:16px;padding:0 18px 18px;align-items:start}
.col{display:grid;gap:16px;min-width:0}
.panel{background:var(--paper);border:4px solid var(--line);box-shadow:4px 4px 0 #0009;min-width:0}
.panel h2{font:9px "Press Start 2P";margin:0;padding:8px 10px;background:var(--line);color:#fff;letter-spacing:1px;display:flex;justify-content:space-between;gap:8px}
.panel h2 span{color:#b9c3e6}
/* arena */
#arena{position:relative;height:440px;overflow:hidden;
  background:linear-gradient(#8fd0ff 0,#d9f2ff 50%,#7ccc56 50%,#62b744 100%)}
#arena::before{content:"";position:absolute;left:0;right:0;top:50%;bottom:0;
  background:repeating-linear-gradient(90deg,transparent 0 24px,#00000010 24px 48px)}
.cloud{position:absolute;height:16px;background:#fff;box-shadow:16px -8px 0 #fff,32px 0 0 #fff,8px 8px 0 #fff;width:16px;opacity:.95;animation:drift 60s linear infinite}
@keyframes drift{from{transform:translateX(-80px)}to{transform:translateX(900px)}}
.pad{position:absolute;left:50%;bottom:96px;width:min(320px,70%);height:58px;transform:translateX(-50%);
  background:#c3e58e;border-radius:50%;box-shadow:inset 0 -9px 0 #93c35d,0 6px 0 #4f8f30}
.mon{position:absolute;left:50%;bottom:112px;width:224px;height:224px;margin-left:-112px;image-rendering:pixelated;
  z-index:2;transform-origin:50% 100%}
.mon.idle{animation:bob 1.2s steps(2) infinite}
@keyframes bob{50%{transform:translateY(-5px)}}
.mon.appear{animation:appear .65s steps(7) both}
@keyframes appear{0%{transform:scale(0);filter:brightness(0) invert(1)}70%{transform:scale(1.1);filter:brightness(0) invert(1)}100%{transform:scale(1);filter:none}}
.mon.glow{filter:brightness(0) invert(1) drop-shadow(0 0 10px #fff)}
.mon.recall{animation:recall .55s ease-in both}
@keyframes recall{to{transform:scale(0) translateY(-40px);filter:brightness(0) invert(1) sepia(1) saturate(9) hue-rotate(-30deg)}}
.mon.hurt{animation:hurt .45s steps(2) 4}
@keyframes hurt{50%{opacity:.15}}
.hidden{visibility:hidden}
.ball{position:absolute;left:50%;bottom:122px;width:56px;height:56px;margin-left:-28px;image-rendering:pixelated;z-index:3}
.ball.throw{animation:throw .75s cubic-bezier(.3,.6,.4,1) both}
@keyframes throw{0%{transform:translate(-320px,120px) rotate(0)}50%{transform:translate(-150px,-170px) rotate(360deg)}100%{transform:translate(0,0) rotate(720deg)}}
.ball.wobble{animation:wobble .3s ease-in-out 2}
.ball.idle{animation:wobble 1.4s ease-in-out infinite}
@keyframes wobble{0%,100%{transform:rotate(0)}25%{transform:rotate(-20deg)}75%{transform:rotate(20deg)}}
#lineup{position:absolute;left:0;right:0;bottom:118px;display:flex;justify-content:center;align-items:flex-end;flex-wrap:wrap;gap:2px;z-index:2;padding:0 10px}
#lineup img{width:84px;height:84px;image-rendering:pixelated;animation:bob 1.2s steps(2) infinite}
#lineup img:nth-child(2n){animation-delay:.6s}
#flash{position:absolute;inset:0;background:#fff;opacity:0;pointer-events:none;z-index:6;transition:opacity .3s}
#flash.on{opacity:.92;transition:none}
#hud{position:absolute;left:12px;top:12px;z-index:4;background:var(--paper);border:3px solid var(--line);box-shadow:3px 3px 0 #0006;
  padding:8px 10px;min-width:250px;max-width:calc(100% - 24px)}
.hrow{display:flex;justify-content:space-between;align-items:baseline;gap:10px}
.hn{font-size:11px}.lv{font-size:9px}
.hs{font-size:18px;color:var(--muted);margin-top:3px}
.hs b{color:var(--ink)}
.bar{display:flex;align-items:center;gap:6px;margin-top:5px}
.bar span{font:7px "Press Start 2P";background:#f0a020;color:#fff;padding:2px 3px}
.bar i{flex:1;height:9px;border:2px solid var(--line);background:#fff;display:block}
.bar em{display:block;height:100%;background:#3ccf6a;transition:width .8s steps(10)}
.bar em.mid{background:#f1c232}.bar em.low{background:#ef6b4a}
#dialog{position:absolute;left:10px;right:10px;bottom:10px;z-index:4;background:#fff;border:4px solid var(--line);
  box-shadow:inset 0 0 0 3px #fff,inset 0 0 0 5px #c9cfe0;padding:10px 34px 10px 14px;font-size:24px;min-height:74px}
#dialog .more{position:absolute;right:12px;bottom:8px;font-size:18px;animation:blink 1s steps(2) infinite}
/* team */
#team{display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:8px;padding:14px 10px 10px}
.mem{background:#fff;border:3px solid var(--line);padding:6px 3px 5px;text-align:center;cursor:pointer;position:relative;font-size:16px}
.mem img{width:64px;height:64px;image-rendering:pixelated;display:block;margin:0 auto}
.mem .nm{font:7px/1.4 "Press Start 2P";margin-top:3px;min-height:10px;overflow-wrap:anywhere}
.pips span{display:inline-block;width:8px;height:8px;border:2px solid var(--line);margin:2px 1px;background:#fff}
.pips span.on{background:var(--teal)}
.mem .cond{font-size:15px;color:var(--muted)}
.mem.turn::after{content:"TURN";position:absolute;top:-10px;left:50%;transform:translateX(-50%);font:7px "Press Start 2P";
  background:var(--red);color:#fff;padding:3px 4px;animation:blink 1s steps(2) infinite}
.mem[aria-selected=true]{background:var(--gold)}
.mem.skip,.mem.notplayed{opacity:.5}
.mem.blocked{background:#ffd9d2}
.mem.test .pips span:nth-child(3){background:repeating-linear-gradient(45deg,#fff 0 2px,#f0a020 2px 4px)}
/* dex */
#dex{padding:12px}
.dexhead{display:flex;gap:12px;align-items:center}
.dexhead .big{width:128px;height:128px;image-rendering:pixelated;background:repeating-linear-gradient(0deg,#eef6ff 0 8px,#e3eefb 8px 16px);
  border:3px solid var(--line);flex:none}
.no{font:8px "Press Start 2P";color:var(--muted)}
.dexname{font-size:13px;margin:5px 0}
.kind{font-size:18px}
.types{margin:5px 0}
.type{font:7px "Press Start 2P";padding:3px 5px;border:2px solid var(--line);margin-right:4px;display:inline-block}
.meta{font-size:17px;color:var(--muted)}
.evo{display:flex;align-items:center;justify-content:center;gap:6px;margin:12px 0 4px;flex-wrap:wrap}
.evo figure{margin:0;text-align:center}
.evo img{width:60px;height:60px;image-rendering:pixelated}
.evo figcaption{font:6px "Press Start 2P";margin-top:2px}
.evo .arrow{font:12px "Press Start 2P";color:var(--muted)}
.desc{font-size:18px;margin:8px 0}
#dex h3{font:8px "Press Start 2P";margin:12px 0 5px}
#dex ul{margin:0;padding-left:18px;font-size:18px}
#dex ul.arts{list-style:none;padding-left:4px;font-size:17px;color:var(--muted)}
#dex ul.arts li.ok{color:#1d7a3a}
#dex .err{color:#b3261e}#dex .warn{color:#8a5a00}
/* log */
#question{padding:10px 12px 0;font-size:19px}
#log{list-style:none;margin:0;padding:8px 12px 12px;max-height:280px;overflow:auto;font-size:18px}
#log li{padding:3px 0;border-bottom:2px dotted #d8d2bb}
#log time{color:var(--muted)}
footer{color:#9aa5cc;font-size:16px;padding:0 18px 18px}
@media (max-width:900px){main{grid-template-columns:minmax(0,1fr)}#arena{height:400px}.mon{width:176px;height:176px;margin-left:-88px}}
@media (max-width:520px){#slots{flex-wrap:nowrap;overflow-x:auto;padding-bottom:12px}.slot{flex:none}#team{grid-template-columns:repeat(2,minmax(0,1fr))}#hud{min-width:0}#lineup img{width:60px;height:60px}
  .mon{width:150px;height:150px;margin-left:-75px}#dialog{font-size:20px}}
@media (prefers-reduced-motion:reduce){*,*::before{animation-duration:.01ms!important;animation-iteration-count:1!important;transition:none!important}}
</style>
</head>
<body>
<header>
  <h1><img id="logo" alt=""><span>AGENT DEX<small>Monster Lab · live pipeline viewer</small></span></h1>
  <div class="hright">
    <button class="btn" id="replay" type="button">&#9654; Replay run</button>
    <div class="live" id="live"><i></i><span>CONNECTING</span></div>
  </div>
</header>
<nav id="slots" aria-label="Runs"></nav>
<main>
  <div class="col">
    <section class="panel" aria-label="Field">
      <div id="arena">
        <div class="cloud" style="top:40px;left:10%"></div>
        <div class="cloud" style="top:86px;left:58%;animation-delay:-25s"></div>
        <div id="hud"></div>
        <div class="pad"></div>
        <img id="mon" class="mon hidden" alt="">
        <img id="ballimg" class="ball hidden" alt="">
        <div id="lineup"></div>
        <div id="flash"></div>
        <div id="dialog" aria-live="polite"><span class="txt"></span><span class="more">&#9660;</span></div>
      </div>
    </section>
    <section class="panel">
      <h2>BATTLE LOG <span id="logcount"></span></h2>
      <div id="question"></div>
      <ul id="log"></ul>
    </section>
  </div>
  <div class="col">
    <section class="panel">
      <h2>TEAM <span id="teamcount"></span></h2>
      <div id="team" role="tablist" aria-label="Agents"></div>
    </section>
    <section class="panel">
      <h2>DEX ENTRY</h2>
      <div id="dex"></div>
    </section>
  </div>
</main>
<footer>Each agent is released from its ball when its turn starts, evolves as it writes its job files, and reaches its final form when the stage clears. A mock TEST_PASS review stops it one stage short. Original creatures; not affiliated with any game franchise.</footer>
<script>
const SNAP = /*__SNAPSHOT__*/null;
const REDUCED = matchMedia("(prefers-reduced-motion: reduce)").matches;
const $ = s => document.querySelector(s);
const sleep = ms => new Promise(r => setTimeout(r, REDUCED ? Math.min(ms, 60) : ms));
const esc = s => String(s ?? "").replace(/[&<>"']/g, c => ({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"}[c]));

/* ---------------------------------------------------------------- creatures */
const H = {
  E(g,x,y,rx,ry,c,rot=0){g.fillStyle=c;g.beginPath();g.ellipse(x,y,Math.max(rx,.1),Math.max(ry,.1),rot,0,Math.PI*2);g.fill();},
  T(g,p,c){g.fillStyle=c;g.beginPath();g.moveTo(p[0],p[1]);for(let i=2;i<p.length;i+=2)g.lineTo(p[i],p[i+1]);g.closePath();g.fill();},
  R(g,x,y,w,h,c){g.fillStyle=c;g.fillRect(x,y,w,h);},
  sym(fn){fn(1);fn(-1);},
  eyes(g,dx,y,P){H.sym(s=>{H.R(g,s*dx-1,y,2,2.2,P.o);H.R(g,s*dx-1,y,1,1,"#fff");});},
};

function fox(g,st,P){
  if(st===1){H.E(g,8.5,-6,5,3,P.b,-.6);H.E(g,11.5,-8.5,2,1.6,P.l,-.6);}
  else{H.E(g,10,-10,6.5,4,P.b,-.9);H.E(g,13,-15,3,2.3,P.l,-.9);}
  if(st===3){H.T(g,[-5,-12,-12,-5,-6,-7],P.a);}
  H.E(g,0,-7,st===3?6:7,st===3?8:6,P.b);
  H.E(g,0,-5,st===3?3.5:4,st===3?5:3.5,P.l);
  H.sym(s=>H.R(g,s*3-1.5,-3,3,3,P.s));
  const hy=st===3?-19:-15;
  H.sym(s=>{H.T(g,[s*2,hy-3,s*6.5,hy-(st===1?9:12),s*6,hy+1],P.b);H.T(g,[s*3,hy-3,s*5.6,hy-(st===1?7:10),s*5,hy-1],P.s);});
  H.E(g,0,hy,6.5,5.5,P.b);
  H.E(g,0,hy+2.5,3.5,2.6,P.l);
  H.R(g,-.8,hy+1.2,1.6,1.2,P.o);
  H.eyes(g,2.8,hy-1.6,P);
  if(st>=2){H.R(g,-5,hy+4.5,10,2,P.a);H.T(g,[3,hy+5,8,hy+9.5,5,hy+10.5],P.a);}
  if(st===3){H.E(g,0,hy-3.6,1.4,1.4,P.a);}
}
function owl(g,st,P){
  const rx=st===1?8:9, ry=st===1?8.5:(st===2?10:12), by=-ry-1;
  if(st>=2)H.sym(s=>H.E(g,s*(rx+(st===3?3:1)),by+1,st===3?5:3,st===3?9:6,P.s,s*.35));
  if(st>=2)H.sym(s=>H.T(g,[s*3,by-ry+2,s*(st===3?8:6),by-ry-(st===3?6:3),s*6,by-ry+4],P.s));
  H.E(g,0,by,rx,ry,P.b);
  H.E(g,0,by+ry*.38,rx*.6,ry*.5,P.l);
  if(st===3)for(let i=0;i<3;i++)H.T(g,[-2,by+2+i*3,0,by+4+i*3,2,by+2+i*3],P.s);
  const ey=by-ry*.3, er=st===1?2.8:3.2;
  H.sym(s=>{H.E(g,s*3.4,ey,er,er,"#fff");H.E(g,s*3.4,ey,er*.55,er*.55,P.a);H.R(g,s*3.4-.7,ey-.7,1.4,1.4,P.o);});
  g.strokeStyle=P.a;g.lineWidth=1;
  if(st===2){g.beginPath();g.arc(3.4,ey,er+1,0,Math.PI*2);g.stroke();}
  if(st===3){H.sym(s=>{g.beginPath();g.arc(s*3.4,ey,er+1,0,Math.PI*2);g.stroke();});H.R(g,-1,ey-.5,2,1,P.a);}
  H.T(g,[-1.3,ey+2.4,1.3,ey+2.4,0,ey+4.4],P.a);
  H.sym(s=>H.R(g,s*3-1.5,-2,3,2,P.a));
}
function drake(g,st,P){
  const big=st===3, ty=st===1?11:15;
  g.strokeStyle=P.b;g.lineWidth=st===1?3:4;g.lineCap="round";
  g.beginPath();g.moveTo(4,-4);g.quadraticCurveTo(12,-2,11,-(ty-2));g.stroke();
  H.E(g,11,-ty,st===1?2.2:3,st===1?2.2:3,P.a);H.E(g,10.3,-ty-.7,1,1,P.l);
  if(big)H.sym(s=>{H.T(g,[s*3,-16,s*15,-26,s*13,-10],P.s);H.T(g,[s*4,-15,s*13,-23,s*11,-11],P.a);});
  H.E(g,0,-7,st===1?6:7,st===1?6:(big?9:7),P.b);
  H.E(g,0,-5.5,st===1?3.5:4.5,st===1?4:(big?6:5),P.l);
  if(st>=2)for(let i=0;i<3;i++)H.R(g,-3,-8+i*2.5,6,.8,P.s);
  H.sym(s=>H.R(g,s*3.5-1.5,-3,3,3,P.s));
  const hy=st===1?-15:(big?-21:-18);
  if(st>=2)H.sym(s=>H.T(g,[s*2.5,hy-3,s*(big?6:4.5),hy-(big?10:8),s*4.5,hy-2],P.l));
  H.E(g,0,hy,st===1?6:6.5,st===1?5.2:5.5,P.b);
  H.E(g,0,hy+2.5,4,2.3,P.l);
  H.eyes(g,2.8,hy-1.8,P);
  H.sym(s=>H.R(g,s*1.3-.5,hy+2,1,.8,P.s));
}
function pango(g,st,P){
  const big=st===3, bry=st===1?8:(big?11:9.5), brx=st===1?9:(big?10.5:9.5), by=-bry-.5;
  if(st>=2)H.sym(s=>H.E(g,s*(brx-1),by+bry-3,2.5,3.5,P.s));
  if(st>=2)H.sym(s=>H.T(g,[s*2,by-bry+1.5,s*(big?6:4),by-bry-(big?6:3),s*5,by-bry+2.5],P.s));
  H.E(g,0,by,brx,bry,P.b);
  const rows=st===1?3:4;
  for(let r=0;r<rows;r++){const y=by-bry+3+r*(bry*1.5/rows);for(let x=-brx+2+(r%2)*2;x<brx-2;x+=4)H.T(g,[x,y,x+2,y+2.5,x+4,y],P.s);}
  H.E(g,0,by+bry*.28,brx*.55,bry*.45,P.l);
  const ey=by+bry*.1;
  H.eyes(g,2.6,ey-1,P);
  H.E(g,0,ey+2.6,1.3,.9,P.o);
  if(big){H.E(g,0,ey+6.2,2.6,2.6,P.a);H.R(g,-.8,ey+5.4,1.6,2.8,P.o);}
  H.sym(s=>H.R(g,s*4-1.5,-2,3,2,P.s));
}
function slime(g,st,P){
  const blob=(x,y,r,c,hl)=>{H.E(g,x,y,r,r*.85,c);H.T(g,[x-r*.55,y-r*.6,x,y-r*1.4,x+r*.55,y-r*.6],c);H.E(g,x-r*.38,y-r*.35,r*.25,r*.2,hl);};
  if(st===1){blob(0,-7,7,P.b,P.l);g.save();g.beginPath();g.rect(0,-20,10,20);g.clip();blob(0,-7,7,P.a,"#ffd6ea");g.restore();}
  else if(st===2){blob(5.5,-6,5,P.a,"#ffd6ea");blob(-2,-9,8.5,P.b,P.l);}
  else{blob(-8.5,-6,5.5,P.a,"#ffd6ea");blob(8.5,-6,5.5,"#f6c945","#fff1b0");blob(0,-11,10,P.b,P.l);
    H.sym(s=>H.E(g,s*12.5,-21,1.6,1.6,P.l));
    H.sym(s=>H.T(g,[s*1,-22,s*3,-27,s*4.5,-21.5],"#f6c945"));H.T(g,[-1,-22,0,-28,1,-22],"#f6c945");}
  const ey=st===1?-8.5:(st===2?-11:-13), ex=st===3?3.4:2.6, cx=st===2?-2:0;
  H.sym(s=>{H.R(g,cx+s*ex-1,ey,2,2.4,P.o);H.R(g,cx+s*ex-1,ey,1,1,"#fff");});
  H.R(g,cx-1.5,ey+3.5,3,.9,P.o);
}
function golem(g,st,P){
  if(st===1){H.E(g,0,-7,8,7,P.b);H.E(g,-3,-10,2.5,1.6,P.l);H.T(g,[-1,-13,0,-17.5,1.5,-13],P.a);
    [[-5,-5],[4,-9]].forEach(([x,y])=>H.R(g,x,y,1.4,1,P.s));
    H.sym(s=>H.R(g,s*2.6-1,-8,2,2,P.o));H.R(g,-1.5,-4.5,3,.8,P.o);return;}
  const big=st===3, w=big?9.5:8, h=big?19:16;
  H.sym(s=>{H.E(g,s*(w+2),-h*.55,big?3.5:3,big?6:4.5,P.s);H.E(g,s*(w+2.5),-h*.55+(big?6:4.5),big?3:2.5,big?2.5:2,P.b);});
  H.sym(s=>H.R(g,s*(w*.45)-2,-3,4,3,P.s));
  H.R(g,-w,-h,w*2,h-2,P.b);H.T(g,[-w,-h,0,-h-(big?4:2),w,-h],P.b);
  H.R(g,-w+1.5,-h+1.5,2.5,h-6,P.l);
  [[-w+5,-h+9],[w-6,-h+13],[-2,-6]].forEach(([x,y])=>H.R(g,x,y,2,1,P.s));
  H.sym(s=>H.R(g,s*3.4-1.5,-h+5,3,2,P.a));
  if(big){H.R(g,-1,-h+10,2,6,P.a);H.R(g,-3,-h+12,6,1.2,P.a);
    H.sym(s=>H.T(g,[s*2,-h-3,s*4,-h-8.5,s*6,-h-2],P.a));H.T(g,[-1.5,-h-3,0,-h-10.5,1.5,-h-3],P.l);}
  else H.T(g,[-1.5,-h-1,0,-h-6,1.5,-h-1],P.a);
}
function deer(g,st,P){
  const big=st===3, hy=st===1?-15:(big?-19:-17);
  if(st>=2){g.strokeStyle=P.a;g.lineWidth=1.3;g.lineCap="round";
    H.sym(s=>{g.beginPath();g.moveTo(s*2.5,hy-4);g.lineTo(s*(big?8:6),hy-(big?11:8));
      g.moveTo(s*(big?5:4),hy-(big?7.5:6));g.lineTo(s*(big?4:3.5),hy-(big?11:9));
      if(big){g.moveTo(s*7,hy-9.5);g.lineTo(s*10,hy-10);}g.stroke();});
    if(big)H.sym(s=>{H.E(g,s*10.5,hy-11,1.6,1.2,"#9bd65a");H.E(g,s*4,hy-12,1.4,1.1,"#9bd65a");});}
  else{H.E(g,0,hy-5.5,1.1,1.8,P.s);H.E(g,1.5,hy-6.4,1.3,.8,"#9bd65a");}
  H.E(g,0,-7,st===1?6.5:7,st===1?6:7,P.b);
  H.E(g,0,-5,3.5,4,P.l);
  [[-4.5,-9],[3.5,-8.5],[-3.5,-5]].forEach(([x,y])=>H.R(g,x,y,1.4,1.4,P.l));
  H.sym(s=>H.R(g,s*3-1,-3,2,3,P.s));
  H.sym(s=>{H.E(g,s*6,hy-2,3.4,1.6,P.b,s*-.5);H.E(g,s*6,hy-2,2,.8,P.l,s*-.5);});
  H.E(g,0,hy,5,5,P.b);
  H.E(g,0,hy+2.6,2.8,2.2,P.l);
  H.R(g,-.8,hy+2,1.6,1.1,P.o);
  H.eyes(g,2.4,hy-1.5,P);
  if(st>=2){H.R(g,-5,hy+4.5,10,1.6,P.s);H.sym(s=>H.E(g,s*3,hy+5.5,1.3,1,"#9bd65a"));}
  if(big){H.R(g,3,-11,5,6,P.a);H.R(g,3.8,-10.2,3.4,4.4,"#fff3d6");H.R(g,4.3,-9,2.4,.6,P.s);H.R(g,4.3,-7.6,2.4,.6,P.s);}
}
function bird(g,st,P){
  const big=st===3;
  if(st>=2)H.sym(s=>{H.T(g,[s*4,-12,s*(big?15:11),big?-20:-15,s*(big?13:9),-5],P.s);H.T(g,[s*5,-11,s*(big?13:10),big?-17:-12,s*(big?11:8),-6],P.b);});
  if(big)H.T(g,[-3,-2,0,1,3,-2],P.s);
  const r=st===1?7:(big?8:7.5), by=st===1?-7.5:(big?-10.5:-9);
  H.E(g,0,by,r,r*(big?1.15:1),P.b);
  H.E(g,0,by+r*.42,r*.6,r*.5,P.l);
  const ey=by-r*.25;
  H.eyes(g,2.8,ey-1,P);
  H.T(g,[-1.6,ey+1.8,1.6,ey+1.8,0,ey+4.2],P.a);
  if(st===1)H.T(g,[-1,by-r+.5,.5,by-r-3,1.5,by-r+.5],P.s);
  else H.sym(s=>H.T(g,[s*.5,by-r+1,s*(big?3:2),by-r-(big?7:4),s*2.5,by-r+1.5],P.a));
  g.strokeStyle=P.a;g.lineWidth=1;g.beginPath();g.moveTo(-r*.7,by-r*.3);g.lineTo(r*.5,by+r*.6);g.stroke();
  if(st>=2){H.R(g,r*.2,by+r*.4,big?5:4,big?4:3,P.a);H.R(g,r*.2,by+r*.4,big?5:4,1,"#c77d10");}
  H.sym(s=>H.R(g,s*2.5-1,-2,2,2,P.a));
}

const SPECIES = {
  scout:{names:["SNIFFIT","TRACKIT","PATHFOX"],kind:"Trail",types:["WIND","SEARCH"],draw:fox,
    pal:{o:"#2a1606",b:"#f0892e",s:"#bf5a17",l:"#ffe3bd",a:"#2fc2b5"}},
  qc:{names:["PEEPLET","LENSOWL","AUDITOWL"],kind:"Inspector",types:["LENS","PSYCHIC"],draw:owl,
    pal:{o:"#1f1238",b:"#8a6bd1",s:"#5d43a3",l:"#dccfff",a:"#ffcf3f"}},
  modeler:{names:["SIGMITE","REGRESAUR","BAYESDRAKE"],kind:"Model",types:["CALC","FIRE"],draw:drake,
    pal:{o:"#2b0b08",b:"#e2493b",s:"#a52a1f",l:"#ffd3a6",a:"#3fd6cf"}},
  gate_a:{names:["SCALEPIN","PLATEOLIN","BULWARKIN"],kind:"Gatekeeper",types:["STEEL","CRITIC"],draw:pango,
    pal:{o:"#161c26",b:"#8d9db3",s:"#5b6b82",l:"#dce4ee",a:"#f6c945"}},
  integration:{names:["BLOBMIX","FUSOO","MERGEON"],kind:"Fusion",types:["FUSION","WATER"],draw:slime,
    pal:{o:"#0b2b26",b:"#3cc3a5",s:"#1f8a74",l:"#c2fff2",a:"#ff7ab8"}},
  gate_b:{names:["PEBBLOCK","BOULDRON","MONOLEM"],kind:"Monolith",types:["ROCK","CRITIC"],draw:golem,
    pal:{o:"#251a0d",b:"#b48c5c",s:"#7b5a36",l:"#ecd7ae",a:"#62d2ff"}},
  interpreter:{names:["FAWNOTE","SCROLLSTAG","TOMELEER"],kind:"Lore",types:["GRASS","LORE"],draw:deer,
    pal:{o:"#15240a",b:"#80ae4d",s:"#4f7d2b",l:"#ecf7cf",a:"#c98a3c"}},
  handoff:{names:["PARCELET","POSTWING","DELIVERION"],kind:"Courier",types:["FLYING","POST"],draw:bird,
    pal:{o:"#0d1d38",b:"#4a90e2",s:"#2b5ea6",l:"#e5f1ff",a:"#ffb43a"}},
};
const TYPEC = {WIND:"#9fe0d6",SEARCH:"#f5b779",LENS:"#c9b6ff",PSYCHIC:"#f99cc4",CALC:"#9cc4ff",FIRE:"#ff9d76",STEEL:"#c6d0de",
  CRITIC:"#ff8f8f",FUSION:"#7fe8cf",WATER:"#8dbcff",ROCK:"#d8b783",GRASS:"#a6dd84",LORE:"#ecd08a",FLYING:"#bcd6ff",POST:"#ffd08a"};
const GATE_DESC = {
  gate_a:"Gate A: Antigravity and Codex independently review the frozen Stage 2 evidence. Tier A deterministic checks can never be overruled, and a Tier A block does not use up a review round.",
  gate_b:"Gate B: independent review of the Stage 3 integration, including every upstream run's approval and primary table.",
};

const hex = h => [1,3,5].map(i => parseInt(h.slice(i,i+2),16));
function crisp(g, W, outline, sil){
  const im = g.getImageData(0,0,W,W), d = im.data, op = new Uint8Array(W*W);
  for(let i=0;i<W*W;i++){ if(d[i*4+3]>=110){op[i]=1;d[i*4+3]=255;} else d[i*4+3]=0; }
  const [r,gg,b] = hex(outline);
  for(let y=0;y<W;y++) for(let x=0;x<W;x++){
    const i=y*W+x; if(op[i]) continue;
    if((x>0&&op[i-1])||(x<W-1&&op[i+1])||(y>0&&op[i-W])||(y<W-1&&op[i+W])){d[i*4]=r;d[i*4+1]=gg;d[i*4+2]=b;d[i*4+3]=255;}
  }
  if(sil) for(let i=0;i<W*W;i++) if(d[i*4+3]){d[i*4]=30;d[i*4+1]=33;d[i*4+2]=48;}
  g.putImageData(im,0,0);
}
const CACHE = {};
function sprite(key, st, mode=""){
  const id = key+st+mode; if(CACHE[id]) return CACHE[id];
  const c = document.createElement("canvas"); c.width = c.height = 32;
  const g = c.getContext("2d"), sp = SPECIES[key];
  g.save(); g.translate(16,31); const s=[.64,.82,1][st-1]; g.scale(s,s); sp.draw(g,st,sp.pal); g.restore();
  crisp(g, 32, sp.pal.o, mode==="sil");
  return CACHE[id] = c.toDataURL();
}
function ball(mode="red"){
  const id = "ball"+mode; if(CACHE[id]) return CACHE[id];
  const c = document.createElement("canvas"); c.width = c.height = 16; const g = c.getContext("2d");
  const circ=(r,col)=>{g.fillStyle=col;g.beginPath();g.arc(8,8,r,0,Math.PI*2);g.fill();};
  circ(6.6,"#ffffff"); g.save(); g.beginPath(); g.rect(0,0,16,7.5); g.clip(); circ(6.6, mode==="grey"?"#9aa0ab":"#e3350d"); g.restore();
  g.fillStyle="#1f2433"; g.fillRect(1,7,14,2); circ(2.7,"#1f2433"); circ(1.6,"#ffffff");
  g.fillStyle = mode==="grey" ? "#c4c8d0" : "#ff8a6a"; g.fillRect(4,3,2,2);
  crisp(g, 16, "#1f2433", false);
  return CACHE[id] = c.toDataURL();
}

/* ---------------------------------------------------------------- run model */
let DATA = SNAP, RUN = null, SEL = null, lastSig = "", busy = false, replaying = false;
const Q = [];
const run = () => DATA && (DATA.runs.find(r => r.id === RUN) || DATA.runs[0]);
const prog = n => { const t = n.artifacts.length; return t ? n.artifacts.filter(a => a.exists).length / t : 0; };
const stageOf = n => ["locked","ready","skip"].includes(n.status) ? 0 : n.status === "done" ? 3 : n.status === "test" ? 2 : (prog(n) >= .5 ? 2 : 1);
const nameOf = (n, st) => SPECIES[n.key].names[Math.max(1, st) - 1];
const lastOut = r => { let k = -1; r.nodes.forEach((n, i) => { if (stageOf(n) > 0) k = i; }); return k; };
function turnOf(r){
  const i = r.nodes.findIndex(n => n.status === "active" || n.status === "blocked");
  if (i >= 0) return i;
  const last = lastOut(r);
  return r.nodes.findIndex((n, k) => n.status === "ready" && k > last);
}
const COND = {active:"WORKING",done:"CLEARED",test:"MOCK PASS",blocked:"BLOCKED",skip:"NOT NEEDED",ready:"UP NEXT",locked:"IN BALL"};
const cond = (n, r) => (n.status === "ready" && r.nodes.indexOf(n) < lastOut(r)) ? "NOT PLAYED" : COND[n.status] || n.status;
const levelOf = (st, p) => st ? Math.round(5 + p * 40 + (st === 3 ? 5 : 0)) : "--";
const firstBlock = n => n.weak.errors[0] || (n.last_event && n.last_event.msg) || "Check its dex entry.";
const describe = n => GATE_DESC[n.key] || n.agent.description || "";

/* ---------------------------------------------------------------- rendering */
let typeTimer;
function say(t, instant){
  const el = $("#dialog .txt"); clearInterval(typeTimer);
  if (instant || REDUCED) { el.textContent = t; return; }
  el.textContent = ""; let i = 0;
  typeTimer = setInterval(() => { el.textContent = t.slice(0, ++i); if (i >= t.length) clearInterval(typeTimer); }, 16);
}
function flash(){ const f = $("#flash"); f.classList.add("on"); setTimeout(() => f.classList.remove("on"), 60); }
function hud(n, r, show){
  const h = $("#hud");
  if (!n) {
    const s = r.stats || {};
    h.innerHTML = `<div class="hrow"><span class="hn px">TEAM</span><span class="lv px">${r.cleared}/${r.playable}</span></div>
      <div class="hs">${esc(r.label)} · <b>${r.fixture ? "MOCK REVIEWS" : "LIVE REVIEWS"}</b></div>
      <div class="hs">${s.samples ? `${s.samples} samples · ` : ""}${s.tested ? `${Number(s.tested).toLocaleString()} tested · ` : ""}${s.fdr != null ? `FDR&lt;0.05: ${Number(s.fdr).toLocaleString()}` : ""}</div>`;
    return;
  }
  // During a replay the creature on the field may be an earlier stage than the real one.
  const real = stageOf(n), early = show != null && show < real, st = early ? show : real;
  const total = n.artifacts.length, p = early ? show / 3 : prog(n);
  const done = early ? Math.round(p * total) : n.artifacts.filter(a => a.exists).length;
  const cls = p >= .5 ? "" : p >= .2 ? "mid" : "low";
  h.innerHTML = `<div class="hrow"><span class="hn px">${st ? nameOf(n, st) : "?????"}</span><span class="lv px">Lv${levelOf(st, p)}</span></div>
    <div class="hs">${esc(n.role)} · <b>${early ? "WORKING" : cond(n, r)}</b></div>
    <div class="bar" title="Job files written"><span>JOB</span><i><em class="${cls}" style="width:${Math.round(p * 100)}%"></em></i></div>
    <div class="hs">${done}/${total} job files · stage ${st}/3</div>`;
}
function setScene(r){
  const ti = turnOf(r), mon = $("#mon"), b = $("#ballimg"), lu = $("#lineup");
  lu.innerHTML = ""; b.className = "ball hidden"; mon.className = "mon hidden";
  if (ti < 0) {
    const out = r.nodes.filter(n => stageOf(n) > 0);
    lu.innerHTML = out.map(n => { const st = stageOf(n); return `<img src="${sprite(n.key, st)}" alt="${nameOf(n, st)}" title="${nameOf(n, st)} (${esc(n.role)})">`; }).join("");
    hud(null, r);
    const mock = out.filter(n => n.status === "test").length;
    say(mock ? `${mock} member(s) passed only mock reviews, so they stay one stage short.`
             : `Run cleared! ${out.filter(n => stageOf(n) === 3).length} agents reached their final form.`, true);
    return;
  }
  const n = r.nodes[ti], st = stageOf(n);
  hud(n, r);
  if (st === 0) { b.src = ball(); b.className = "ball idle"; say(`Next up: ${n.role}. ${nameOf(n, 1)} is waiting in its ball.`, true); return; }
  mon.src = sprite(n.key, st); mon.className = "mon " + (n.status === "blocked" ? "hurt" : "idle");
  say(n.status === "blocked" ? `${nameOf(n, st)} is BLOCKED! ${firstBlock(n)}` : `${nameOf(n, st)} is working: ${n.facts[0] || n.title}.`, true);
}
function renderSlots(){
  const cur = run();
  $("#slots").innerHTML = DATA.runs.map(r => `<button class="slot" type="button" aria-pressed="${r.id === cur.id}" data-id="${esc(r.id)}">
    <b>${esc(r.label)}</b>${esc(r.date)} · ${r.cleared}/${r.playable} cleared<span class="tag ${r.fixture ? "t-mock" : "t-live"}">${r.fixture ? "MOCK" : "LIVE"}</span></button>`).join("");
  document.querySelectorAll(".slot").forEach(el => el.onclick = () => { if (el.dataset.id === RUN) return; RUN = el.dataset.id; SEL = null; Q.length = 0; renderAll(); intro(); });
}
function renderTeam(){
  const r = run(), ti = turnOf(r);
  $("#teamcount").textContent = `${r.nodes.filter(n => stageOf(n) === 3).length}/${r.playable} final form`;
  $("#team").innerHTML = r.nodes.map((n, k) => {
    const st = stageOf(n), c = cond(n, r);
    const img = st ? sprite(n.key, st) : ball(n.status === "skip" || c === "NOT PLAYED" ? "grey" : "red");
    const cls = [n.status, k === ti ? "turn" : "", c === "NOT PLAYED" ? "notplayed" : ""].join(" ");
    return `<button class="mem ${cls}" type="button" role="tab" aria-selected="${n.key === SEL}" data-k="${n.key}" title="${esc(n.role)}">
      <img src="${img}" alt=""><div class="nm">${st ? nameOf(n, st) : "?????"}</div>
      <div class="pips" aria-label="stage ${st} of 3">${[1,2,3].map(x => `<span class="${x <= st ? "on" : ""}"></span>`).join("")}</div>
      <div class="cond">${c}</div></button>`;
  }).join("");
  document.querySelectorAll(".mem").forEach(el => el.onclick = () => selectNode(el.dataset.k));
}
function renderDex(){
  const r = run(); const n = r.nodes.find(x => x.key === SEL) || r.nodes[Math.max(0, turnOf(r))];
  const sp = SPECIES[n.key], st = stageOf(n), idx = r.nodes.indexOf(n) + 1, a = n.agent || {};
  const strip = [1,2,3].map(k => `<figure><img src="${sprite(n.key, k, k <= st ? "" : "sil")}" alt=""><figcaption>${k <= st ? sp.names[k-1] : "?????"}</figcaption></figure>`).join(`<span class="arrow">&rsaquo;</span>`);
  const errs = n.weak.errors.map(e => `<li class="err">${esc(e)}</li>`).join("") + n.weak.warnings.map(w => `<li class="warn">${esc(w)}</li>`).join("");
  $("#dex").innerHTML = `
    <div class="dexhead"><img class="big" src="${sprite(n.key, Math.max(st, 1), st ? "" : "sil")}" alt="${st ? nameOf(n, st) : "Unknown creature"}">
      <div><div class="no">No.${String(idx).padStart(3, "0")}</div><div class="dexname px">${st ? nameOf(n, st) : "?????"}</div>
      <div class="kind">The ${sp.kind} Agent · ${esc(n.role)}</div>
      <div class="types">${sp.types.map(t => `<span class="type" style="background:${TYPEC[t]}">${t}</span>`).join("")}</div>
      <div class="meta">${esc(a.model || "script")} · effort ${esc(a.effort || "-")} · ${esc(n.title)} · ${cond(n, r)}</div></div></div>
    <div class="evo" aria-label="Evolution line">${strip}</div>
    ${n.status === "test" ? `<p class="desc warn">Passed a mock review only: a live review is needed to reach ${sp.names[2]}.</p>` : ""}
    <p class="desc">${esc(describe(n))}</p>
    ${n.facts.length ? `<h3>FIELD NOTES</h3><ul>${n.facts.map(f => `<li>${esc(f)}</li>`).join("")}</ul>` : ""}
    <h3>JOB FILES ${n.artifacts.filter(x => x.exists).length}/${n.artifacts.length}</h3>
    <ul class="arts">${n.artifacts.map(x => `<li class="${x.exists ? "ok" : ""}">${x.exists ? "&#10003;" : "&middot;"} ${esc(x.path)}</li>`).join("")}</ul>
    ${errs ? `<h3>WEAK SPOTS</h3><ul>${errs}</ul>` : ""}`;
}
function renderLog(){
  const r = run(), byRole = Object.fromEntries(r.nodes.map(n => [n.role, n]));
  $("#question").textContent = r.question ? `Quest: ${r.question}` : "";
  $("#logcount").textContent = `${r.log.length} events`;
  $("#log").innerHTML = r.log.slice(0, 60).map(e => {
    const n = byRole[e.role], who = n ? (stageOf(n) ? nameOf(n, stageOf(n)) : n.role) : e.role;
    return `<li><time>${esc((e.ts || "").slice(5, 16).replace("T", " "))}</time> <b>${esc(who)}</b> ${esc(e.msg || e.event)}</li>`;
  }).join("") || "<li>No events yet.</li>";
}
function selectNode(key){ SEL = key; renderTeam(); renderDex(); }
function renderAll(){ renderSlots(); renderTeam(); renderDex(); renderLog(); }

/* ---------------------------------------------------------------- animations */
function enqueue(fn){ Q.push(fn); if (!busy) pump(); }
async function pump(){ busy = true; while (Q.length) { try { await Q.shift()(); } catch (e) { console.error(e); } } busy = false; }
async function release(n, st){
  const b = $("#ballimg"), mon = $("#mon"); $("#lineup").innerHTML = "";
  mon.className = "mon hidden"; hud(n, run(), st); SEL = n.key; renderTeam(); renderDex();
  say(`${n.role} sends out ${nameOf(n, st)}!`);
  b.src = ball(); b.className = "ball throw"; await sleep(750);
  b.className = "ball wobble"; await sleep(620);
  flash(); b.className = "ball hidden";
  mon.src = sprite(n.key, st); mon.className = "mon appear"; await sleep(800);
  mon.className = "mon " + (n.status === "blocked" ? "hurt" : "idle");
}
async function evolve(n, a, b){
  const mon = $("#mon"), A = sprite(n.key, a), B = sprite(n.key, b);
  $("#lineup").innerHTML = ""; $("#ballimg").className = "ball hidden";
  hud(n, run(), a); mon.src = A; mon.className = "mon idle";
  say(`What? ${nameOf(n, a)} is evolving!`); await sleep(700);
  mon.className = "mon glow"; let d = 300;
  for (let i = 0; i < 10; i++) { mon.src = i % 2 ? B : A; await sleep(d); d = Math.max(70, d * .78); }
  mon.src = B; flash(); mon.className = "mon appear"; hud(n, run(), b);
  say(`${nameOf(n, a)} evolved into ${nameOf(n, b)}!`); await sleep(1300);
  mon.className = "mon idle";
}
async function recall(n, st){
  const mon = $("#mon"); say(`${nameOf(n, st)}, return! ${cond(n, run())}.`); await sleep(500);
  mon.className = "mon recall"; await sleep(560); mon.className = "mon hidden";
}
async function replay(){
  const r = run(); replaying = true; $("#replay").disabled = true;
  try {
    for (const n of r.nodes) {
      const fin = stageOf(n); if (!fin) continue;
      const gone = () => run() !== r;  // the user switched runs mid-replay
      await release(n, 1); if (gone()) return;
      if (fin >= 2) { await evolve(n, 1, 2); if (gone()) return; }
      if (fin === 3) { await evolve(n, 2, 3); if (gone()) return; }
      if (n.status === "blocked") { say(`${nameOf(n, fin)} is BLOCKED! ${firstBlock(n)}`); await sleep(1800); break; }
      if (n.status === "active") { say(`${nameOf(n, fin)} is still working.`); await sleep(1400); break; }
      if (n.status === "test") { say(`${nameOf(n, fin)} only passed a mock review, so it cannot fully evolve.`); await sleep(1700); }
      await recall(n, fin);
      if (gone()) return;
    }
  } finally { replaying = false; $("#replay").disabled = false; }
  setScene(run()); renderTeam(); renderDex();
}
function intro(){
  const r = run(); setScene(r);
  const ti = turnOf(r);
  if (ti >= 0 && stageOf(r.nodes[ti]) > 0) { const n = r.nodes[ti]; enqueue(() => release(n, stageOf(n))); }
}
function diff(prev, r){
  const pm = Object.fromEntries(prev.nodes.map(n => [n.key, n]));
  let changed = false;
  r.nodes.forEach(n => {
    const p = pm[n.key]; if (!p) return;
    const a = stageOf(p), b = stageOf(n);
    if (a === 0 && b > 0) { changed = true; enqueue(() => release(n, b)); }
    else if (b > a && a > 0) { changed = true; for (let s = a; s < b; s++) enqueue(() => evolve(n, s, s + 1)); }
    else if (n.status === "blocked" && p.status !== "blocked") {
      changed = true;
      enqueue(async () => { hud(n, run()); const m = $("#mon"); m.src = sprite(n.key, Math.max(b, 1)); m.className = "mon hurt"; say(`${nameOf(n, b)} is BLOCKED! ${firstBlock(n)}`); await sleep(1600); });
    }
  });
  if (changed || turnOf(prev) !== turnOf(r)) enqueue(async () => { setScene(run()); });
}

/* ---------------------------------------------------------------- data */
function setLive(mode){ const l = $("#live"); l.className = "live " + (mode === "on" ? "" : mode); l.querySelector("span").textContent = {on:"LIVE",off:"OFFLINE",snap:"SNAPSHOT"}[mode]; }
async function poll(){
  try {
    const res = await fetch("/api/state", {cache: "no-store"}); const d = await res.json(); setLive("on");
    const sig = JSON.stringify(d.runs); if (sig === lastSig) return;
    const first = !lastSig, prev = run(); lastSig = sig; DATA = d;
    if (!DATA.runs.find(x => x.id === RUN)) RUN = DATA.runs[0] && DATA.runs[0].id;
    if (!DATA.runs.length) { say("No runs yet. Start a pipeline run and this field fills in.", true); return; }
    renderAll();
    if (first) intro(); else if (prev && prev.id === run().id && !replaying) diff(prev, run());
  } catch (e) { setLive("off"); }
}
$("#logo").src = ball();
$("#replay").onclick = () => { if (!busy && DATA && DATA.runs.length) { Q.length = 0; enqueue(replay); } };
if (SNAP) { setLive("snap"); RUN = SNAP.runs[0] && SNAP.runs[0].id; if (RUN) { renderAll(); intro(); } }
else { poll(); setInterval(poll, 3000); }
</script>
</body>
</html>
"""


if __name__ == "__main__":
    sys.exit(main())
