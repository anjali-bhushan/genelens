"""Animated DNA double helix with a lens on the defective base pair, zooming into the sequence.

helix_zoom_html(...) returns a self-contained HTML/JS block for streamlit.components.v1.html.
"""
import html
import json

COMP = {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N", "-": "-"}
# base colours on a dark background (fluorescent dye palette)
DYE = {"A": "#3DDC84", "C": "#4C9BFF", "G": "#F5B841", "T": "#FF5A5F", "N": "#9AA7AD", "-": "#5B6B70"}


def _comp(seq: str) -> str:
    return "".join(COMP.get(b, "N") for b in seq)


def helix_zoom_html(left: str, ref: str, alt: str, right: str, *, gene: str, where: str,
                    codon_change: str | None = None, aa_change: str | None = None,
                    verdict: str = "", verdict_colour: str = "#FF5A5F", height: int = 560) -> str:
    clean = lambda x: "".join(c for c in (x or "").upper() if c in "ACGTN-")
    left, right = clean(left)[-10:], clean(right)[:10]
    ref, alt = clean(ref) or "-", clean(alt) or "-"
    # patient strand used for the ladder: flank + alt + flank (pad indels so columns line up)
    width = max(len(ref), len(alt), 1)
    alt_cells = list(alt.ljust(width, "-")) if alt != "-" else ["-"] * width
    ref_cells = list(ref.ljust(width, "-")) if ref != "-" else ["-"] * width
    cells = [{"b": b, "c": COMP.get(b, "N"), "d": False} for b in left]
    cells += [{"b": a, "c": COMP.get(a, "N"), "d": True, "was": r} for a, r in zip(alt_cells, ref_cells)]
    cells += [{"b": b, "c": COMP.get(b, "N"), "d": False} for b in right]
    data = {"cells": cells, "dye": DYE, "accent": verdict_colour}

    facts = []
    if codon_change:
        facts.append(f"<div><span>Codon</span><b>{html.escape(codon_change)}</b></div>")
    if aa_change:
        facts.append(f"<div><span>Protein</span><b>{html.escape(aa_change)}</b></div>")
    facts.append(f"<div><span>DNA</span><b>{html.escape(ref)} → {html.escape(alt)}</b></div>")
    if verdict:
        facts.append(f'<div><span>Verdict</span><b class="v" style="color:{verdict_colour}">{html.escape(verdict)}</b></div>')

    return f"""
<!doctype html><html><head><meta charset="utf-8">
<link href="https://fonts.googleapis.com/css2?family=IBM+Plex+Mono:wght@400;600&family=IBM+Plex+Sans:wght@400;600;700&display=swap" rel="stylesheet">
<style>
  :root {{ --bg:#071B22; --panel:#0C2730; --line:#1E4250; --txt:#E6F1F0; --mut:#8FA8AD; --acc:{verdict_colour}; }}
  * {{ box-sizing:border-box; }}
  body {{ margin:0; background:transparent; font-family:'IBM Plex Sans',system-ui,sans-serif; color:var(--txt); }}
  .wrap {{ background:radial-gradient(120% 140% at 50% 0%, #0F3442 0%, var(--bg) 60%); border-radius:18px;
           padding:22px 24px 20px; position:relative; overflow:hidden; }}
  .head {{ display:flex; justify-content:space-between; align-items:baseline; gap:1rem; flex-wrap:wrap; }}
  .head h3 {{ margin:0; font-size:1.25rem; font-weight:700; letter-spacing:-.01em; }}
  .head p {{ margin:0; color:var(--mut); font-size:.92rem; }}
  canvas {{ display:block; width:100%; height:190px; margin-top:6px; }}
  svg.funnel {{ display:block; width:100%; height:46px; }}
  .zoom {{ background:var(--panel); border:1px solid var(--line); border-radius:14px; padding:14px 10px 12px;
           overflow-x:auto; }}
  .ladder {{ display:flex; justify-content:center; gap:4px; min-width:max-content; margin:0 auto; }}
  .col {{ display:flex; flex-direction:column; align-items:center; width:34px; font-family:'IBM Plex Mono',monospace; }}
  .col .b {{ font-size:1.15rem; font-weight:600; height:30px; line-height:30px; }}
  .col .bond {{ width:3px; height:30px; border-radius:2px; opacity:.55; }}
  .col.def {{ background:rgba(255,255,255,.04); border-radius:10px; outline:2px solid var(--acc);
              box-shadow:0 0 22px -4px var(--acc); position:relative; padding:2px 0 6px; width:58px; }}
  .col.def .bond {{ opacity:1; background:var(--acc) !important; }}
  .was {{ font-size:.72rem; color:var(--mut); height:18px; text-decoration:line-through; }}
  .now {{ font-size:.72rem; color:var(--acc); height:18px; font-weight:600; }}
  .strand {{ display:flex; justify-content:space-between; color:var(--mut); font-size:.75rem; margin:2px 6px 6px;
             font-family:'IBM Plex Mono',monospace; }}
  .facts {{ display:flex; flex-wrap:wrap; gap:.6rem 2rem; margin-top:14px; }}
  .facts div {{ display:flex; flex-direction:column; }}
  .facts span {{ color:var(--mut); font-size:.78rem; }}
  .facts b {{ font-size:1.1rem; font-family:'IBM Plex Mono',monospace; }}
  .facts b.v {{ font-family:'IBM Plex Sans',sans-serif; font-weight:700; }}
</style></head><body>
<div class="wrap">
  <div class="head"><h3>{html.escape(gene)}</h3><p>{html.escape(where)}</p></div>
  <canvas id="hx"></canvas>
  <svg class="funnel" viewBox="0 0 1000 46" preserveAspectRatio="none">
    <defs><linearGradient id="fg" x1="0" y1="0" x2="0" y2="1">
      <stop offset="0" stop-color="{verdict_colour}" stop-opacity=".45"/><stop offset="1" stop-color="{verdict_colour}" stop-opacity=".04"/></linearGradient></defs>
    <path id="fp" d="M470 0 L530 0 L1000 46 L0 46 Z" fill="url(#fg)"/>
  </svg>
  <div class="zoom">
    <div class="strand"><span>5′ patient strand</span><span>3′</span></div>
    <div class="ladder" id="ladder"></div>
    <div class="strand"><span>3′ partner strand</span><span>5′</span></div>
  </div>
  <div class="facts">{''.join(facts)}</div>
</div>
<script>
const D = {json.dumps(data)};
const cv = document.getElementById('hx'), ctx = cv.getContext('2d');
const reduce = window.matchMedia('(prefers-reduced-motion: reduce)').matches;
function size() {{ const r = devicePixelRatio || 1; cv.width = cv.clientWidth * r; cv.height = cv.clientHeight * r; ctx.setTransform(r,0,0,r,0,0); }}
size(); addEventListener('resize', size);
const N = 34;                       // rungs drawn across the canvas
const defIdx = Math.floor(N / 2);   // the defect sits under the lens, centre of the view
const seq = []; for (let i = 0; i < N; i++) {{
  const k = (i - defIdx + D.cells.findIndex(c => c.d) + D.cells.length * 4) % D.cells.length;
  seq.push(D.cells[k]); }}
function draw(t) {{
  const w = cv.clientWidth, h = cv.clientHeight, mid = h / 2, amp = h * 0.34;
  ctx.clearRect(0, 0, w, h);
  const step = w / (N + 1), ph = t * 0.0011;
  const pts = [];
  for (let i = 0; i < N; i++) {{
    const x = step * (i + 1), a = i * 0.52 + ph;
    pts.push({{x, y1: mid + amp * Math.sin(a), y2: mid - amp * Math.sin(a), z: Math.cos(a), c: seq[i], i}});
  }}
  // rungs first (behind), then backbones
  for (const p of pts) {{
    const isDef = p.i === defIdx;
    const g = ctx.createLinearGradient(p.x, p.y1, p.x, p.y2);
    g.addColorStop(0, isDef ? D.accent : D.dye[p.c.b] || '#9aa');
    g.addColorStop(1, isDef ? D.accent : D.dye[p.c.c] || '#9aa');
    ctx.strokeStyle = g; ctx.globalAlpha = 0.35 + 0.5 * Math.abs(p.z);
    ctx.lineWidth = isDef ? 5 : 3; ctx.lineCap = 'round';
    if (isDef) {{ ctx.shadowColor = D.accent; ctx.shadowBlur = 18; }}
    ctx.beginPath(); ctx.moveTo(p.x, p.y1); ctx.lineTo(p.x, p.y2); ctx.stroke();
    ctx.shadowBlur = 0;
  }}
  ctx.globalAlpha = 1;
  for (const s of [1, 2]) {{
    for (let i = 0; i < pts.length - 1; i++) {{
      const a = pts[i], b = pts[i + 1], za = s === 1 ? a.z : -a.z;
      ctx.strokeStyle = s === 1 ? '#BFE7E3' : '#7FB7C9';
      ctx.globalAlpha = 0.35 + 0.6 * (za + 1) / 2; ctx.lineWidth = 2 + 2.5 * (za + 1) / 2;
      ctx.beginPath(); ctx.moveTo(a.x, s === 1 ? a.y1 : a.y2); ctx.lineTo(b.x, s === 1 ? b.y1 : b.y2); ctx.stroke();
    }}
  }}
  ctx.globalAlpha = 1;
  // lens over the defect
  const lx = step * (defIdx + 1);
  ctx.strokeStyle = D.accent; ctx.lineWidth = 2.5;
  ctx.beginPath(); ctx.arc(lx, mid, amp + 14, 0, Math.PI * 2); ctx.stroke();
  ctx.fillStyle = 'rgba(255,255,255,0.04)'; ctx.fill();
  // keep the funnel aligned with the lens
  const pct = lx / w * 1000, r = (amp + 14) / w * 1000;
  document.getElementById('fp').setAttribute('d', `M${{pct - r}} 0 L${{pct + r}} 0 L1000 46 L0 46 Z`);
  if (!reduce) requestAnimationFrame(draw);
}}
requestAnimationFrame(draw);
// magnified ladder
const L = document.getElementById('ladder');
for (const c of D.cells) {{
  const el = document.createElement('div'); el.className = 'col' + (c.d ? ' def' : '');
  const top = c.d ? `<div class="was">${{c.was === c.b ? '' : c.was}}</div>` : '<div class="was"></div>';
  el.innerHTML = top +
    `<div class="b" style="color:${{D.dye[c.b] || '#ccc'}}">${{c.b}}</div>` +
    `<div class="bond" style="background:linear-gradient(${{D.dye[c.b]}},${{D.dye[c.c]}})"></div>` +
    `<div class="b" style="color:${{D.dye[c.c] || '#ccc'}}">${{c.c}}</div>` +
    (c.d ? `<div class="now">${{c.was === '-' ? 'inserted' : (c.b === '-' ? 'deleted' : 'changed')}}</div>` : '<div class="now"></div>');
  L.appendChild(el);
}}
</script></body></html>"""
