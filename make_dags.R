# Builds two DAGs with dagitty and writes them to a standalone HTML file.
# dagitty holds the causal structure, coordinates (column = x, order within column = y)
# and the adjustment sets; the HTML/JS only draws what dagitty returns.

library(dagitty)
library(jsonlite)

out_file <- "/Users/rosamallorson/Desktop/CONRIM_Epidemiology/DAGs_28day_mortality_and_infection_symptoms.html"

# ---- answer choices, in the wording used in the variable-of-interest lists --------------
ch_water <- "tap water, shallow well, borehole, protected well/spring, well/spring (not protected), harvested rain water (collection tank), other"
ch_hw_when <- "before eat, before handle baby, before feed baby"
ch_hw <- "water, soap/water, alcohol gel sanitizer"
ch_animals <- "poultry, cows, goats, pigs, dogs, rabbits, other"
ch_twins <- "one, more than one"
ch_term <- "birthterm: term, preterm, don't know"
ch_birthplace <- "home, health centre, hospital, private hospital/clinic, roadside/on the way, traditional birth attendant (TBA), other"
ch_cord <- "water, saline water, alcohol/spirits, smearing oil/petroleum jelly, baby powder, honey, umbi-gel, saliva, ash/soot, ghee, herbs, papyrus reeds, cow dung and/or dung other animals, other"
ch_symptoms <- "infant_symptoms: temp, breathing, feeding, chest in-drawing, convulsions, fontanelle, stimulation required, no movement, skin pustules, umbilical stump, eyes, crying, other"
ch_folate <- "folic_before: before, during; folic_howlong: < 3 months, > 3 months, don't know"

N <- function(id, label, vars, form, role, col, ord, choices = NULL, who = character(), missing = FALSE, note = NULL) {
  list(id = id, label = label, vars = vars, form = form, role = role, col = col, ord = ord,
       choices = choices, who = as.list(who), missing = missing, note = note)
}

# shared exposure nodes (column 1)
exposures <- list(
  N("Water_rainy", "Sources of water in the rainy season", "watersrc_rainy, watersrc_rainy_other", "Short form", "Exposure", 1, 1, ch_water),
  N("Water_dry", "Sources of water in the dry season", "watersrc_dry, watersrc_dry_other", "Short form", "Exposure", 1, 2, ch_water),
  N("Handwash_when", "When wash hands", "handwash_when", "Short form", "Exposure", 1, 3, ch_hw_when),
  N("Handwash_with", "What use to wash hands", "handwash", "Short form", "Exposure", 1, 4, ch_hw),
  N("Latrine", "Latrine/toilet at home", "latrine", "Short form", "Exposure", 1, 5),
  N("Animals", "Animals routinely kept at home", "animals, animals_other", "Short form", "Exposure", 1, 6, ch_animals)
)
exp_ids <- vapply(exposures, `[[`, "", "id")

location <- N("Location", "Participant location",
              "participant_district, participant_subcounty, participant_parish, participant_village, village_id_selected",
              "Short form", "Confounder", 0, 1)
birthplace <- N("Birthplace", "Birth place", "birthplace, birthplace_other", "Short form", "Strong outcome predictor", 0, 2, ch_birthplace)

# ---- DAG 1: 28-day mortality -------------------------------------------------------------
nodes1 <- c(
  list(location, birthplace), exposures,
  list(
    N("Mortality28", "28-day mortality (derived from initial mortality, date of death, dob)", "alive, dod, dob", "Both forms", "Outcome", 2, 1),
    N("MatAge", "Maternal age", "not in data", "Not in data", "Strong outcome predictor", 3, 1, who = "Sarah", missing = TRUE),
    N("Parity", "Parity", "not in data", "Not in data", "Strong outcome predictor", 3, 2, who = "Sarah", missing = TRUE),
    N("Spacing", "Birth spacing", "not in data", "Not in data", "Strong outcome predictor", 3, 3, who = "Sarah", missing = TRUE),
    N("Twins", "Number babies of one, more than one", "hh_twins", "Short form", "Strong outcome predictor", 3, 4, ch_twins,
      note = "Note: may be excluded because a large percentage of infants are missing an answer for it."),
    N("GestAge", "Gestational age", "hh_monthspregnant, dob, birthterm", "Short form (dob also in follow-up form)", "Strong outcome predictor", 3, 5, ch_term, who = "Sarah"),
    N("Birthweight", "Birthweight", "weight", "Short form", "Strong outcome predictor", 3, 6, who = "Sarah"),
    N("Sex", "Sex", "sex", "Short form", "Strong outcome predictor", 3, 7),
    N("BirthDefect", "Head swellings, abnormally small head size, swellings coming out of the back",
      "encephalocele, microcephaly, backswellings", "Short form", "Strong outcome predictor", 3, 8)
  )
)
E <- function(from, to, route = NA_character_) data.frame(from = from, to = to, route = route)
edges1 <- rbind(
  do.call(rbind, lapply(exp_ids, function(x) E("Location", x))),
  do.call(rbind, lapply(exp_ids, function(x) E(x, "Mortality28"))),
  E("Location", "Birthplace"),
  E("Location", "Mortality28", "over:top"),
  E("Birthplace", "Mortality28", "under:bottom"),
  E("MatAge", "Parity"), E("Parity", "Spacing"),
  E("Twins", "GestAge"), E("GestAge", "Birthweight"), E("Sex", "Birthweight"),
  do.call(rbind, lapply(c("MatAge", "Parity", "Spacing", "Twins", "GestAge", "Birthweight", "Sex", "BirthDefect"),
                        function(x) E(x, "Mortality28")))
)

# ---- DAG 2: infant infection symptoms ----------------------------------------------------
nodes2 <- c(
  list(location), exposures,
  list(
    N("Infection", "If baby sick, baby symptoms", "sick_infant, infant_symptoms, infant_symptoms_other", "Both forms", "Outcome", 2, 1, ch_symptoms),
    N("Folate", "Folic acid supplement, when took folic supplement, how long folic acid before pregnancy",
      "folic_uptake, folic_before, folic_howlong", "Short form", "Strong outcome predictor", 3, 1, ch_folate, who = "Jessica"),
    N("Preterm", "Preterm birth (premature baby of term, preterm, don't know)", "birthterm", "Short form", "Strong outcome predictor", 3, 2,
      "term, preterm, don't know", who = "Jessica"),
    N("Birthplace2", "Birth place", "birthplace, birthplace_other", "Short form", "Strong outcome predictor", 3, 3, ch_birthplace),
    N("Cordcare", "Cord care", "cordcare, cordcare_other", "Short form", "Strong outcome predictor", 3, 4, ch_cord),
    N("Age", "Infant age at follow-up (days old)", "age_at_followup", "Follow-up form", "Strong outcome predictor", 3, 5)
  )
)
edges2 <- rbind(
  do.call(rbind, lapply(exp_ids, function(x) E("Location", x))),
  do.call(rbind, lapply(exp_ids, function(x) E(x, "Infection"))),
  E("Location", "Infection", "over:top"),
  E("Location", "Folate", "over:left"), E("Location", "Birthplace2", "over:left"), E("Location", "Cordcare", "over:left"),
  E("Folate", "Preterm"), E("Birthplace2", "Cordcare"),
  do.call(rbind, lapply(c("Folate", "Preterm", "Birthplace2", "Cordcare", "Age"), function(x) E(x, "Infection")))
)

# ---- build the dagitty objects -----------------------------------------------------------
make_dag <- function(nodes, edges, outcome) {
  ids <- vapply(nodes, `[[`, "", "id")
  latent <- ids[vapply(nodes, function(n) isTRUE(n$missing), TRUE)]
  txt <- paste0(
    "dag {\n",
    paste0(ids, collapse = "\n"), "\n",
    paste0(latent, " [latent]", collapse = "\n"), "\n",
    paste0(outcome, " [outcome]\n"),
    paste0(edges$from, " -> ", edges$to, collapse = "\n"), "\n}"
  )
  g <- dagitty(txt)
  stopifnot(isAcyclic(g))
  coordinates(g) <- list(
    x = setNames(vapply(nodes, `[[`, 0, "col"), ids),
    y = setNames(vapply(nodes, `[[`, 0, "ord"), ids)
  )
  g
}
g1 <- make_dag(nodes1, edges1, "Mortality28")
g2 <- make_dag(nodes2, edges2, "Infection")

adj_table <- function(g, nodes, outcome) {
  lab <- setNames(vapply(nodes, function(n) n$label, ""), vapply(nodes, `[[`, "", "id"))
  lapply(exp_ids, function(e) {
    s <- adjustmentSets(g, exposure = e, outcome = outcome, type = "minimal", effect = "total")
    list(exposure = unname(lab[e]),
         sets = unname(lapply(s, function(x) as.list(unname(lab[x])))))
  })
}

pack <- function(g, nodes, edges, outcome, title) {
  co <- coordinates(g)
  for (i in seq_along(nodes)) {
    id <- nodes[[i]]$id
    nodes[[i]]$x <- co$x[[id]]
    nodes[[i]]$y <- co$y[[id]]
  }
  ge <- edges(g)  # edges as stored in the dagitty object
  stopifnot(nrow(ge) == nrow(edges))
  list(title = title, nodes = nodes, edges = edges, adj = adj_table(g, nodes, outcome))
}
data <- list(
  d1 = pack(g1, nodes1, edges1, "Mortality28", "28-day mortality"),
  d2 = pack(g2, nodes2, edges2, "Infection", "Infant infection symptoms")
)
json <- toJSON(data, auto_unbox = TRUE, null = "null", na = "null")

template <- r"---(<!doctype html><html><head><meta charset="utf-8"><title>DAGs: 28-day mortality and infant infection symptoms</title>
<style>
body{font-family:-apple-system,Helvetica,Arial,sans-serif;margin:0;background:#f4f6f8;color:#1f2933}
.wrap{max-width:1560px;margin:0 auto;padding:28px}
h1{margin:0 0 4px;font-size:28px} h2{margin:34px 0 6px;font-size:22px} h3{font-size:16px;margin:18px 0 6px}
.sub{color:#52606d;margin-bottom:14px;font-size:14px}
.legend{display:flex;gap:10px;flex-wrap:wrap;align-items:center;font-size:12.5px;background:#fff;padding:10px 14px;border-radius:10px;box-shadow:0 1px 4px #0002}
.sw{display:inline-block;width:12px;height:12px;border-radius:3px;vertical-align:-1px;margin-right:4px}
.canvaswrap{background:#fff;border-radius:12px;box-shadow:0 1px 4px #0002;overflow:hidden;margin-top:10px;padding:0}
.dag{position:relative;transform-origin:0 0}
.node{position:absolute;box-sizing:border-box;background:#fff;border:2px solid #868e96;border-radius:8px;font-size:11.5px;line-height:1.35;overflow:hidden;box-shadow:0 1px 3px #0003}
.node.missing{border-style:dashed;background:#fff8f8}
.role{color:#fff;font-size:10px;font-weight:700;letter-spacing:.05em;text-transform:uppercase;padding:2px 8px}
.body{padding:5px 8px 7px}
.lab{font-weight:700;font-size:12.5px} .vn{font-family:Menlo,monospace;font-size:11px;font-weight:400;color:#323f4b}
.chips{margin:4px 0 3px}
.chip{display:inline-block;padding:1px 7px;border-radius:9px;font-size:10.5px;font-weight:700;color:#fff;margin-right:4px}
.chip.Sarah{background:#7b4fc9}.chip.Jessica{background:#d9480f}.chip.form{background:#2f80ed}.chip.follow{background:#f2994a}.chip.both{background:#27ae60}.chip.nd{background:#c0392b}
.ch{color:#323f4b} .ch b{font-weight:700} .nt{margin-top:4px;padding:3px 6px;background:#fff3bf;border-left:3px solid #f08c00;color:#5c3d00;font-weight:600} .none{color:#7b8794;font-style:italic}
svg{position:absolute;left:0;top:0;pointer-events:none}
table{border-collapse:collapse;width:100%;background:#fff;border-radius:10px;overflow:hidden;box-shadow:0 1px 4px #0002;font-size:13px}
th{background:#323f4b;color:#fff;text-align:left;padding:8px 10px} td{padding:7px 10px;border-bottom:1px solid #e4e7eb}
.note{background:#fff;border-left:5px solid #1f3a5f;padding:10px 14px;border-radius:6px;margin:10px 0;font-size:13px;line-height:1.5;box-shadow:0 1px 3px #0002}
.note ul{margin:4px 0;padding-left:20px}
.eq{background:#fff;border-left:5px solid #0b7285;border-radius:6px;padding:10px 14px;margin:10px 0;font-size:13px;box-shadow:0 1px 3px #0002}
.eq pre{font-family:Menlo,monospace;font-size:12px;line-height:1.6;margin:6px 0 0;white-space:pre-wrap}
.bul{font-size:13px;margin:8px 0;padding-left:22px}
</style></head><body><div class="wrap">
<h1>DAGs for 28-day mortality and infant infection symptoms</h1>
<div class="sub">Exposures: water source, hand washing, latrine and animals kept at home (WASH and animals). Built with dagitty in R. Each box shows the variable of interest, its variable name in parentheses, who suggested it, which form it comes from, and its answer choices as written in the variable lists.</div>
<div class="legend">
<span><span class="sw" style="background:#0b7285"></span>Exposure</span>
<span><span class="sw" style="background:#c92a2a"></span>Outcome</span>
<span><span class="sw" style="background:#343a40"></span>Confounder</span>
<span><span class="sw" style="background:#868e96"></span>Strong outcome predictor</span>
<span class="chip Sarah">(Sarah)</span><span class="chip Jessica">(Jessica)</span>
<span class="chip form">Short form</span><span class="chip follow">Follow-up form</span><span class="chip both">Both forms</span>
<span><span class="sw" style="border:2px dashed #c0392b"></span>Dashed box: not in data</span>
<span>Arrow: assumed causal effect</span></div>

<h2>DAG 1: 28-day mortality</h2><div id="c1" class="canvaswrap"></div>
<div id="a1"></div>
<ul class="bul"><li><b>Minimal sufficient adjustment set:</b> the smallest group of observed variables that blocks every confounding path between an exposure and the outcome. Here it is participant location only. The other predictors in the model are added for precision, not to remove confounding.</li></ul>
<div class="eq"><b>Example model for DAG 1</b> (logistic regression; 28-day mortality derived from alive, dod, dob)
<pre>logit P(28-day mortality = 1) = b0
   + b1*watersrc_rainy + b2*watersrc_dry + b3*handwash_when + b4*handwash + b5*latrine + b6*animals     [exposures]
   + b7*(WASH variable x animals)                                                                      [only if testing effect modification]
   + b8*participant_district/subcounty/parish/village                                                  [adjustment set]
   + b9*hh_twins + b10*hh_monthspregnant/dob/birthterm (gestational age) + b11*weight + b12*sex
   + b13*birthplace + b14*encephalocele/microcephaly/backswellings                                     [outcome predictors]</pre></div>
<div class="note"><b>Excluded from this DAG</b>
<ul>
<li>Mediators on the WASH to death pathway: sick_infant and infant_symptoms (infection symptoms), antibiotics, breastmilk and eat_drink (liquids given to the baby, including water), cordcare and traditional practices.</li>
<li>Colliders and consequences of illness or death: past_referral, referral_now, causeofdeath, deathplace and deathfacility.</li>
<li>Descendants of the birth characteristics: delivery_mode (influenced by gestational age and birthweight).</li>
<li>Number of babies (hh_twins) may be excluded, because a large percentage of infants are missing an answer for it.</li>
</ul>
<b>Assumptions to check</b>
<ul>
<li>Participant location is the only observed confounder of WASH, animals and mortality. The forms have no household income or wealth variable, so location is only a proxy and residual confounding is likely.</li>
<li>Birth characteristics are drawn as predictors of mortality, not as effects of WASH. If WASH exposure during pregnancy affects gestational age or birthweight, those become mediators and should be left out of a total-effect model.</li>
<li>Maternal age, parity and birth spacing (Sarah) are not in the data, so they cannot be adjusted for.</li>
<li>The WASH and animals interaction may be effect modification, which a DAG does not draw as a separate arrow.</li>
</ul></div>

<h2>DAG 2: Infant infection symptoms</h2><div id="c2" class="canvaswrap"></div>
<div id="a2"></div>
<div class="eq"><b>Example model for DAG 2</b> (logistic regression; infection symptoms from sick_infant and infant_symptoms)
<pre>logit P(infection symptoms = 1) = b0
   + b1*watersrc_rainy + b2*watersrc_dry + b3*handwash_when + b4*handwash + b5*latrine + b6*animals     [exposures]
   + b7*(WASH variable x animals)                                                                      [only if testing effect modification]
   + b8*participant_district/subcounty/parish/village                                                  [adjustment set]
   + b9*folic_uptake/folic_before/folic_howlong + b10*birthterm + b11*birthplace
   + b12*cordcare + b13*age_at_followup                                                                [outcome predictors]</pre></div>
<div class="note"><b>Excluded from this DAG</b>
<ul>
<li>Mediators: breastmilk and eat_drink (liquids given to the baby, including water), birthweight (on the pathway from preterm birth).</li>
<li>Colliders and consequences of illness: antibiotics, past_referral and referral_now. symptom_start_date is also left out because it is part of the outcome timing.</li>
<li>Death-related variables (causeofdeath, deathplace, deathfacility), which come after the outcome.</li>
</ul>
<b>Assumptions to check</b>
<ul>
<li>Participant location is the only observed confounder. There is no income or wealth variable in the forms.</li>
<li>Folic acid is drawn as acting on infection symptoms directly and through preterm birth (Jessica's suggestions).</li>
<li>Cord care and birth place are drawn as caused by location, with birth place influencing cord care.</li>
</ul></div>
</div>
<script>
const DATA = __DATA__;
const ROLE = {"Exposure":"#0b7285","Outcome":"#c92a2a","Confounder":"#343a40","Strong outcome predictor":"#868e96"};
const W = 250, GX = 175, LM = 24;
const esc = s => String(s).replace(/[&<>]/g, c => ({"&":"&amp;","<":"&lt;",">":"&gt;"}[c]));
function formChip(f, missing){
  if(missing) return '<span class="chip nd">Not in data</span>';
  const c = f.startsWith("Both") ? "both" : f.startsWith("Follow") ? "follow" : "form";
  return '<span class="chip ' + c + '">' + esc(f) + '</span>';
}
function render(d, host){
  const dag = document.createElement("div"); dag.className = "dag"; host.appendChild(dag);
  const xs = [...new Set(d.nodes.map(n => n.x))].sort((a,b) => a-b);
  const el = {};
  d.nodes.forEach(n => {
    const div = document.createElement("div");
    div.className = "node" + (n.missing ? " missing" : "");
    div.style.width = W + "px"; div.style.borderColor = n.missing ? "#c0392b" : ROLE[n.role];
    const who = (n.who||[]).map(w => '<span class="chip ' + w + '">(' + w + ')</span>').join("");
    const vars = n.missing ? "not in data" : n.vars;
    const ch = n.choices ? '<div class="ch"><b>Choices:</b> ' + esc(n.choices) + '</div>' : '<div class="ch none">Choices: none written out</div>';
    div.innerHTML = '<div class="role" style="background:' + (n.missing ? "#c0392b" : ROLE[n.role]) + '">' + esc(n.role) + '</div>' +
      '<div class="body"><div class="lab">' + esc(n.label) + ' <span class="vn">(' + esc(vars) + ')</span></div>' +
      '<div class="chips">' + who + formChip(n.form, n.missing) + '</div>' + ch + (n.note ? '<div class="nt">' + esc(n.note) + '</div>' : '') + '</div>';
    dag.appendChild(div); el[n.id] = {n, div, col: xs.indexOf(n.x)};
  });
  const nOver = d.edges.filter(e => (e.route||"").startsWith("over")).length;
  const nUnder = d.edges.filter(e => (e.route||"").startsWith("under")).length;
  const top = 30 + 22*nOver, bot = 30 + 22*nUnder;
  const cols = xs.map((_, i) => Object.values(el).filter(o => o.col === i).sort((a,b) => a.n.y - b.n.y));
  const colH = cols.map(c => c.reduce((s,o) => s + o.div.offsetHeight, 0) + 22*(c.length-1));
  const maxH = Math.max(...colH);
  cols.forEach((c, i) => {
    let y = top + (maxH - colH[i])/2;
    c.forEach(o => { o.x = LM + i*(W+GX); o.y = y; o.w = W; o.h = o.div.offsetHeight; y += o.h + 22;
      o.div.style.left = o.x + "px"; o.div.style.top = o.y + "px"; });
  });
  const totalW = LM*2 + xs.length*W + (xs.length-1)*GX, totalH = top + maxH + bot;
  dag.style.width = totalW + "px"; dag.style.height = totalH + "px";
  const svg = document.createElementNS("http://www.w3.org/2000/svg", "svg");
  svg.setAttribute("width", totalW); svg.setAttribute("height", totalH);
  svg.innerHTML = '<defs><marker id="ah' + host.id + '" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="#52606d"/></marker></defs>';
  dag.appendChild(svg);
  const maxBottom = top + maxH;
  const E = d.edges.map(e => ({e, s: el[e.from], t: el[e.to], r: e.route || ""}));
  // anchor allocation: spread edge endpoints along the left/right side of each box
  const slots = {};
  const reg = (o, side, idx, other) => { const k = o.n.id + "|" + side; (slots[k] = slots[k] || []).push({idx, other}); };
  E.forEach((q, i) => {
    q.kind = q.r.startsWith("over") || q.r.startsWith("under") ? q.r : (q.s.col === q.t.col ? "vert" : "horiz");
    if(q.kind === "horiz"){
      const right = q.t.col > q.s.col;
      q.sSide = right ? "R" : "L"; q.tSide = right ? "L" : "R";
      reg(q.s, q.sSide, i + "s", q.t.y + q.t.h/2); reg(q.t, q.tSide, i + "t", q.s.y + q.s.h/2);
    } else if(q.kind === "over:left"){ q.tSide = "L"; reg(q.t, "L", i + "t", -1e9); }
  });
  const anchorY = {};
  Object.keys(slots).forEach(k => {
    const o = el[k.split("|")[0]], arr = slots[k].sort((a,b) => a.other - b.other), n = arr.length;
    arr.forEach((a, j) => { anchorY[a.idx + "|" + k.split("|")[1]] = o.y + 10 + (o.h - 20) * (n === 1 ? 0.5 : j/(n-1)); });
  });
  function rpath(pts, r){
    let d = "M" + pts[0][0] + " " + pts[0][1];
    for(let i = 1; i < pts.length - 1; i++){
      const p0 = pts[i-1], p1 = pts[i], p2 = pts[i+1];
      const l1 = Math.hypot(p1[0]-p0[0], p1[1]-p0[1]), l2 = Math.hypot(p2[0]-p1[0], p2[1]-p1[1]);
      const rr = Math.min(r, l1/2, l2/2);
      const a = [p1[0] + (p0[0]-p1[0])*rr/l1, p1[1] + (p0[1]-p1[1])*rr/l1];
      const b = [p1[0] + (p2[0]-p1[0])*rr/l2, p1[1] + (p2[1]-p1[1])*rr/l2];
      d += " L" + a[0] + " " + a[1] + " Q" + p1[0] + " " + p1[1] + " " + b[0] + " " + b[1];
    }
    const last = pts[pts.length-1];
    return d + " L" + last[0] + " " + last[1];
  }
  let ko = 0, ku = 0, kl = 0;
  const lines = [];
  E.forEach((q, i) => {
    const s = q.s, t = q.t; let path;
    if(q.kind === "horiz"){
      const x1 = q.sSide === "R" ? s.x + s.w : s.x, x2 = q.tSide === "L" ? t.x - 3 : t.x + t.w + 3;
      const y1 = anchorY[i + "s|" + q.sSide], y2 = anchorY[i + "t|" + q.tSide], mx = (x1 + x2)/2;
      path = 'M' + x1 + ' ' + y1 + ' C' + mx + ' ' + y1 + ' ' + mx + ' ' + y2 + ' ' + x2 + ' ' + y2;
    } else if(q.kind === "vert"){
      const down = t.y > s.y, x = s.x + s.w/2;
      path = 'M' + x + ' ' + (down ? s.y + s.h : s.y) + ' L' + x + ' ' + (down ? t.y - 3 : t.y + t.h + 3);
    } else if(q.kind.startsWith("over")){
      const k = ko++, sx = s.x + 40 + 40*k, ly = top - 22 - 20*k, sy = s.y;
      if(q.kind === "over:top"){ path = rpath([[sx, sy], [sx, ly], [t.x + t.w/2, ly], [t.x + t.w/2, t.y - 3]], 14); }
      else { const gx = t.x - 28 - 22*(kl++), ty = anchorY[i + "t|L"]; path = rpath([[sx, sy], [sx, ly], [gx, ly], [gx, ty], [t.x - 3, ty]], 14); }
    } else {
      const k = ku++, sx = s.x + 40 + 40*k, ly = maxBottom + 24 + 20*k;
      path = rpath([[sx, s.y + s.h], [sx, ly], [t.x + t.w/2, ly], [t.x + t.w/2, t.y + t.h + 3]], 14);
    }
    lines.push('<path d="' + path + '" fill="none" stroke="#52606d" stroke-width="1.4" stroke-linejoin="round" marker-end="url(#ah' + host.id + ')" opacity="0.85"/>');
  });
  svg.insertAdjacentHTML("beforeend", lines.join(""));
  const fit = () => { const s = Math.min(1, host.clientWidth / totalW); dag.style.transform = "scale(" + s + ")"; host.style.height = (totalH*s) + "px"; };
  fit(); window.addEventListener("resize", fit);
}
function adjTable(d, host){
  let h = '<h3>Minimal sufficient adjustment sets from dagitty (total effect on ' + esc(d.title.toLowerCase()) + ')</h3><table><tr><th style="width:38%">Exposure</th><th>Adjust for</th></tr>';
  d.adj.forEach(a => {
    const sets = a.sets.length ? a.sets.map(s => s.length ? s.map(esc).join(" + ") : "nothing (no adjustment needed)") : ["no valid set from observed variables"];
    h += '<tr><td>' + esc(a.exposure) + '</td><td>' + sets.join("<br>or<br>") + '</td></tr>';
  });
  host.innerHTML = h + '</table>';
}
render(DATA.d1, document.getElementById("c1")); adjTable(DATA.d1, document.getElementById("a1"));
render(DATA.d2, document.getElementById("c2")); adjTable(DATA.d2, document.getElementById("a2"));
</script></body></html>)---"

pos <- regexpr("__DATA__", template, fixed = TRUE)
html <- paste0(substr(template, 1, pos - 1), json, substr(template, pos + 8, nchar(template)))
writeLines(html, out_file)
cat("written:", out_file, "\n")
print(adj_table(g1, nodes1, "Mortality28")[[1]])
