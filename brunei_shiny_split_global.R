# Brunei Likelihood Lab: complete app in one script
# Needs: shiny, bslib, plotly, DT, leaflet
library(shiny); library(bslib); library(plotly); library(leaflet)

# DATA LOADING AND CLEANING ----
# Cleaning: skip metadata rows, convert K to deg C and kg m-2 s-1 to mm/day
read_climate <- function(path = "data/climate.csv") {
  x <- readLines(path, warn = FALSE, encoding = "UTF-8")
  d <- read.csv(text = x[grep('^"?date"?,', x)[1]:length(x)], check.names = FALSE)
  pick <- function(p) as.numeric(d[[grep(p, names(d))[1]]])
  o <- data.frame(date = as.Date(d[[1]]), tmax = pick("tasmax") - 273.15,
                  rain = pick("_pr\\[") * 86400, wind = pick("sfcWind"))
  o$year <- as.integer(format(o$date, "%Y")); o$month <- as.integer(format(o$date, "%m"))
  o$doy <- as.integer(format(o$date, "%j")); o
}
f <- c("climate.csv", "data/climate.csv", "brunei_climate_data.csv", "brunei_daily_timeseries.csv")
f <- f[file.exists(f)]
clim <- read_climate(if (length(f)) f[1] else if (interactive()) file.choose() else stop("Put climate.csv beside app.R."))

VARS <- c("Maximum temperature (\u00b0C)" = "tmax", "Rainfall (mm/day)" = "rain", "Wind speed (m/s)" = "wind")
SAMPLES <- c("Biggest value of each year", "Biggest value of each month", "Northeast monsoon (Dec-Mar)",
             "Southwest monsoon (Jun-Sep)", "Between monsoons (Apr-May, Oct-Nov)", "Every day")

get_sample <- function(v, s, wet) {
  if (s == SAMPLES[1]) return(as.numeric(tapply(clim[[v]], clim$year, max)))
  if (s == SAMPLES[2]) return(as.numeric(tapply(clim[[v]], format(clim$date, "%Y-%m"), max)))
  m <- list(c(12, 1:3), 6:9, c(4, 5, 10, 11), 1:12)[[match(s, SAMPLES) - 2]]
  x <- clim[[v]][clim$month %in% m]
  if (v == "rain") x[x >= wet] else x
}

# DISTRIBUTIONS ----
# Generalised extreme value (Gumbel is the k = 0 case)
gz <- function(x, m, s, k) { if (abs(k) < 1e-6) return((x - m) / s)
  t <- 1 + k * (x - m) / s; ifelse(t > 0, log(pmax(t, 1e-300)) / k, if (k > 0) -Inf else Inf) }
gld <- function(x, m, s, k) { z <- gz(x, m, s, k); ifelse(is.finite(z), -log(s) - (1 + k) * z - exp(-z), -Inf) }
gq <- function(u, m, s, k) if (abs(k) < 1e-6) m - s * log(-log(u)) else m + s * ((-log(u))^(-k) - 1) / k
gum <- function(x) { s <- sqrt(6) * sd(x) / pi; c(mean(x) - .5772 * s, s) }
dst <- function(par, pos, logd, cdf, q, start, why) list(par = par, pos = pos, logd = logd, cdf = cdf, q = q, start = start, why = why)

DIST <- list(
  GEV = dst(c("mu","sigma","xi"), 2, function(x,p) gld(x,p[1],p[2],p[3]), function(x,p) exp(-exp(-gz(x,p[1],p[2],p[3]))),
            function(u,p) gq(u,p[1],p[2],p[3]), function(x) c(gum(x), .01), "Extreme value theory: yearly or monthly highs tend towards a GEV, and xi sets how heavy the tail is (Coles, 2001)."),
  Gumbel = dst(c("mu","sigma"), 2, function(x,p) gld(x,p[1],p[2],0), function(x,p) exp(-exp(-(x-p[1])/p[2])),
               function(u,p) gq(u,p[1],p[2],0), gum, "GEV with xi = 0: a light, unbounded tail, a common choice for annual maxima (Coles, 2001). Compare it with GEV."),
  Gamma = dst(c("shape","scale"), 1:2, function(x,p) dgamma(x,p[1],scale=p[2],log=TRUE), function(x,p) pgamma(x,p[1],scale=p[2]),
              function(u,p) qgamma(u,p[1],scale=p[2]), function(x) c(mean(x)^2/var(x), var(x)/mean(x)), "Wet-day rainfall is positive and right-skewed, and Gamma is a standard model for it (Wilks, 2011)."),
  Weibull = dst(c("shape","scale"), 1:2, function(x,p) dweibull(x,p[1],p[2],log=TRUE), function(x,p) pweibull(x,p[1],p[2]),
                function(u,p) qweibull(u,p[1],p[2]), function(x) { k <- (sd(x)/mean(x))^-1.086; c(k, mean(x)/gamma(1+1/k)) }, "Wind speed is positive and moderately skewed, and Weibull is the usual model (Justus et al., 1978; Wilks, 2011)."),
  Lognormal = dst(c("meanlog","sdlog"), 2, function(x,p) dlnorm(x,p[1],p[2],log=TRUE), function(x,p) plnorm(x,p[1],p[2]),
                  function(u,p) qlnorm(u,p[1],p[2]), function(x) c(mean(log(x)), sd(log(x))), "Positive with a heavy right tail: an alternative to Gamma for rainfall when big values are common."),
  Normal = dst(c("mu","sigma"), 2, function(x,p) dnorm(x,p[1],p[2],log=TRUE), function(x,p) pnorm(x,p[1],p[2]),
               function(u,p) qnorm(u,p[1],p[2]), function(x) c(mean(x), sd(x)), "Symmetric: reasonable for temperature within one season, poor for skewed rainfall (Wilks, 2011).")
)

# 2. MLE ENGINE: log-likelihood, optim(), Fisher information, score roots ----
nll <- function(p, x, D) { if (any(p[D$pos] <= 0)) return(1e10); v <- -sum(D$logd(x, p)); if (is.finite(v)) v else 1e10 }
hess <- function(p, x, D) optimHess(p, nll, x = x, D = D, control = list(parscale = pmax(abs(p), .1), ndeps = rep(1e-4, length(p))))
fit_mle <- function(x, D) {
  p <- D$start(x)
  for (i in 1:2) { o <- optim(p, nll, x = x, D = D, control = list(maxit = 3000, reltol = 1e-12, parscale = pmax(abs(p), .1))); p <- o$par }
  est <- setNames(p, D$par); H <- hess(est, x, D); dimnames(H) <- list(D$par, D$par)
  V <- tryCatch(solve(H), error = function(e) H * NA)
  list(est = est, H = H, V = V, se = sqrt(pmax(diag(V), 0)), ll = -o$value, k = length(p), n = length(x))
}
score <- function(p, x, D) sapply(seq_along(p), function(j) { h <- 1e-5 * max(abs(p[j]), 1); e <- replace(0 * p, j, h)
(nll(p - e, x, D) - nll(p + e, x, D)) / (2 * h) })

# Newton-Raphson on S(theta) = 0 with step halving, started away from the peak
newton <- function(x, D, f) {
  p <- f$est + c(-5, 5, rep(0, f$k - 2)) * f$se
  p[D$pos] <- pmax(p[D$pos], .4 * f$est[D$pos]); path <- list()
  for (i in 1:30) {
    s <- score(p, x, D); path[[i]] <- c(iter = i - 1, p, loglik = -nll(p, x, D), score_norm = sqrt(sum(s^2)))
    if (sqrt(sum(s^2)) < 1e-3) break
    H <- hess(p, x, D); g <- s / (abs(diag(H)) + 1)
    step <- tryCatch(solve(H, s), error = function(e) g); if (!isTRUE(sum(step * s) > 0)) step <- g
    a <- 1; while (nll(p + a * step, x, D) > nll(p, x, D) && a > 1e-4) a <- a / 2
    if (a <= 1e-4) break
    p <- p + a * step
  }
  do.call(rbind, path)
}

# 4. INFERENCE: profile likelihood CIs ----
profile_ci <- function(x, D, f, j) {
  prof <- function(v) {
    obj <- function(q) { p <- f$est; p[j] <- v; p[-j] <- q; nll(p, x, D) }
    s <- f$est[-j]
    -optim(s, obj, method = if (f$k == 2) "BFGS" else "Nelder-Mead",
           control = list(parscale = pmax(abs(s), .1), maxit = 1000, reltol = 1e-11))$value
  }
  dev <- function(v) 2 * (f$ll - prof(v)) - qchisq(.95, 1)
  side <- function(s) { v <- f$est[[j]] + s * 3 * f$se[[j]]; if (j %in% D$pos) v <- max(v, f$est[[j]] / 3)
  tryCatch(uniroot(dev, sort(c(v, f$est[[j]])), extendInt = if (s < 0) "downX" else "upX", tol = 1e-6)$root, error = function(e) NA) }
  g <- f$est[[j]] + seq(-3.5, 3.5, length.out = 41) * f$se[[j]]; if (j %in% D$pos) g <- g[g > 0]
  list(ci = c(side(-1), side(1)), g = g, l = sapply(g, prof) - f$ll)
}

# UI HELPERS AND STYLING ----
pc <- function(title, id, note = NULL, h = "360px") card(full_screen = TRUE, card_header(title),
                                                         plotlyOutput(id, height = h), if (!is.null(note)) card_footer(note))
tc <- function(title, id, note = NULL) card(card_header(title), div(style = "overflow-x:auto", tableOutput(id)),
                                            if (!is.null(note)) card_footer(note))
vb <- function(title, value, icon, colour) value_box(title, value, showcase = span(icon, style = "font-size:2.6rem"), theme = colour)

css <- "
.hero{position:relative;overflow:hidden;border-radius:22px;padding:44px 36px;color:#fff;background:linear-gradient(135deg,#0B2545,#13607A 55%,#1BA39C)}
.hero h1{color:#fff;font-weight:800;font-size:2.5rem}
.hero.rain::after{content:'';position:absolute;inset:0;pointer-events:none;background-image:radial-gradient(1px 11px at 20px 30px,#ffffffaa,transparent),radial-gradient(1px 9px at 75px 100px,#ffffff77,transparent),radial-gradient(1px 13px at 120px 65px,#ffffff66,transparent);background-size:140px 140px;animation:rain .8s linear infinite}
@keyframes rain{to{background-position:0 140px}}
.card{border:0;border-radius:18px;box-shadow:0 6px 22px rgba(11,37,69,.10)}
.card-header{font-weight:700}
.hero.tmax{background:linear-gradient(135deg,#7A1E0B,#D9531E 55%,#F7B32B)}
.hero.wind::after{content:'';position:absolute;inset:0;pointer-events:none;background-image:radial-gradient(70px 1.5px at 80px 30px,#ffffffcc,transparent),radial-gradient(45px 1px at 220px 90px,#ffffffaa,transparent);background-size:300px 120px;animation:gust 1.1s linear infinite}
@keyframes gust{to{background-position:300px 0}}
.sun{display:none}
.tmax .sun{display:block;position:absolute;right:70px;top:40px;width:100px;height:100px;border-radius:50%;background:#FFE08A;animation:glow 1.8s ease-in-out infinite alternate}
@keyframes glow{from{box-shadow:0 0 25px 8px #FFD166aa}to{box-shadow:0 0 90px 40px #FFD166cc;transform:scale(1.1)}}
.wave{position:absolute;left:0;bottom:0;width:100%;height:22px;background:radial-gradient(circle at 20px 26px,#ffffff44 21px,transparent 22px) 0 0/40px 22px;animation:sea 1.6s linear infinite}
@keyframes sea{to{background-position:40px 0}}
.navbar{background:linear-gradient(90deg,#0B2545,#13807E,#0B2545)!important;background-size:200% 100%!important;animation:flow 9s linear infinite}
@keyframes flow{to{background-position:200% 0}}
.tab-pane.active .card{animation:up .7s ease backwards}
@keyframes up{from{opacity:0;transform:translateY(24px)}}
.value-box-showcase span{display:inline-block;animation:float 2s ease-in-out infinite alternate}
@keyframes float{to{transform:translateY(-10px)}}
.recalculating{opacity:1!important}
.gauge{position:relative;height:220px;width:110px;margin:auto;border:5px solid #0B2545;border-top:0;border-radius:0 0 55px 55px;background:#fff;overflow:hidden}
.water{position:absolute;bottom:0;width:100%;height:0;transition:height .9s ease}
.water::before{content:'';position:absolute;left:0;top:-9px;width:100%;height:10px;background:radial-gradient(circle at 12px 12px,currentColor 11px,transparent 12px) 0 0/24px 10px;animation:bob .8s linear infinite}
@keyframes bob{to{background-position:24px 0}}
.water.rain{background:#2E86DE;color:#2E86DE}.water.tmax{background:#E4572E;color:#E4572E}.water.wind{background:#1BA39C;color:#1BA39C}
.glabel{position:absolute;top:8px;width:100%;text-align:center;font-size:1.7rem;font-weight:800;text-shadow:0 0 6px #fff}
.confetti span{position:fixed;top:-20px;width:9px;height:15px;z-index:9999;pointer-events:none;animation:drop 2.8s linear forwards}
@keyframes drop{to{top:105vh;transform:rotate(720deg)}}
[data-bs-theme=dark] .js-plotly-plot{background:#F3F8FA;border-radius:12px}
.card.night{background:radial-gradient(circle at 50% 45%,#1B3A6B,#0B1B36 55%,#050B18);color:#fff;overflow:hidden}
.night .card-header,.night .card-footer{background:transparent;color:#FFE08A;border:0;font-size:1.1rem}
.night::before{content:'';position:absolute;inset:0;pointer-events:none;background-image:radial-gradient(1px 1px at 30px 40px,#fff,transparent),radial-gradient(1px 1px at 130px 90px,#ffffffaa,transparent),radial-gradient(1.5px 1.5px at 200px 160px,#fff,transparent);background-size:240px 200px;animation:twinkle 2.5s ease-in-out infinite alternate}
@keyframes twinkle{from{opacity:.2}to{opacity:.9}}
.night .js-plotly-plot{background:transparent!important}
.mapcard{border:3px solid #13807E;box-shadow:0 10px 30px rgba(19,128,126,.35)}
.pulse{animation:pulse 1.4s ease-in-out infinite}
@keyframes pulse{50%{stroke-width:24px;stroke-opacity:.15}}
.bslib-sidebar-layout>.sidebar{background:linear-gradient(180deg,#0B1B36,#14466B)!important;color:#E8F1F8}
.sidebar .control-label{font-weight:700;color:#BFE0F5}
.sidebar .irs-grid-text{color:#9FC7E0}
.brand{text-align:center;padding:14px;border-radius:16px;background:#ffffff12;border:1px solid #ffffff26}
.brand h5{color:#fff;margin:4px 0}
.brand .icon{display:inline-block;font-size:3.2rem;filter:drop-shadow(0 0 14px #8fd3ff)}
.brand.rain .icon{animation:float 1.3s ease-in-out infinite alternate}
.brand.tmax .icon{animation:spin 9s linear infinite;filter:drop-shadow(0 0 16px #ffb347)}
.brand.wind .icon{animation:sway 1s ease-in-out infinite alternate}
@keyframes spin{to{transform:rotate(360deg)}}
@keyframes sway{from{transform:translateX(-14px)}to{transform:translateX(14px)}}
.tip{border-left:3px solid #FFE08A;padding:8px 12px;background:#ffffff10;border-radius:8px}
.tiles{display:grid;grid-template-columns:1fr 1fr;gap:8px}
.tile{background:#ffffff14;border-radius:12px;padding:10px;text-align:center}
.tile small{display:block;color:#9FC7E0}
.tile strong{font-size:1.25rem}
.banner{position:relative;overflow:hidden;display:flex;justify-content:space-between;align-items:center;gap:20px;border-radius:18px;padding:20px 30px;color:#fff;box-shadow:0 8px 24px #0b254533}
.banner h2{color:#fff;margin:0;font-weight:800}.banner p{margin:4px 0 0}
.art{position:relative;min-width:240px;height:96px;display:flex;align-items:center;justify-content:center}
.b-data{background:linear-gradient(120deg,#0F4C75,#3282B8)}.b-fit{background:linear-gradient(120deg,#134E4A,#14A38B)}.b-learn{background:linear-gradient(120deg,#3B2A6E,#7C5CBF)}
.b-sure{background:linear-gradient(120deg,#7A3E00,#D98324)}.b-check{background:linear-gradient(120deg,#0B3B52,#1F7A8C)}.b-storm{background:linear-gradient(120deg,#111827,#475569);animation:flash 5s infinite}
.b-game{background:linear-gradient(120deg,#6D1F4B,#C2416B)}.b-lab{background:linear-gradient(120deg,#1E3A8A,#4F46E5)}.b-words{background:linear-gradient(120deg,#14532D,#3F8F5B)}
.b-about{background:linear-gradient(120deg,#0B2545,#13807E)}
.member-card{border-top:5px solid #13807E;padding:24px 18px;text-align:center;height:100%}
.app-footer{border-top:1px solid #CBD5E1;margin-top:32px;padding:20px 0;text-align:center;color:#64748B;font-size:0.9rem}
.eq{display:flex}.eq span{width:9px;height:76px;margin:0 3px;border-radius:5px;background:#fff;transform-origin:bottom;animation:eq 1.1s ease-in-out infinite alternate}
@keyframes eq{from{transform:scaleY(.15)}}
.curve path{stroke-dasharray:330;animation:draw 2.4s ease-in-out infinite alternate}
@keyframes draw{from{stroke-dashoffset:330}}
.rings span{position:absolute;left:75px;top:3px;width:90px;height:90px;border:3px solid #fff;border-radius:50%;animation:ping 2.4s ease-out infinite}
.rings span:nth-child(2){animation-delay:.8s!important}.rings span:nth-child(3){animation-delay:1.6s!important}
@keyframes ping{from{transform:scale(.1);opacity:1}to{transform:scale(1.1);opacity:0}}
.scan{width:230px;text-align:center;background:radial-gradient(circle,#fff 3px,transparent 4px) 0 50%/23px 23px repeat-x}
.scan span{display:inline-block;font-size:3rem;animation:sweep 2.2s ease-in-out infinite alternate}
@keyframes sweep{from{transform:translateX(-90px)}to{transform:translateX(90px)}}
.storm span{display:inline-block;font-size:4rem;animation:float 1.2s ease-in-out infinite alternate}
@keyframes flash{0%,89%,95%,100%{filter:brightness(1)}92%{filter:brightness(1.8)}}
.race span{display:inline-block;font-size:3rem;margin:0 16px;animation:float .6s ease-in-out infinite alternate}
.cube{width:54px;height:54px;position:relative;transform-style:preserve-3d;animation:turn 6s linear infinite}
.cube span{position:absolute;inset:0;border:2px solid #fff;background:#ffffff24}
.cube span:nth-child(1){transform:translateZ(27px)}.cube span:nth-child(2){transform:rotateY(180deg) translateZ(27px)}.cube span:nth-child(3){transform:rotateY(90deg) translateZ(27px)}
.cube span:nth-child(4){transform:rotateY(-90deg) translateZ(27px)}.cube span:nth-child(5){transform:rotateX(90deg) translateZ(27px)}.cube span:nth-child(6){transform:rotateX(-90deg) translateZ(27px)}
@keyframes turn{to{transform:rotateX(360deg) rotateY(360deg)}}
.words{position:relative;width:220px;height:96px}.words span{position:absolute;font-weight:800;font-size:1.2rem;animation:drift 2.4s ease-in-out infinite alternate}
@keyframes drift{to{transform:translateY(-12px);opacity:.45}}
/* required tabs */
.navbar .navbar-nav a.nav-link:is([data-value='explorer'],[data-value='mle'],[data-value='surfaces'],[data-value='inference']){background:#FFE08A!important;color:#0B2545!important;font-weight:800;border:0;border-radius:999px;padding:6px 14px!important;margin:2px 0}
.navbar .navbar-nav a.nav-link.active:is([data-value='explorer'],[data-value='mle'],[data-value='surfaces'],[data-value='inference']){background:#fff!important;box-shadow:0 0 0 3px #E8A317}
@media (max-width:700px){.art{display:none}}
@media (prefers-reduced-motion:reduce){*,*::before,*::after{animation:none!important}}
"

js <- "
document.addEventListener('DOMContentLoaded',function(){
 document.querySelectorAll('.value-box-value').forEach(function(e){var s=e.textContent.trim(),m=(s.match(/[0-9][0-9.,]*/)||[])[0];if(!m)return;
  var end=+m.replace(/,/g,''),d=(m.split('.')[1]||'').length,t0=performance.now();
  (function f(){var k=Math.min((performance.now()-t0)/2000,1);e.textContent=s.replace(m,(end*(1-Math.pow(1-k,3))).toLocaleString('en-US',{minimumFractionDigits:d,maximumFractionDigits:d}));if(k<1)requestAnimationFrame(f)})()});
 Shiny.addCustomMessageHandler('gauge',function(g){var w=document.getElementById('water');w.style.height=g.h+'%';w.className='water '+g.v;document.getElementById('glabel').textContent=g.t})});
"

banner <- function(cls, title, text, art) div(class = paste("banner", cls), div(h2(title), p(text)), div(class = "art", art))
many <- function(n, cls) div(class = cls, lapply(seq_len(n), function(i) span(style = sprintf("animation-delay:%.2fs", i / 8))))
art_curve <- HTML('<svg class="curve" width="230" height="92"><path d="M5 86C60 86 82 8 115 8S170 86 225 86" fill="none" stroke="#fff" stroke-width="4" stroke-linecap="round"/></svg>')
art_hill <- HTML('<svg width="230" height="96"><path d="M5 90L75 42L100 55L150 14L225 90Z" fill="#ffffff33" stroke="#fff" stroke-width="2"/><circle r="8" fill="#FFE08A"><animateMotion dur="3s" repeatCount="indefinite" path="M5 90L75 42L100 55L150 14"/></circle></svg>')
