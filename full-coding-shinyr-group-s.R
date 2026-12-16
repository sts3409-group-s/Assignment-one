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

# UI ----
ui <- page_navbar(
  title = "Brunei Weather Explorer", id = "nav", fillable = FALSE,
  header = tagList(tags$style(HTML(css)), tags$script(HTML(js))),
  footer = div(
    class = "app-footer",
    "\u00A9 2026 Universiti Putra Malaysia (UPM) - STS3409 Project Group. All Rights Reserved. - Yang Benar Belaka, Group S."
  ),
  theme = bs_theme(version = 5, bg = "#F3F8FA", fg = "#0B2545", primary = "#13807E", "navbar-bg" = "#0B2545",
                   base_font = font_google("Nunito Sans"), heading_font = font_google("Sora")),
  sidebar = sidebar(width = 280,
                    uiOutput("side_top"), selectInput("var", "\U0001F321 Variable to study", VARS, "rain"),
                    selectInput("sample", "\U0001F4C5 Which days?", SAMPLES),
                    selectInput("dist", "\U0001F4C8 Distribution to fit", names(DIST), "Gumbel"),
                    conditionalPanel("input.var == 'rain' && input.sample.indexOf('Biggest') != 0", sliderInput("wet", "A wet day starts from (mm)", .1, 10, 1, .1)),
                    div(class = "tip", textOutput("why")), uiOutput("side_stats")),
  nav_panel("\U0001F3E0 Home",
            uiOutput("hero"),
            br(),
            layout_columns(
              vb("Days of simulated data", format(nrow(clim), big.mark = ","), "\U0001F4C5", "bg-gradient-indigo-purple"),
              vb("Hottest simulated day", sprintf("%.1f \u00b0C", max(clim$tmax)), "\U0001F321", "bg-gradient-orange-red"),
              vb("Wettest simulated day", sprintf("%.1f mm", max(clim$rain)), "\U0001F327", "bg-gradient-blue-indigo"),
              vb("Strongest simulated wind", sprintf("%.1f m/s", max(clim$wind)), "\U0001F4A8", "bg-gradient-teal-green")),
            card(full_screen = TRUE, class = "night", card_header("\U0001F300 Press play: the weather wheel"), plotlyOutput("wheel", height = "580px"),
                 card_footer("Each glowing shape is one year. Further from the centre means a higher monthly average.")),
            card(full_screen = TRUE, class = "mapcard", card_header("\U0001F30F Where is this data from?", actionButton("fly", "\u2708 Fly to Brunei", class = "btn-warning btn-sm float-end")),
                 leafletOutput("map", height = "460px"), card_footer("The yellow box shows roughly the area the data stands for, about 25 km wide."))),
  ## UI 1. DATA EXPLORER ----
  nav_panel("1. Data Explorer", value = "explorer",
            banner("b-data", "1. Data Explorer", "Every day of weather, in pictures.", many(14, "eq")),
            pc("Every single day in one picture", "finger", "Each small square is one day. Darker means a higher value.", "430px"),
            pc("Day by day", "series", "The red line shows the average of each year."),
            layout_columns(pc("Which months are highest?", "season"), pc("How often does each value happen?", "hist"))),
  ## UI 2. MLE ENGINE ----
  nav_panel("2. MLE Engine", value = "mle",
    banner("b-fit", "2. MLE Engine", "Choose a variable and a distribution on the left.", art_curve),
    card(card_header("Log-Likelihood"), h4(textOutput("summary"))),
    tc("MLE parameter estimates", "est", "A score near 0 means the estimate is a root of the score function."),
    tc("Score function roots (Newton-Raphson solving S(theta) = 0)", "path", "Each row is one iteration. score_norm shrinks towards 0."),
    tc("Compare distributions", "rank", "Lower AIC is better. A smaller gap means the curve is closer to the data."),
    sliderInput("n", "Press play: watch the curve settle as more data arrives", 5, 30, 30, 1, width = "100%", animate = animationOptions(interval = 600)),
    pc("The curve learning from data", "learn")),
  ## UI 3. LIKELIHOOD SURFACES ----
  nav_panel("3. Likelihood Surfaces", value = "surfaces",
    banner("b-learn", "3. Likelihood Surfaces", "The top of the surface is the MLE.", art_hill),
    sliderInput("step", "Press play to watch Newton-Raphson climb to the maximum", 1, 30, 30, 1, width = "100%", animate = animationOptions(interval = 700)),
    pc("2D contour plot of the log-likelihood", "contour", textOutput("slice_note"), "480px"),
    pc("3D log-likelihood surface (drag to turn it)", "surf", "For GEV, this is a slice with xi held at its best value.", "480px")),
  ## UI 4. INFERENCE & DIAGNOSTICS ----
  nav_panel("4. Inference & Diagnostics", value = "inference",
    banner("b-check", "4. Inference & Diagnostics", "How sure are we, and does the curve fit?", div(class = "scan", span("\U0001F50D"))),
    layout_columns(tc("Fisher Information Matrix", "info", "Observed information: minus the Hessian of the log-likelihood at the MLE."), tc("Standard Errors", "se_tbl")),
    layout_columns(pc("Fitted density on empirical histogram", "dens", "Good fit: the red line follows the bars."),
      pc("Q-Q plot (goodness of fit)", "qq", "Good fit: the dots sit on the red line.")),
    layout_columns(pc("Empirical vs fitted CDF", "cdf", "Good fit: the two lines overlap."),
      pc("Residuals", "res", "Good fit: a random cloud with no pattern."),
      pc("Autocorrelation (ACF)", "acf", "Short bars mean the values are mostly independent.")),
    selectInput("par", "Profile likelihood: pick a parameter", NULL),
    pc("Profile likelihood vs Wald", "prof", "Values where the solid curve is above the red line are believable."),
    tableOutput("ci"),
    tc("Covariance matrix (inverse Fisher information)", "cov")),
  nav_panel("Extreme days",
            banner("b-storm", "Extreme days", "How big can a rare day be?", div(class = "storm", span("\u26C8\uFE0F"))),
            sliderInput("T", "Press play: once in how many years?", 2, 200, 50, 6, width = "100%", animate = animationOptions(interval = 900)),
            layout_columns(col_widths = c(3, 9), div(class = "gauge", div(id = "water", class = "water"), div(id = "glabel", class = "glabel")),
                           div(class = "alert alert-info fs-4", textOutput("story"))),
            pc("How big can it get?", "rl", "Dots are our data. The shaded area shows how unsure we are.", "440px"),
            card(card_header("How rare is it?"), numericInput("amt", "Type a value", 40), h4(textOutput("rare")))),
  nav_panel("\U0001F3AE Beat the computer",
            banner("b-game", "Beat the computer", "Can you match the curve by hand?", div(class = "race", span("\U0001F9D1"), span("\U0001F916"))),
            p(class = "fs-5", "Move the two sliders until your orange curve matches the bars. Can you score 100?"),
            layout_columns(col_widths = c(4, 8),
                           card(sliderInput("g1", "Slider 1", 0, 1, .5), sliderInput("g2", "Slider 2", 0, 1, .5),
                                input_switch("reveal", "Show the computer's answer"), h2(textOutput("gscore")), textOutput("gmsg"), uiOutput("party")),
                           pc("Your curve and the data", "game", h = "460px"))),
  nav_panel("\U0001F9EA Data lab",
            banner("b-lab", "Data lab", "Turn, search and download the data.", many(6, "cube")),
            pc("Weather cube: drag to turn it", "cube", "Each dot is one day. Colour shows the month.", "560px"),
            card(card_header("Search and sort the data"), DT::DTOutput("raw"),
                 downloadButton("dl_data", "Download this sample"), downloadButton("dl_fit", "Download results"))),
  nav_panel("Words explained",
            banner("b-words", "Words explained", "Statistics in everyday language.", div(class = "words", span(style = "left:0;top:10px", "likelihood"), span(style = "left:130px;top:45px;animation-delay:.8s", "score"), span(style = "left:40px;top:68px;animation-delay:1.6s", "range"))), accordion(open = FALSE,
                                                                                                                                                                                                                                                                                                         accordion_panel("Maximum likelihood", "We pick the curve settings that make the data we saw most likely."),
                                                                                                                                                                                                                                                                                                         accordion_panel("Score", "The slope of the hill. At the top it is zero."),
                                                                                                                                                                                                                                                                                                         accordion_panel("Fisher information", "How sharp the top of the hill is. Sharper means we are more sure."),
                                                                                                                                                                                                                                                                                                         accordion_panel("Confidence interval", "A range of believable values for a setting."),
                                                                                                                                                                                                                                                                                                         accordion_panel("Wald and profile likelihood", "Wald is a quick, balanced range. Profile likelihood follows the real shape of the hill, so it can be lopsided."),
                                                                                                                                                                                                                                                                                                         accordion_panel("Q-Q plot", "It compares what the curve expects with what we saw. Dots on the line mean a good fit."),
                                                                                                                                                                                                                                                                                                         accordion_panel("AIC", "A score for comparing curves. Lower is better."))),
  nav_panel("\U0001F465 About Us",
            banner("b-about", "Group S",
                   "Bachelor of Science in Statistics with Honours | Faculty of Science, Universiti Putra Malaysia (UPM)",
                   div(style = "font-size:3.5rem;", "\U0001F393")),
            br(),
            card(
              card_header("Course & Academic Supervision"),
              layout_columns(
                div(
                  p(style = "margin-bottom: 6px;", strong("Programme: "), "Bachelor of Science in Statistics with Honours"),
                  p(style = "margin-bottom: 0;", strong("Subject: "), "STS3409 \u2014 Computational Statistics")
                ),
                div(
                  p(style = "margin-bottom: 6px;", strong("Lecturer: "), "Dr. Ahmad Hakiim Jamaluddin"),
                  p(style = "margin-bottom: 0;", strong("University: "), "Universiti Putra Malaysia (UPM)")
                )
              )
            ),
            h4(style = "margin-top: 20px; margin-bottom: 14px; font-weight: 800;", "Project Team Members (3 Members)"),
            layout_columns(
              card(class = "member-card",
                   div(style = "font-size: 2.5rem; margin-bottom: 10px;", "\U0001F468\u200D\U0001F393"),
                   h5(style = "font-weight: 700; margin-bottom: 6px;", "MUHAMMAD ADRIEL ILHAN BIN MOHD KHAIRUR"),
                   span(class = "badge bg-success", "B.Sc. Statistics with Honours")
              ),
              card(class = "member-card",
                   div(style = "font-size: 2.5rem; margin-bottom: 10px;", "\U0001F469\u200D\U0001F393"),
                   h5(style = "font-weight: 700; margin-bottom: 6px;", "ATHILAH DAYANA BINTI HARMAN YADI"),
                   span(class = "badge bg-success", "B.Sc. Statistics with Honours")
              ),
              card(class = "member-card",
                   div(style = "font-size: 2.5rem; margin-bottom: 10px;", "\U0001F468\u200D\U0001F393"),
                   h5(style = "font-weight: 700; margin-bottom: 6px;", "MUHAMMAD ILHAM HIDAYAT BIN SULAIMAN"),
                   span(class = "badge bg-success", "B.Sc. Statistics with Honours")
              )
            )),
  nav_spacer(), nav_item(actionButton("tour", "Next step \u25B6", class = "btn-warning btn-sm")), nav_item(input_dark_mode()))

# SERVER ----
server <- function(input, output, session) {
  teal <- "#0F766E"; amber <- "#E8A317"; red <- "#C2412D"; ink <- "#0B3B4A"
  ax <- function(p, x = "", y = "") layout(p, xaxis = list(title = x), yaxis = list(title = y), paper_bgcolor = "rgba(0,0,0,0)")
  lab <- reactive(names(VARS)[VARS == input$var]); D <- reactive(DIST[[input$dist]])
  x <- reactive({ z <- get_sample(input$var, input$sample, input$wet); validate(need(length(z) >= 20, "Too few observations for this sample.")); z })
  fit <- reactive({ validate(need(!input$dist %in% c("Gamma","Weibull","Lognormal") || min(x()) > 0, "This distribution needs positive data.")); fit_mle(x(), D()) })
  output$why <- renderText(paste(D()$why, if (input$sample %in% SAMPLES[3:6]) "Caution: daily values are autocorrelated, so intervals are likely too narrow."
    else if (input$sample == SAMPLES[2]) "Caution: monthly maxima mix seasons, so they are not identically distributed."))
  observe(updateSelectInput(session, "par", choices = D()$par))
  
  ## SERVER 1. DATA EXPLORER ----
  output$finger <- renderPlotly(plot_ly(source = "cal", x = clim$doy, y = clim$year, z = clim[[input$var]], type = "heatmap",
                                        colorscale = "YlGnBu", reversescale = TRUE, zmin = min(clim[[input$var]]), zmax = quantile(clim[[input$var]], .98)) |> ax("Day of year", "Year") |> event_register("plotly_click"))
  output$series <- renderPlotly({ a <- tapply(clim[[input$var]], clim$year, mean); yr <- as.numeric(names(a))
  slope <- 10 * coef(lm(as.numeric(a) ~ yr))[2]
  plot_ly() |> add_trace(x = clim$date, y = clim[[input$var]], type = "scattergl", mode = "lines", name = "Daily", line = list(color = teal, width = .6)) |>
    add_lines(x = as.Date(paste0(yr, "-07-01")), y = as.numeric(a), name = sprintf("Simulated annual mean (%+.3f per decade)", slope), line = list(color = red, width = 3)) |> ax("", lab()) })
  output$season <- renderPlotly(plot_ly(x = factor(month.abb[clim$month], month.abb), y = clim[[input$var]], type = "box", color = I(teal)) |> ax("", lab()))
  output$hist <- renderPlotly(plot_ly(x = clim[[input$var]], type = "histogram", color = I(teal)) |> ax(lab(), "Days"))
  
  ## SERVER 2. MLE ENGINE: log-likelihood, estimates, score roots ----
  output$est <- renderTable({ f <- fit(); data.frame(Parameter = D()$par, MLE = f$est, SE = f$se,
                                                     Lower = f$est - 1.96 * f$se, Upper = f$est + 1.96 * f$se, Score = score(f$est, x(), D())) |> setNames(c("Parameter", "MLE estimate", "Standard error", "Low (95%)", "High (95%)", "Score at MLE")) }, digits = 4)
  output$summary <- renderText({ f <- fit(); sprintf("Log-likelihood: %.2f   (n = %d, AIC: %.2f, BIC: %.2f)", f$ll, f$n, 2*f$k - 2*f$ll, log(f$n)*f$k - 2*f$ll) })
  output$rank <- renderTable({ z <- sort(x()); n <- length(z)
  r <- do.call(rbind, lapply(names(DIST), function(m) tryCatch({ d <- DIST[[m]]; f <- fit_mle(z, d); Fz <- d$cdf(z, f$est)
  data.frame(Model = m, LogLik = f$ll, AIC = 2*f$k - 2*f$ll, BIC = log(n)*f$k - 2*f$ll, KS_D = max(abs(Fz - (1:n)/n), abs(Fz - (0:(n-1))/n))) },
  error = function(e) NULL)))
  setNames(r[order(r$AIC), ], c("Curve", "Fit score", "AIC", "BIC", "Biggest gap")) }, digits = 3)
  
  path <- reactive(newton(x(), D(), fit()))  # score function roots
  output$path <- renderTable(path(), digits = 4)

  ## SERVER 3. LIKELIHOOD SURFACES: 2D contour and 3D ----
  output$slice_note <- renderText(paste("Red ring: where the true settings probably are. Dashed oval: a shortcut for the same area.",
    if (input$dist == "GEV") "This is a slice with xi held at its best value, so the ring understates the uncertainty."))
  sur <- reactive({ f <- fit(); d <- D(); z <- x()
  g <- lapply(1:2, function(i) { lo <- f$est[[i]] - 7*f$se[[i]]; if (i %in% d$pos) lo <- max(lo, .3*f$est[[i]]); seq(lo, f$est[[i]] + 7*f$se[[i]], length.out = 45) })
  Z <- outer(g[[1]], g[[2]], Vectorize(function(a, b) { p <- f$est; p[1:2] <- c(a, b); -nll(p, z, d) })) - f$ll
  list(a = g[[1]], b = g[[2]], Z = t(Z)) })
  output$contour <- renderPlotly({ s <- sur(); f <- fit(); m <- path(); m <- m[seq_len(min(input$step, nrow(m))), , drop = FALSE]; th <- seq(0, 2*pi, length.out = 120)
  E <- t(chol(solve(f$H[1:2, 1:2]))) %*% rbind(cos(th), sin(th)) * sqrt(qchisq(.95, 2)) + f$est[1:2]
  plot_ly() |> add_trace(x = s$a, y = s$b, z = pmax(s$Z, -20), type = "heatmap", colorscale = "YlGnBu", reversescale = TRUE, showscale = FALSE) |>
    add_trace(x = s$a, y = s$b, z = s$Z, type = "contour", showscale = FALSE, showlegend = TRUE, name = "Likely area (95%)",
              contours = list(type = "constraint", operation = "=", value = -qchisq(.95, 2)/2), line = list(color = red, width = 3)) |>
    add_lines(x = E[1, ], y = E[2, ], name = "Shortcut (Wald)", line = list(color = "black", dash = "dash")) |>
    add_trace(x = m[, 2], y = m[, 3], type = "scatter", mode = "lines+markers", name = "Computer's path", line = list(color = amber, width = 3), marker = list(color = amber, size = 8)) |>
    ax(D()$par[1], D()$par[2]) |> layout(legend = list(orientation = "h", y = -.2)) })
  output$surf <- renderPlotly({ s <- sur(); plot_ly(x = s$a, y = s$b, z = pmax(s$Z, -40), type = "surface", colorscale = "YlGnBu", reversescale = TRUE) |>
    layout(scene = list(xaxis = list(title = D()$par[1]), yaxis = list(title = D()$par[2]), zaxis = list(title = "l - max l"))) })
  
  ## SERVER 4. INFERENCE & DIAGNOSTICS: Fisher information, SEs, profile CIs, fit plots ----
  output$se_tbl <- renderTable({ f <- fit(); setNames(data.frame(D()$par, f$est, f$se), c("Parameter", "MLE estimate", "Standard error")) }, digits = 4)
  output$info <- renderTable(fit()$H, rownames = TRUE, digits = 4)
  output$cov <- renderTable(fit()$V, rownames = TRUE, digits = 6)
  pr <- reactive({ j <- match(input$par, D()$par); req(j); c(profile_ci(x(), D(), fit(), j), j = j) })
  output$prof <- renderPlotly({ r <- pr(); f <- fit(); e <- f$est[[r$j]]; se <- f$se[[r$j]]
  plot_ly(x = r$g) |> add_lines(y = r$l, name = "Exact (profile)", line = list(color = teal, width = 4)) |>
    add_lines(y = -.5*((r$g - e)/se)^2, name = "Shortcut (Wald)", line = list(color = ink, dash = "dash")) |>
    add_lines(y = rep(-qchisq(.95, 1)/2, length(r$g)), name = "95% line", line = list(color = red)) |> ax(input$par, "Fit score compared with the best") })
  output$ci <- renderTable({ r <- pr(); f <- fit(); e <- f$est[[r$j]]; w <- e + c(-1.96, 1.96)*f$se[[r$j]]; ci <- rbind(w, r$ci)
  data.frame(Method = c("Wald", "Profile likelihood"), Lower = ci[, 1], Upper = ci[, 2], Below_MLE = e - ci[, 1], Above_MLE = ci[, 2] - e) }, digits = 4)
  
  Fx <- reactive(D()$cdf(x(), fit()$est)); pp <- reactive(ppoints(length(x())))
  line2 <- function(p, a, b, n) add_lines(p, x = a, y = b, name = n, line = list(color = red, width = 3))
  output$dens <- renderPlotly({ g <- seq(min(x()), max(x()), length.out = 300)
  plot_ly() |> add_histogram(x = x(), histnorm = "probability density", name = "Data", marker = list(color = teal)) |> line2(g, exp(D()$logd(g, fit()$est)), "Fitted") |> ax(lab(), "Density") })
  output$qq <- renderPlotly({ q <- D()$q(pp(), fit()$est)
  plot_ly() |> add_markers(x = q, y = sort(x()), name = "Data", marker = list(color = teal)) |> line2(range(q), range(q), "y = x") |> ax("What the curve expects", "What we saw") })
  output$cdf <- renderPlotly(plot_ly() |> add_lines(x = sort(x()), y = pp(), name = "Empirical", line = list(color = teal, width = 4)) |> line2(sort(x()), sort(Fx()), "Fitted") |> ax(lab(), "Probability"))
  output$res <- renderPlotly(plot_ly(y = qnorm(pmin(pmax(Fx(), 1e-6), 1 - 1e-6)), type = "scattergl", mode = "markers", marker = list(color = teal)) |> ax("Time order", "Leftover error"))
  output$acf <- renderPlotly({ a <- acf(x(), lag.max = 30, plot = FALSE)$acf[-1]; plot_ly(x = seq_along(a), y = a, type = "bar", color = I(teal)) |> ax("Lag", "ACF") })
  
  ## SERVER: extreme days and other pages ----
  level <- function(T) { validate(need(input$sample == SAMPLES[1], "Choose 'Biggest value of each year' on the left."))
    f <- fit(); d <- D(); u <- 1 - 1/T; q <- d$q(u, f$est)
    G <- matrix(sapply(seq_len(f$k), function(j) { e <- replace(0*f$est, j, 1e-5); (d$q(u, f$est + e) - d$q(u, f$est - e)) / 2e-5 }), nrow = length(T))
    se <- sqrt(rowSums((G %*% f$V) * G)); data.frame(T = T, q = q, lo = q - 1.96*se, hi = q + 1.96*se) }
  output$story <- renderText({ r <- level(input$T)
  sprintf("%s: a day this big comes about once in %d years: %.1f (likely between %.1f and %.1f). Chance of a bigger one within 30 years: %.0f%%.", lab(), input$T, r$q, r$lo, r$hi, 100*(1 - (1 - 1/input$T)^30)) })
  output$rl <- renderPlotly({ r <- level(exp(seq(log(1.5), log(200), length.out = 80))); n <- length(x())
  plot_ly() |> add_ribbons(x = r$T, ymin = r$lo, ymax = r$hi, name = "95% band", fillcolor = "rgba(15,118,110,.2)", line = list(width = 0)) |>
    add_lines(x = r$T, y = r$q, name = "Fitted", line = list(color = teal, width = 4)) |>
    add_markers(x = (n + 1)/(n:1), y = sort(x()), name = "Our data", marker = list(color = amber, size = 9)) |>
    ax("Return period (years)", lab()) |> layout(xaxis = list(type = "log")) })
  output$wheel <- renderPlotly({
    a <- aggregate(clim[[input$var]], list(year = clim$year, month = clim$month), mean); a <- a[order(a$year, a$month), ]
    a$m <- month.abb[a$month]; r <- range(a$x); pad <- diff(r) * .1
    glow <- switch(input$var, tmax = "#FF8A5B", rain = "#4FC3FF", wind = "#3DF0C0"); grid <- "rgba(255,255,255,.18)"
    plot_ly(a, type = "scatterpolar", mode = "lines+markers", r = ~x, theta = ~m, frame = ~year, fill = "toself",
            fillcolor = paste0(glow, "55"), line = list(color = glow, width = 4, shape = "spline"), marker = list(color = "#FFE08A", size = 9)) |>
      layout(polar = list(bgcolor = "rgba(0,0,0,0)", radialaxis = list(range = c(r[1] - pad, r[2] + pad), gridcolor = grid),
                          angularaxis = list(direction = "clockwise", gridcolor = grid)), font = list(color = "#FFFFFF", size = 13), paper_bgcolor = "rgba(0,0,0,0)") |>
      animation_opts(frame = 600, transition = 400) |> animation_button(bgcolor = "#FFE08A", font = list(color = "#0B2545")) |>
      animation_slider(currentvalue = list(prefix = "Year: ", font = list(color = "#FFE08A", size = 18))) })
  observe({ n <- nrow(path()); updateSliderInput(session, "step", max = n, value = n) })
  observe({ f <- fit(); d <- D(); z <- x()
  tip <- c(mu = "Slide left or right (mu)", sigma = "Wider or narrower (sigma)", shape = "Change the shape (shape)",
           scale = "Stretch or squeeze (scale)", meanlog = "Slide left or right (meanlog)", sdlog = "Wider or narrower (sdlog)")
  for (i in 1:2) {
    w <- max(8 * f$se[[i]], if (i %in% d$pos) .5 * f$est[[i]] else .8 * sd(z))
    lo <- f$est[[i]] - 1.3 * w; if (i %in% d$pos) lo <- max(lo, .2 * f$est[[i]]); hi <- f$est[[i]] + .7 * w
    updateSliderInput(session, paste0("g", i), label = tip[[d$par[i]]], min = signif(lo, 3), max = signif(hi, 3),
                      value = signif(lo + .1 * (hi - lo), 3), step = signif((hi - lo) / 200, 1)) } })
  guess <- reactive({ f <- fit(); p <- f$est; p[1:2] <- c(input$g1, input$g2)
  list(p = p, score = round(100 * exp(10 * min(0, -nll(p, x(), D()) - f$ll) / f$n))) })
  output$gscore <- renderText(paste("Your score:", guess()$score, "/ 100"))
  output$gmsg <- renderText({ k <- guess()$score
  if (k >= 98) "Amazing! You matched the computer." else if (k >= 80) "Very close!" else if (k >= 40) "Getting warmer." else "Keep moving the sliders." })
  output$game <- renderPlotly({ g <- seq(min(x()) * .9, max(x()) * 1.1, length.out = 300)
  p <- plot_ly() |> add_histogram(x = x(), histnorm = "probability density", name = "Data", marker = list(color = "#9FD3D0")) |>
    add_lines(x = g, y = exp(D()$logd(g, guess()$p)), name = "You", line = list(color = amber, width = 5))
  if (isTRUE(input$reveal)) p <- add_lines(p, x = g, y = exp(D()$logd(g, fit()$est)), name = "Computer", line = list(color = ink, width = 3, dash = "dash"))
  ax(p, lab(), "") })
  observe(updateNumericInput(session, "amt", value = round(as.numeric(quantile(get_sample(input$var, SAMPLES[1], 1), .9)), 1)))
  output$rare <- renderText({ validate(need(input$sample == SAMPLES[1], "Choose 'Biggest value of each year' on the left."), need(input$amt, "Type a number."))
    p <- 1 - D()$cdf(input$amt, fit()$est)
    if (p < 1e-4) "Almost never: less than once in 10,000 years." else sprintf("About 1 year in every %.1f has a day above %.1f.", 1 / p, input$amt) })
  output$hero <- renderUI(div(class = paste("hero", input$var), div(class = "sun"), h1("How wild can Brunei's weather get?"),
                              p("Change the weather type on the left and watch the sky change."),
                              p(sprintf("Computer-simulated daily weather, %d to %d.", min(clim$year), max(clim$year))), div(class = "wave")))
  ## SERVER 2 (continued): MLE animation ----
  observe({ n <- length(x()); updateSliderInput(session, "n", max = n, value = n, step = max(1, n %/% 40)) })
  output$learn <- renderPlotly({ z <- x(); req(input$n); y <- z[seq_len(min(max(input$n, 5), length(z)))]
  f <- fit_mle(y, D()); g <- seq(min(z) * .9, max(z) * 1.1, length.out = 200)
  plot_ly() |> add_histogram(x = y, histnorm = "probability density", name = "Data so far", marker = list(color = "#9FD3D0")) |>
    add_lines(x = g, y = exp(D()$logd(g, f$est)), name = "Curve", line = list(color = red, width = 4)) |>
    ax(lab(), "") |> layout(xaxis = list(range = range(g))) })
  observe({ r <- level(input$T); top <- level(200)$q; lo <- min(x())
  session$sendCustomMessage("gauge", list(h = round(10 + 85 * max(0, min(1, (r$q - lo) / (top - lo)))), t = sprintf("%.1f", r$q), v = input$var)) })
  output$party <- renderUI(if (isTRUE(guess()$score >= 95)) div(class = "confetti", lapply(1:70, function(i)
    span(style = sprintf("left:%d%%;background:hsl(%d,90%%,55%%);animation-delay:%.2fs", sample(0:99, 1), sample(0:359, 1), runif(1))))))
  output$map <- renderLeaflet(leaflet() |> addProviderTiles("Esri.WorldImagery") |> addProviderTiles("CartoDB.VoyagerOnlyLabels") |>
                                setView(111, 5, 4) |> addRectangles(114.805, 4.775, 115.055, 5.025, color = "#FFE08A", fillOpacity = .15) |>
                                addCircleMarkers(114.93, 4.9, radius = 10, color = "#FF5A36", fillOpacity = .9, options = pathOptions(className = "pulse"), label = "Bandar Seri Begawan, Brunei (4.90\u00b0 N, 114.93\u00b0 E)", labelOptions = labelOptions(noHide = TRUE, direction = "top", offset = c(0, -10))))
  observeEvent(input$fly, leafletProxy("map") |> flyTo(114.93, 4.9, zoom = 10, options = list(duration = 3.5)))
  observeEvent(event_data("plotly_click", source = "cal"), { e <- event_data("plotly_click", source = "cal")
  d <- clim[clim$year == e$y & clim$doy == e$x, ]; req(nrow(d) == 1)
  showModal(modalDialog(title = format(d$date, "%d %B %Y"), easyClose = TRUE, h3(sprintf("\U0001F321 %.1f \u00b0C", d$tmax)),
                        h3(sprintf("\U0001F327 %.1f mm", d$rain)), h3(sprintf("\U0001F4A8 %.1f m/s", d$wind)), p("Simulated values for this day."))) })
  output$cube <- renderPlotly({ d <- clim[seq(1, nrow(clim), length.out = 3000), ]
  plot_ly(d, x = ~tmax, y = ~rain, z = ~wind, color = ~factor(month.abb[month], month.abb), type = "scatter3d", mode = "markers", marker = list(size = 2.5)) |>
    layout(scene = list(xaxis = list(title = "Heat"), yaxis = list(title = "Rain"), zaxis = list(title = "Wind"))) })
  output$raw <- DT::renderDT(DT::datatable(data.frame(Date = clim$date, Heat_C = round(clim$tmax, 1), Rain_mm = round(clim$rain, 1),
                                                      Wind_ms = round(clim$wind, 1)), filter = "top", rownames = FALSE, options = list(pageLength = 8)))
  output$dl_data <- downloadHandler("sample.csv", function(file) write.csv(data.frame(value = x()), file, row.names = FALSE))
  output$dl_fit <- downloadHandler("results.csv", function(file) { m <- fit()
  write.csv(data.frame(setting = names(m$est), best = m$est, standard_error = m$se, log_likelihood = m$ll), file, row.names = FALSE) })
  say <- c("We study daily weather in Brunei.", "First we look at the data. Each square is one day.",
           "The computer picks the curve settings that make our data most likely.", "Press play to watch the computer climb to the best answer.",
           "Here is how unsure we are, and whether the curve fits.", "The curve tells us how big a rare day can be.",
           "Your turn: can you beat the computer?", "Meet our STS3409 project team from Universiti Putra Malaysia!")
  tabs <- c("\U0001F3E0 Home", "explorer", "mle", "surfaces", "inference", "Extreme days", "\U0001F3AE Beat the computer", "\U0001F465 About Us")
  observeEvent(input$tour, { k <- (input$tour - 1) %% 8 + 1; nav_select("nav", tabs[k])
  showNotification(paste0(k, "/8  ", say[k]), id = "tour", duration = 12, type = "message") })
  output$side_top <- renderUI(div(class = paste("brand", input$var),
                                  div(class = "icon", switch(input$var, tmax = "\u2600\uFE0F", rain = "\U0001F327\uFE0F", wind = "\U0001F4A8")),
                                  h5(names(VARS)[VARS == input$var]), tags$small(sprintf("Brunei, %d to %d", min(clim$year), max(clim$year)))))
  output$side_stats <- renderUI({ v <- clim[[input$var]]; tile <- function(a, b) div(class = "tile", tags$small(a), strong(b))
  div(class = "tiles", tile("Average day", sprintf("%.1f", mean(v))), tile("Highest day", sprintf("%.1f", max(v))),
      tile("Values used", format(length(x()), big.mark = ",")), tile("Fit score", sprintf("%.0f", fit()$ll))) })
}

shinyApp(ui, server)
