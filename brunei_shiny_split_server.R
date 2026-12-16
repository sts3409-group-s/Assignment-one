# SERVER ----
# Brunei Weather Explorer - Server Logic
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
